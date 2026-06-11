#pragma warning(disable:4828)   // SDK 头文件为 GBK 编码，/utf-8 下抑制 C4828
#include "SciData.h"
#include "SciSvThreshold.h"
#include "SciSvBlobAnalysis.h"
#include "SciSvRegionFeature.h"
#include "SciSvMorphology.h"
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <random>
#include <vector>
#include <algorithm>

static const int W = 480, H = 360;
static const int BG = 180, FG = 60;          // 亮背景上的暗颗粒

// ---------------- 合成场景：颗粒/缺陷计数的真值场 ----------------
// label: 0=背景 1=圆点 2=纤维 3=团簇 4=尘点(噪声) 5=贴边对象
struct Scene {
    std::vector<unsigned char> img;
    std::vector<unsigned char> label;
    int gtDots = 0, gtFibers = 0, gtClusters = 0, gtDust = 0, gtBorder = 0;
    int areaPair1 = 0, areaPair2 = 0;        // 相切圆对中两个圆各自的真值像素数
};

static void drawDisk(Scene& s, double cx, double cy, double r, unsigned char lab, int* px = nullptr) {
    int x0 = (int)std::floor(cx - r) - 1, x1 = (int)std::ceil(cx + r) + 1;
    int y0 = (int)std::floor(cy - r) - 1, y1 = (int)std::ceil(cy + r) + 1;
    if (x0 < 0) x0 = 0; if (y0 < 0) y0 = 0;
    if (x1 >= W) x1 = W - 1; if (y1 >= H) y1 = H - 1;
    for (int y = y0; y <= y1; ++y)
        for (int x = x0; x <= x1; ++x)
            if ((x - cx) * (x - cx) + (y - cy) * (y - cy) <= r * r) {
                s.label[y * W + x] = lab;
                if (px) ++*px;
            }
}

// 纤维 = 胶囊体：到线段 (ax,ay)-(bx,by) 距离 <= halfW 的像素（halfW=1.5 → 宽 3px）
static void drawFiber(Scene& s, double ax, double ay, double bx, double by, double halfW) {
    int x0 = (int)std::floor(std::min(ax, bx) - halfW) - 1, x1 = (int)std::ceil(std::max(ax, bx) + halfW) + 1;
    int y0 = (int)std::floor(std::min(ay, by) - halfW) - 1, y1 = (int)std::ceil(std::max(ay, by) + halfW) + 1;
    if (x0 < 0) x0 = 0; if (y0 < 0) y0 = 0;
    if (x1 >= W) x1 = W - 1; if (y1 >= H) y1 = H - 1;
    double vx = bx - ax, vy = by - ay, len2 = vx * vx + vy * vy;
    for (int y = y0; y <= y1; ++y)
        for (int x = x0; x <= x1; ++x) {
            double t = ((x - ax) * vx + (y - ay) * vy) / len2;
            t = t < 0 ? 0 : (t > 1 ? 1 : t);
            double dx = x - (ax + t * vx), dy = y - (ay + t * vy);
            if (dx * dx + dy * dy <= halfW * halfW) s.label[y * W + x] = 2;
        }
}

// 相切圆对的几何：r=6，圆心相距 12.6 —— 两圆像素集不相交但 8 邻接，
// 二值化后必然合并成一个 blob（粘连问题的最小复现）
static const double PAIR_CX1 = 384.2, PAIR_CX2 = 396.8, PAIR_CY = 250.0, PAIR_R = 6.0;

static Scene makeScene() {
    Scene s;
    s.img.assign(W * H, (unsigned char)BG);
    s.label.assign(W * H, 0);

    // 15 个圆点，半径 4..9 循环（真值类别：dot）
    const double dx[15] = { 40,110,180,250,320,395, 45,115,185,255,325,400, 45,115,185 };
    const double dy[15] = { 40, 45, 40, 45, 40, 45,110,115,110,115,110,115,180,185,180 };
    const double dr[15] = { 4,5,6,7,8,9, 4,5,6,7,8,9, 4,5,6 };
    for (int i = 0; i < 15; ++i) { drawDisk(s, dx[i], dy[i], dr[i], 1); ++s.gtDots; }

    // 相切圆对：真值上是 2 个圆点，但会粘连成 1 个 blob
    drawDisk(s, PAIR_CX1, PAIR_CY, PAIR_R, 1, &s.areaPair1); ++s.gtDots;
    drawDisk(s, PAIR_CX2, PAIR_CY, PAIR_R, 1, &s.areaPair2); ++s.gtDots;

    // 5 根纤维：3px 宽，长 25~50，含水平/垂直/斜向
    drawFiber(s, 275, 180, 325, 180, 1.5); ++s.gtFibers;   // 水平 50
    drawFiber(s, 430, 160, 430, 200, 1.5); ++s.gtFibers;   // 垂直 40
    drawFiber(s,  60, 240,  88, 268, 1.5); ++s.gtFibers;   // 45 度 ~40
    drawFiber(s, 140, 250, 165, 250, 1.5); ++s.gtFibers;   // 水平 25
    drawFiber(s, 230, 260, 273, 235, 1.5); ++s.gtFibers;   // -30 度 ~50

    // 3 个大的不规则团簇：多个圆盘的并集
    drawDisk(s,  82, 305, 10, 3); drawDisk(s,  95, 312, 12, 3); drawDisk(s, 103, 300, 8, 3); ++s.gtClusters;
    drawDisk(s, 192, 318, 11, 3); drawDisk(s, 205, 312,  9, 3); drawDisk(s, 210, 326, 10, 3); ++s.gtClusters;
    drawDisk(s, 322, 295, 12, 3); drawDisk(s, 338, 305, 10, 3); drawDisk(s, 330, 315, 7, 3);
    drawDisk(s, 345, 292,  6, 3); ++s.gtClusters;

    // 6 个尘点（面积 1/4 px，应被面积下限滤掉）
    s.label[ 75 * W +  70] = 4; s.label[150 * W + 340] = 4; s.label[ 60 * W + 450] = 4;
    for (int y = 210; y < 212; ++y) for (int x = 20; x < 22; ++x) s.label[y * W + x] = 4;
    for (int y = 150; y < 152; ++y) for (int x = 260; x < 262; ++x) s.label[y * W + x] = 4;
    for (int y = 330; y < 332; ++y) for (int x = 455; x < 457; ++x) s.label[y * W + x] = 4;
    s.gtDust = 6;

    // 1 个贴边半圆（r=16，圆心在上边界），应被"忽略 ROI 边界对象"剔除
    drawDisk(s, 240, 0, 16, 5); ++s.gtBorder;

    for (int i = 0; i < W * H; ++i)
        if (s.label[i]) s.img[i] = (unsigned char)FG;
    return s;
}

static void addGaussianNoise(std::vector<unsigned char>& img, double sigma, unsigned seed) {
    std::mt19937 rng(seed);                  // 固定种子，保证可复现
    std::normal_distribution<double> n(0.0, sigma);
    for (auto& p : img) {
        int v = (int)(p + n(rng) + 0.5);
        p = (unsigned char)(v < 0 ? 0 : (v > 255 ? 255 : v));
    }
}

// ---------------- 输出工具 ----------------
static void savePng(std::vector<unsigned char>& buf, int w, int h, const char* name) {
    SciImage img(buf.data(), w, h, w, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\blob_analysis\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

static void saveImg(SciImage& img, const char* name) {
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\blob_analysis\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

static std::vector<unsigned char> toVec(SciImage& img) {
    std::vector<unsigned char> out(W * H);
    unsigned char* p = img.ImageData();
    int step = img.Step();
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c) out[r * W + c] = p[r * step + c];
    return out;
}

// 最近邻放大裁剪窗：用于粘连区域的放大特写
static void saveZoom(const std::vector<unsigned char>& buf, int x0, int y0, int w, int h,
                     int scale, const char* name) {
    std::vector<unsigned char> out(w * scale * h * scale);
    for (int y = 0; y < h * scale; ++y)
        for (int x = 0; x < w * scale; ++x)
            out[y * w * scale + x] = buf[(y0 + y / scale) * W + (x0 + x / scale)];
    savePng(out, w * scale, h * scale, name);
}

// 在灰度图上画矩形框（带粗细与裁剪）
static void drawRect(std::vector<unsigned char>& buf, int x0, int y0, int x1, int y1,
                     unsigned char g, int t) {
    for (int k = 0; k < t; ++k) {
        int a0 = x0 - k, b0 = y0 - k, a1 = x1 + k, b1 = y1 + k;
        for (int x = a0; x <= a1; ++x) {
            if (x < 0 || x >= W) continue;
            if (b0 >= 0 && b0 < H) buf[b0 * W + x] = g;
            if (b1 >= 0 && b1 < H) buf[b1 * W + x] = g;
        }
        for (int y = b0; y <= b1; ++y) {
            if (y < 0 || y >= H) continue;
            if (a0 >= 0 && a0 < W) buf[y * W + a0] = g;
            if (a1 >= 0 && a1 < W) buf[y * W + a1] = g;
        }
    }
}

// ---------------- SDK 封装 ----------------
// BlobAnalysis：区域 -> 连通域数组（面积区间 [areaMin,areaMax] 在提取时过滤）
static long runBlobAnalysis(SCIMV::SciSvBlobAnalysis& ba, SciRegion& reg, SciImage& src,
                            SciROI& roi, double areaMin, double areaMax, bool ignoreBoundary,
                            SciRegionArray* blobs, SciMatrix* feats) {
    SciRegion mask;                          // 无屏蔽区域
    SciVarArray minV, maxV, ft;
    ft.Append(SciVar((int)SCI_REGION_AREA));
    minV.Append(SciVar(areaMin));
    maxV.Append(SciVar(areaMax));
    SciVarArray fhF, fhMin, fhMax;           // 不做孔洞填充
    return ba.BlobAnalysis(reg, src, roi, mask, minV, maxV, ft, false,
                           fhF, fhMin, fhMax, ignoreBoundary, false, blobs, feats);
}

// CalRegionFeature 的输出矩阵：一维放特征编号、另一维放各 blob 的特征值，
// 文档未明确行列方向 —— 按维度自动判别后取值
static double matAt(SciMatrix& m, int nFeat, int f, int b) {
    SciVar v;
    if (m.Rows() == nFeat) m.Select(f, b + 1, &v);   // 行=特征，第 0 列是特征编号
    else                   m.Select(b + 1, f, &v);   // 列=特征，第 0 行是特征编号
    return v.D();
}

// 每个 blob 的特征记录
struct BlobRec {
    int idx;            // 在 SDK 输出数组中的序号
    double area, cx, cy, ulx, uly, bw, bh, ra, rb, aniso, circ, round;
    int cls;            // 1=dot 2=fiber 3=cluster
};

// 分类规则（打印在结果表中）：
//   anisometry >= 3.0            -> fiber   （细长比：等效椭圆长短轴之比）
//   否则 area > 450              -> cluster （最大圆点 r=9 面积约 254）
//   否则                          -> dot
static int classify(double area, double aniso) {
    if (aniso >= 3.0) return 2;
    if (area > 450.0) return 3;
    return 1;
}
static const char* clsName(int c) { return c == 1 ? "dot" : (c == 2 ? "fiber" : "cluster"); }

// 对 blob 数组计算特征表
static std::vector<BlobRec> featureTable(SCIMV::SciSvRegionFeature& rf, SciRegionArray& blobs) {
    SciVarArray feats;
    const int ids[12] = {
        SCI_REGION_AREA, SCI_REGION_CENTERX, SCI_REGION_CENTERY,
        SCI_REGION_RECT1_UPPER_LEFT_CORNER_X, SCI_REGION_RECT1_UPPER_LEFT_CORNER_Y,
        SCI_REGION_RECT1WIDTH, SCI_REGION_RECT1HEIGHT,
        SCI_REGION_RA, SCI_REGION_RB, SCI_REGION_ANISOMETRY,
        SCI_REGION_CIRCULARDEGREES, SCI_REGION_ROUNDNESS };
    for (int k = 0; k < 12; ++k) feats.Append(SciVar(ids[k]));
    SciMatrix m;
    long rc = rf.CalRegionFeature(blobs, feats, &m);
    if (rc) { std::printf("CalRegionFeature rc=%ld\n", rc); std::exit(1); }
    std::vector<BlobRec> recs;
    for (int b = 0; b < blobs.Length(); ++b) {
        BlobRec r;
        r.idx  = b;
        r.area = matAt(m, 12, 0, b); r.cx   = matAt(m, 12, 1, b);  r.cy   = matAt(m, 12, 2, b);
        r.ulx  = matAt(m, 12, 3, b); r.uly  = matAt(m, 12, 4, b);
        r.bw   = matAt(m, 12, 5, b); r.bh   = matAt(m, 12, 6, b);
        r.ra   = matAt(m, 12, 7, b); r.rb   = matAt(m, 12, 8, b);  r.aniso = matAt(m, 12, 9, b);
        r.circ = matAt(m, 12, 10, b); r.round = matAt(m, 12, 11, b);
        r.cls  = classify(r.area, r.aniso);
        recs.push_back(r);
    }
    return recs;
}

int main() {
    // ---- 1) 合成场景 ----
    Scene s = makeScene();
    addGaussianNoise(s.img, 5.0, 42);
    savePng(s.img, W, H, "scene");
    std::printf("== ground truth ==\n");
    std::printf("dots=%d (incl. 2 touching)  fibers=%d  clusters=%d  dust=%d  border=%d\n",
                s.gtDots, s.gtFibers, s.gtClusters, s.gtDust, s.gtBorder);
    std::printf("particles total (dot+fiber+cluster) = %d\n",
                s.gtDots + s.gtFibers + s.gtClusters);
    std::printf("touching pair true areas: %d + %d px\n\n", s.areaPair1, s.areaPair2);

    // ---- 2) 阈值分割：暗颗粒(60) / 亮背景(180)，T=120 余量充足 ----
    SciImage img(s.img.data(), W, H, W, 1, SCI_IMAGE_8U);
    SciROI roi;
    SciPoint tl(0, 0), br(W, H);             // GenRect1 右下角排他，传 (W,H) 覆盖全图
    roi.GenRect1(tl, br);

    SCIMV::SciSvThreshold th;
    SciImage binImg;
    SciRegion fgRegion;
    // lightOrDark=0：灰度带 [0,120] 内的像素输出为白，同时给出前景 region
    long rc = th.ManualThreshold(img, roi, 0, 120, SCI_THRESHOLD_TYPE_WHITE, 0, &binImg, &fgRegion);
    std::printf("ManualThreshold(T=120) rc=%ld\n", rc); if (rc) std::exit(1);
    saveImg(binImg, "binary");
    std::vector<unsigned char> vBin = toVec(binImg);

    // ---- 3) blob 提取 + 筛选演示 ----
    SCIMV::SciSvBlobAnalysis ba;
    SCIMV::SciSvRegionFeature rf;

    // 3a. 完全敞开：拿到包含尘点与贴边对象在内的全部连通域
    SciRegionArray blobsAll;
    SciMatrix featAll;
    rc = runBlobAnalysis(ba, fgRegion, img, roi, 0.0, (double)W * H, false, &blobsAll, &featAll);
    std::printf("BlobAnalysis(wide open)              rc=%ld  blobs=%d\n", rc, blobsAll.Length());
    if (rc) std::exit(1);

    // 3b. BlobFilter 面积筛选 [20,2000]：剔除尘点
    SciRegionArray blobsArea;
    SciMatrix featArea;
    rc = ba.BlobFilter(blobsAll, featAll, SCI_REGION_AREA, 20.0, 2000.0, &featArea, &blobsArea);
    std::printf("BlobFilter(area in [20,2000])        rc=%ld  blobs=%d\n", rc, blobsArea.Length());
    if (rc) std::exit(1);

    // 3c. 面积筛选 + 忽略 ROI 边界对象：再剔除贴边半圆 —— 最终进入分类的集合
    SciRegionArray blobs;
    SciMatrix featM;
    rc = runBlobAnalysis(ba, fgRegion, img, roi, 20.0, 2000.0, true, &blobs, &featM);
    std::printf("BlobAnalysis(area + ignoreBoundary)  rc=%ld  blobs=%d\n", rc, blobs.Length());
    if (rc) std::exit(1);
    std::printf("filter demo: %d -> %d (dust removed) -> %d (border-touching removed)\n\n",
                blobsAll.Length(), blobsArea.Length(), blobs.Length());

    // ---- 4) 逐 blob 特征表（按面积降序）----
    std::vector<BlobRec> recs = featureTable(rf, blobs);
    std::vector<BlobRec> sorted = recs;
    std::sort(sorted.begin(), sorted.end(),
              [](const BlobRec& a, const BlobRec& b) { return a.area > b.area; });
    std::printf("==== blob feature table (sorted by area, %d blobs) ====\n", (int)sorted.size());
    std::printf("  #   area     cx      cy    bbox(x,y,w,h)        ra     rb   aniso  circ  round  class\n");
    for (size_t i = 0; i < sorted.size(); ++i) {
        const BlobRec& r = sorted[i];
        std::printf("%3d %6.0f  %6.1f  %6.1f  (%3.0f,%3.0f,%3.0f,%3.0f)  %6.2f %6.2f  %5.2f  %4.2f  %4.2f  %s\n",
                    (int)i, r.area, r.cx, r.cy, r.ulx, r.uly, r.bw, r.bh,
                    r.ra, r.rb, r.aniso, r.circ, r.round, clsName(r.cls));
    }

    // ---- 5) 按特征分类 + 与真值对比 ----
    int nDot = 0, nFiber = 0, nCluster = 0;
    for (const BlobRec& r : recs)
        (r.cls == 1 ? nDot : (r.cls == 2 ? nFiber : nCluster))++;
    std::printf("\n==== classification (aniso>=3 -> fiber; area>450 -> cluster; else dot) ====\n");
    std::printf("class     predicted  GT\n");
    std::printf("dot       %9d  %2d   <- touching pair counted as 1 blob\n", nDot, s.gtDots);
    std::printf("fiber     %9d  %2d\n", nFiber, s.gtFibers);
    std::printf("cluster   %9d  %2d\n", nCluster, s.gtClusters);

    // 分类叠加图：dot=白框(1px)，fiber=黑框(1px)，cluster=白框(2px)
    std::vector<unsigned char> vis = s.img;
    for (const BlobRec& r : recs) {
        int x0 = (int)r.ulx - 2, y0 = (int)r.uly - 2;
        int x1 = (int)(r.ulx + r.bw) + 1, y1 = (int)(r.uly + r.bh) + 1;
        if (r.cls == 1)      drawRect(vis, x0, y0, x1, y1, 255, 1);
        else if (r.cls == 2) drawRect(vis, x0, y0, x1, y1, 0, 1);
        else                 drawRect(vis, x0, y0, x1, y1, 255, 2);
    }
    savePng(vis, W, H, "classified");

    // ---- 6) 粘连问题：相切圆对计为 1 个 blob，腐蚀分离后恢复计数 ----
    const double pcx = (PAIR_CX1 + PAIR_CX2) / 2.0;
    const BlobRec* pair = nullptr;
    for (const BlobRec& r : recs)
        if (std::fabs(r.cx - pcx) < 15 && std::fabs(r.cy - PAIR_CY) < 15) pair = &r;
    if (!pair) { std::printf("touching pair blob not found\n"); std::exit(1); }
    std::printf("\n==== touching-blobs problem ====\n");
    std::printf("merged blob: area=%.0f (true %d+%d=%d), aniso=%.2f -> classified as %s\n",
                pair->area, s.areaPair1, s.areaPair2, s.areaPair1 + s.areaPair2,
                pair->aniso, clsName(pair->cls));
    // 放大特写：以圆对为中心裁 44x28，最近邻放大 8 倍
    const int zx = (int)pcx - 22, zy = (int)PAIR_CY - 14;
    saveZoom(vBin, zx, zy, 44, 28, 8, "touching_zoom");

    // 3x3 腐蚀逐次迭代，统计窗口内（圆对附近）的 blob 数，直到分成 2 个
    SciMorphStructure e3;
    rc = e3.CreateElement(3, 3, 1, 1, SCI_MS_RECT);
    std::printf("CreateElement 3x3 rc=%ld\n", rc); if (rc) std::exit(1);
    SCIMV::SciSvMorphology mor;

    SciImage cur = binImg;
    int sepIter = -1;
    double sepA1 = 0, sepA2 = 0;
    int globalAfter = 0;
    for (int iter = 1; iter <= 4 && sepIter < 0; ++iter) {
        SciImage eroded;
        rc = mor.Erode(cur, roi, e3, 1, &eroded);
        std::printf("Erode iter=%d rc=%ld  ", iter, rc); if (rc) std::exit(1);
        cur = eroded;
        // 腐蚀结果重新提区域 + blob 分析（完全敞开）
        SciRegion erRegion;
        SciImage erBin;
        rc = th.ManualThreshold(cur, roi, 128, 255, SCI_THRESHOLD_TYPE_WHITE, 0, &erBin, &erRegion);
        if (rc) { std::printf("re-threshold rc=%ld\n", rc); std::exit(1); }
        SciRegionArray erBlobs;
        SciMatrix erFeat;
        rc = runBlobAnalysis(ba, erRegion, img, roi, 0.0, (double)W * H, false, &erBlobs, &erFeat);
        if (rc) { std::printf("blob on eroded rc=%ld\n", rc); std::exit(1); }
        std::vector<BlobRec> er = featureTable(rf, erBlobs);
        int inWin = 0;
        double a1 = 0, a2 = 0;
        for (const BlobRec& r : er)
            if (std::fabs(r.cx - pcx) < 18 && std::fabs(r.cy - PAIR_CY) < 12) {
                ++inWin;
                if (inWin == 1) a1 = r.area; else if (inWin == 2) a2 = r.area;
            }
        std::printf("blobs near pair=%d  global blobs=%d\n", inWin, erBlobs.Length());
        if (inWin == 2) {
            sepIter = iter; sepA1 = a1; sepA2 = a2; globalAfter = erBlobs.Length();
            std::vector<unsigned char> vEr = toVec(cur);
            saveZoom(vEr, zx, zy, 44, 28, 8, "touching_separated");
        }
    }
    if (sepIter < 0) { std::printf("erosion failed to separate pair\n"); std::exit(1); }
    std::printf("separated after %d erosion(s): areas %.0f + %.0f px (true %d + %d)\n",
                sepIter, sepA1, sepA2, s.areaPair1, s.areaPair2);
    std::printf("area distortion: -%.0f%% per dot -- erosion fixes the count but biases size;\n",
                100.0 * (1.0 - (sepA1 + sepA2) / (s.areaPair1 + s.areaPair2)));
    std::printf("collateral damage: global blob count %d (3px fibers / dust eroded away)\n",
                globalAfter);

    std::printf("\nCH23 EXAMPLE OK\n");
    return 0;
}
