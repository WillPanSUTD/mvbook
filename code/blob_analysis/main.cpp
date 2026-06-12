#pragma warning(disable:4828)   // SDK 头文件为 GBK 编码，/utf-8 下抑制 C4828
#include "SciData.h"
#include "SciSvThreshold.h"
#include "SciSvBlobAnalysis.h"
#include "SciSvRegionFeature.h"
#include "SciSvMorphology.h"
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <algorithm>

// 真实样图：Smart3「blob 分析示例方案」—— 暗背景托盘上散布的贴片元件（chip 件）。
// 主场景用 003.jpg（含一对端对端搭接的元件，合并 blob 的伸长度异常显著）。
static const char* SCENE = "sample\\chips_003.jpg";
static const int   DF    = 4;     // 3840x2748 盒式降采样 ->960x687（适配书内插图）
static const int   T     = 80;    // 亮阈值：[80,255] 为前景（亮元件），暗托盘为背景

// ---------------- 灰度缓冲 ----------------
struct Gray {
    std::vector<unsigned char> buf;
    int w = 0, h = 0;
    unsigned char at(int x, int y) const { return buf[(size_t)y * w + x]; }
};

static bool loadGray(const char* path, Gray& g) {
    SciImage src;
    if (!src.ReadImage(path)) { std::printf("ReadImage %s failed\n", path); return false; }
    int W = src.Width(), H = src.Height(), ch = src.Channels(), step = src.Step();
    g.w = W; g.h = H; g.buf.assign((size_t)W * H, 0);
    const unsigned char* p = src.ImageData();
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c) {
            const unsigned char* px = p + (size_t)r * step + (size_t)c * ch;
            g.buf[(size_t)r * W + c] = (ch >= 3) ? (unsigned char)(((int)px[0] + px[1] + px[2]) / 3) : px[0];
        }
    return true;
}

static Gray downsample(const Gray& in, int f) {
    Gray o; o.w = in.w / f; o.h = in.h / f; o.buf.assign((size_t)o.w * o.h, 0);
    for (int y = 0; y < o.h; ++y)
        for (int x = 0; x < o.w; ++x) {
            int s = 0;
            for (int dy = 0; dy < f; ++dy)
                for (int dx = 0; dx < f; ++dx) s += in.at(x * f + dx, y * f + dy);
            o.buf[(size_t)y * o.w + x] = (unsigned char)(s / (f * f));
        }
    return o;
}

// ---------------- 输出工具 ----------------
static int G_W = 0, G_H = 0;       // 工作分辨率（降采样后）

static void savePng(const std::vector<unsigned char>& buf, int w, int h, const char* name) {
    SciImage img(const_cast<unsigned char*>(buf.data()), w, h, w, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\blob_analysis\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

static std::vector<unsigned char> toVec(SciImage& img, int w, int h) {
    std::vector<unsigned char> out((size_t)w * h);
    unsigned char* p = img.ImageData();
    int step = img.Step();
    for (int r = 0; r < h; ++r)
        for (int c = 0; c < w; ++c) out[(size_t)r * w + c] = p[(size_t)r * step + c];
    return out;
}

// 最近邻放大裁剪窗：用于搭接区域的放大特写
static void saveZoom(const std::vector<unsigned char>& buf, int x0, int y0, int w, int h,
                     int scale, const char* name) {
    if (x0 < 0) x0 = 0; if (y0 < 0) y0 = 0;
    if (x0 + w > G_W) w = G_W - x0; if (y0 + h > G_H) h = G_H - y0;
    std::vector<unsigned char> out((size_t)w * scale * h * scale);
    for (int y = 0; y < h * scale; ++y)
        for (int x = 0; x < w * scale; ++x)
            out[(size_t)y * w * scale + x] = buf[(size_t)(y0 + y / scale) * G_W + (x0 + x / scale)];
    savePng(out, w * scale, h * scale, name);
}

// 在灰度图上画矩形框（带粗细与裁剪）
static void drawRect(std::vector<unsigned char>& buf, int x0, int y0, int x1, int y1,
                     unsigned char g, int t) {
    for (int k = 0; k < t; ++k) {
        int a0 = x0 - k, b0 = y0 - k, a1 = x1 + k, b1 = y1 + k;
        for (int x = a0; x <= a1; ++x) {
            if (x < 0 || x >= G_W) continue;
            if (b0 >= 0 && b0 < G_H) buf[(size_t)b0 * G_W + x] = g;
            if (b1 >= 0 && b1 < G_H) buf[(size_t)b1 * G_W + x] = g;
        }
        for (int y = b0; y <= b1; ++y) {
            if (y < 0 || y >= G_H) continue;
            if (a0 >= 0 && a0 < G_W) buf[(size_t)y * G_W + a0] = g;
            if (a1 >= 0 && a1 < G_W) buf[(size_t)y * G_W + a1] = g;
        }
    }
}

static void drawCrossBox(std::vector<unsigned char>& buf, int x0, int y0, int x1, int y1, unsigned char g) {
    // 对角叉，标记 reject
    int n = std::max(x1 - x0, y1 - y0);
    for (int i = 0; i <= n; ++i) {
        int x = x0 + (x1 - x0) * i / n, y = y0 + (y1 - y0) * i / n;
        if (x >= 0 && x < G_W && y >= 0 && y < G_H) buf[(size_t)y * G_W + x] = g;
        int x2 = x0 + (x1 - x0) * i / n, y2 = y1 - (y1 - y0) * i / n;
        if (x2 >= 0 && x2 < G_W && y2 >= 0 && y2 < G_H) buf[(size_t)y2 * G_W + x2] = g;
    }
}

// ---------------- 特征读取 ----------------
// resultArray：第 0 列存特征编号，之后每列一个 blob（行=特征）。两种排布都防御处理。
static double matAt(SciMatrix& m, int nFeat, int f, int b) {
    SciVar v;
    if (m.Rows() == nFeat) m.Select(f, b + 1, &v);
    else                   m.Select(b + 1, f, &v);
    return v.D();
}

enum { F_AREA, F_CX, F_CY, F_ULX, F_ULY, F_BW, F_BH, F_ANISO, F_RECT, F_ROUND, NF };
static const int FEAT_IDS[NF] = {
    SCI_REGION_AREA, SCI_REGION_CENTERX, SCI_REGION_CENTERY,
    SCI_REGION_RECT1_UPPER_LEFT_CORNER_X, SCI_REGION_RECT1_UPPER_LEFT_CORNER_Y,
    SCI_REGION_RECT1WIDTH, SCI_REGION_RECT1HEIGHT,
    SCI_REGION_ANISOMETRY, SCI_REGION_RECTANGLEDEGREES, SCI_REGION_ROUNDNESS };

struct BlobRec {
    double area, cx, cy, ulx, uly, bw, bh, aniso, rect, round;
    int cls;            // 1=good single chip, 0=reject(merge/foreign)
};

// 分类阈值（来自实测：单粒元件面积 400~803 px、伸长度 2.7~3.4，两者均与位姿无关；
// 矩形度 RECTANGLEDEGREES 随转角在 0.38~0.93 间摆动——位姿相关，不作判据）。
// 端对端搭接对：面积 ~2x 名义、伸长度 ~2x 名义，被任一判据擒获。
static const double A_LO = 300, A_HI = 1000;   // 名义面积带
static const double ANISO_HI = 4.0;            // 单粒 <=3.4；搭接 ->5.26

static int classify(const BlobRec& r) {
    bool good = (r.area >= A_LO && r.area <= A_HI && r.aniso <= ANISO_HI);
    return good ? 1 : 0;
}

static std::vector<BlobRec> featureTable(SCIMV::SciSvRegionFeature& rf, SciRegionArray& blobs) {
    SciVarArray feats;
    for (int k = 0; k < NF; ++k) feats.Append(SciVar(FEAT_IDS[k]));
    SciMatrix m;
    long rc = rf.CalRegionFeature(blobs, feats, &m);
    if (rc) { std::printf("CalRegionFeature rc=%ld\n", rc); std::exit(1); }
    std::vector<BlobRec> recs;
    for (int b = 0; b < blobs.Length(); ++b) {
        BlobRec r;
        r.area = matAt(m, NF, F_AREA, b); r.cx = matAt(m, NF, F_CX, b); r.cy = matAt(m, NF, F_CY, b);
        r.ulx = matAt(m, NF, F_ULX, b); r.uly = matAt(m, NF, F_ULY, b);
        r.bw  = matAt(m, NF, F_BW, b);  r.bh  = matAt(m, NF, F_BH, b);
        r.aniso = matAt(m, NF, F_ANISO, b); r.rect = matAt(m, NF, F_RECT, b); r.round = matAt(m, NF, F_ROUND, b);
        r.cls = classify(r);
        recs.push_back(r);
    }
    return recs;
}

// blob 分析封装：区域 -> 连通域数组（提取时按面积区间过滤）
static long runBlob(SCIMV::SciSvBlobAnalysis& ba, SciRegion& reg, SciImage& src, SciROI& roi,
                    double aMin, double aMax, bool ignoreBoundary,
                    SciRegionArray* blobs, SciMatrix* feats) {
    SciRegion mask;
    SciVarArray minV, maxV, ft;
    ft.Append(SciVar((int)SCI_REGION_AREA));
    minV.Append(SciVar(aMin));
    maxV.Append(SciVar(aMax));
    SciVarArray fhF, fhMin, fhMax;
    return ba.BlobAnalysis(reg, src, roi, mask, minV, maxV, ft, false,
                           fhF, fhMin, fhMax, ignoreBoundary, false, blobs, feats);
}

int main() {
    // ---- 1) 载入真实样图并降采样 ----
    Gray full;
    if (!loadGray(SCENE, full)) return 1;
    Gray g = downsample(full, DF);
    G_W = g.w; G_H = g.h;
    const int W = G_W, H = G_H;
    savePng(g.buf, W, H, "scene");
    std::printf("== real sample ==\n");
    std::printf("scene: %s  full=%dx%d  ->down x%d ->%dx%d\n", SCENE, full.w, full.h, DF, W, H);

    SciImage img(g.buf.data(), W, H, W, 1, SCI_IMAGE_8U);
    SciROI roi;
    SciPoint tl(0, 0), br(W, H);             // GenRect1 右下角排他，传 (W,H) 覆盖全图
    roi.GenRect1(tl, br);

    // ---- 2) 亮阈值分割：亮元件(>=80) / 暗托盘 ----
    SCIMV::SciSvThreshold th;
    SciImage binImg;
    SciRegion fgRegion;
    long rc = th.ManualThreshold(img, roi, T, 255, SCI_THRESHOLD_TYPE_WHITE, 0, &binImg, &fgRegion);
    std::printf("ManualThreshold([%d,255]) rc=%ld\n", T, rc); if (rc) return 1;
    std::vector<unsigned char> vBin = toVec(binImg, W, H);
    savePng(vBin, W, H, "binary");

    // ---- 3) blob 提取 + 面积筛选漏斗 ----
    SCIMV::SciSvBlobAnalysis ba;
    SCIMV::SciSvRegionFeature rf;

    // 3a. 完全敞开：暗托盘纹理在亮阈值下产生大量 1~几像素的散斑 blob
    SciRegionArray blobsAll; SciMatrix featAll;
    rc = runBlob(ba, fgRegion, img, roi, 0.0, (double)W * H, false, &blobsAll, &featAll);
    std::printf("BlobAnalysis(wide open)             rc=%ld  blobs=%d\n", rc, blobsAll.Length()); if (rc) return 1;

    // 3b. BlobFilter 面积下限：剔除散斑（保留元件尺寸的连通域）
    const double AREA_MIN = 150.0, AREA_MAX = 5000.0;
    SciRegionArray blobsArea; SciMatrix featArea;
    rc = ba.BlobFilter(blobsAll, featAll, SCI_REGION_AREA, AREA_MIN, AREA_MAX, &featArea, &blobsArea);
    std::printf("BlobFilter(area>=%.0f)              rc=%ld  blobs=%d\n", AREA_MIN, rc, blobsArea.Length()); if (rc) return 1;

    // 3c. 面积筛选 + 忽略 ROI 边界对象：剔除被视场截断的贴边元件
    SciRegionArray blobs; SciMatrix featM;
    rc = runBlob(ba, fgRegion, img, roi, AREA_MIN, AREA_MAX, true, &blobs, &featM);
    std::printf("BlobAnalysis(area + ignoreBoundary) rc=%ld  blobs=%d\n", rc, blobs.Length()); if (rc) return 1;
    std::printf("filter funnel: %d -> %d (speckle removed) -> %d (border-touching removed)\n\n",
                blobsAll.Length(), blobsArea.Length(), blobs.Length());

    // ---- 4) 逐 blob 特征表（按面积降序）----
    std::vector<BlobRec> recs = featureTable(rf, blobs);
    std::vector<BlobRec> sorted = recs;
    std::sort(sorted.begin(), sorted.end(), [](const BlobRec& a, const BlobRec& b) { return a.area > b.area; });
    std::printf("==== blob feature table (sorted by area, %d blobs) ====\n", (int)sorted.size());
    std::printf("  #   area    cx     cy    bbox(x,y,w,h)        aniso  rect  round  class\n");
    for (size_t i = 0; i < sorted.size(); ++i) {
        const BlobRec& r = sorted[i];
        std::printf("%3d %6.0f %5.0f %5.0f  (%3.0f,%3.0f,%3.0f,%3.0f)   %5.2f  %4.2f  %4.2f  %s\n",
                    (int)i, r.area, r.cx, r.cy, r.ulx, r.uly, r.bw, r.bh,
                    r.aniso, r.rect, r.round, r.cls ? "good" : "REJECT");
    }

    // ---- 5) 分类统计 ----
    int nGood = 0, nReject = 0;
    for (const BlobRec& r : recs) (r.cls ? nGood : nReject)++;
    std::printf("\n==== classification (good single chip vs reject) ====\n");
    std::printf("rule: area in [%.0f,%.0f] AND aniso<=%.1f  (rect reported but pose-dependent)\n", A_LO, A_HI, ANISO_HI);
    std::printf("good single chips = %d   reject(merge/foreign) = %d\n", nGood, nReject);

    // 叠加图：good=细白框，reject=粗白框+对角叉
    std::vector<unsigned char> vis = g.buf;
    for (const BlobRec& r : recs) {
        int x0 = (int)r.ulx - 2, y0 = (int)r.uly - 2;
        int x1 = (int)(r.ulx + r.bw) + 1, y1 = (int)(r.uly + r.bh) + 1;
        if (r.cls) drawRect(vis, x0, y0, x1, y1, 255, 1);
        else { drawRect(vis, x0, y0, x1, y1, 255, 2); drawCrossBox(vis, x0, y0, x1, y1, 255); }
    }
    savePng(vis, W, H, "classified");

    // ---- 6) 搭接/合并：找出最大 reject blob（合并对），量化异常并做面积商计数 ----
    const BlobRec* merged = nullptr;
    for (const BlobRec& r : recs)
        if (!r.cls && (!merged || r.area > merged->area)) merged = &r;
    if (!merged) { std::printf("no reject blob found\n"); return 1; }

    // 名义单粒面积 = good blob 面积中位数
    std::vector<double> ga;
    for (const BlobRec& r : recs) if (r.cls) ga.push_back(r.area);
    std::sort(ga.begin(), ga.end());
    double nominal = ga.empty() ? 0 : ga[ga.size() / 2];
    std::printf("\n==== touching / merged blob ====\n");
    std::printf("merged blob: area=%.0f  aniso=%.2f  rect=%.2f  center=(%.0f,%.0f)\n",
                merged->area, merged->aniso, merged->rect, merged->cx, merged->cy);
    std::printf("nominal single-chip area (median good) = %.0f px\n", nominal);
    std::printf("area quotient = %.0f / %.0f = %.2f  -> rounds to %d parts\n",
                merged->area, nominal, merged->area / nominal,
                (int)std::lround(merged->area / nominal));
    int physicalChips = nGood + (int)std::lround(merged->area / nominal) + (nReject - 1);
    std::printf("part count: %d good + %d (area-quotient of merged) = %d physical chips (blobs=%d)\n",
                nGood, (int)std::lround(merged->area / nominal), physicalChips, (int)recs.size());

    // 放大特写：合并对的二值图 8x
    int zx = (int)merged->ulx - 6, zy = (int)merged->uly - 6;
    int zw = (int)merged->bw + 12, zh = (int)merged->bh + 12;
    saveZoom(vBin, zx, zy, zw, zh, 8, "touching_zoom");

    // ---- 7) 腐蚀分离尝试：在结构化元件上腐蚀既掐断搭接、也碎裂单粒 ----
    SciMorphStructure e3;
    rc = e3.CreateElement(3, 3, 1, 1, SCI_MS_RECT);
    std::printf("CreateElement 3x3 rc=%ld\n", rc); if (rc) return 1;
    SCIMV::SciSvMorphology mor;

    int baseGlobal = 0;
    for (const BlobRec& r : recs) if (r.area >= 120) ++baseGlobal;

    SciImage cur = binImg;
    int sepIter = -1; double sepA1 = 0, sepA2 = 0; int globalAfter = 0;
    for (int iter = 1; iter <= 3; ++iter) {
        SciImage eroded;
        rc = mor.Erode(cur, roi, e3, 1, &eroded);
        std::printf("Erode iter=%d rc=%ld  ", iter, rc); if (rc) return 1;
        cur = eroded;
        SciRegion erRegion; SciImage erBin;
        rc = th.ManualThreshold(cur, roi, 128, 255, SCI_THRESHOLD_TYPE_WHITE, 0, &erBin, &erRegion);
        if (rc) { std::printf("re-threshold rc=%ld\n", rc); return 1; }
        SciRegionArray erBlobs; SciMatrix erFeat;
        rc = runBlob(ba, erRegion, img, roi, 0.0, (double)W * H, false, &erBlobs, &erFeat);
        if (rc) { std::printf("blob on eroded rc=%ld\n", rc); return 1; }
        std::vector<BlobRec> er = featureTable(rf, erBlobs);
        std::vector<double> nearA; int glob = 0;
        for (const BlobRec& r : er) {
            if (r.area >= 120) ++glob;
            if (r.area >= 40 && std::fabs(r.cx - merged->cx) < 35 && std::fabs(r.cy - merged->cy) < 35)
                nearA.push_back(r.area);
        }
        std::sort(nearA.begin(), nearA.end(), std::greater<double>());
        std::printf("pieces near merged(>=40px)=%d  global chips(>=120px)=%d\n", (int)nearA.size(), glob);
        if (sepIter < 0 && nearA.size() >= 2) {
            sepIter = iter; sepA1 = nearA[0]; sepA2 = nearA[1]; globalAfter = glob;
            std::vector<unsigned char> vEr = toVec(cur, W, H);
            saveZoom(vEr, zx, zy, zw, zh, 8, "touching_separated");
        }
    }
    if (sepIter < 0) {
        std::printf("erosion did not yield 2 pieces near merged blob in 3 iters\n");
        // 仍保存一张腐蚀后特写，保证图存在
        std::vector<unsigned char> vEr = toVec(cur, W, H);
        saveZoom(vEr, zx, zy, zw, zh, 8, "touching_separated");
    } else {
        std::printf("after %d erosion(s): pair splits into 2 pieces of %.0f + %.0f px (nominal single %.0f)\n",
                    sepIter, sepA1, sepA2, nominal);
        std::printf("collateral: global chip count %d -> %d (single chips fragment under erosion)\n",
                    baseGlobal, globalAfter);
    }

    std::printf("\nCH23 EXAMPLE OK\n");
    return 0;
}
