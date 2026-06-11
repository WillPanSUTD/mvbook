// 第 25 章 形状特征：骨架(8.3) / 灰度特征(8.4) / 角点提取(8.10)
#pragma warning(disable:4828)   // SDK 头文件为 GBK 编码
#include "SciData.h"
#include "SciSvSkeleton.h"
#include "SciSvGreyFeature.h"
#include "SciSvCornerExtraction.h"
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cmath>
#include <vector>

static const int W = 480, H = 360;   // 骨架/角点场景
static const int GW = 480, GH = 200; // 灰度特征场景

// ---------- 基础工具 ----------

static void fillRect(std::vector<unsigned char>& img, int w,
                     int r0, int r1, int c0, int c1, unsigned char v) {
    for (int r = r0; r < r1; ++r)
        for (int c = c0; c < c1; ++c) img[r * w + c] = v;
}

// 沿线段密集冲压半径 2.5 的圆盘 -> 任意方向约 5px 宽的走线
static void stampLine(std::vector<unsigned char>& img, int w, int h,
                      double x0, double y0, double x1, double y1) {
    double dx = x1 - x0, dy = y1 - y0;
    double len = std::sqrt(dx * dx + dy * dy);
    int steps = (int)(len * 2) + 1;
    for (int s = 0; s <= steps; ++s) {
        double cx = x0 + dx * s / steps, cy = y0 + dy * s / steps;
        for (int oy = -3; oy <= 3; ++oy)
            for (int ox = -3; ox <= 3; ++ox) {
                int px = (int)std::lround(cx) + ox, py = (int)std::lround(cy) + oy;
                if (px < 0 || px >= w || py < 0 || py >= h) continue;
                double ddx = px - cx, ddy = py - cy;
                if (ddx * ddx + ddy * ddy <= 6.25) img[py * w + px] = 255;
            }
    }
}

static void drawCross(std::vector<unsigned char>& buf, int w, int h,
                      double x, double y, int arm, unsigned char v) {
    int cx = (int)std::lround(x), cy = (int)std::lround(y);
    for (int d = -arm; d <= arm; ++d) {
        if (cx + d >= 0 && cx + d < w && cy >= 0 && cy < h) buf[cy * w + cx + d] = v;
        if (cy + d >= 0 && cy + d < h && cx >= 0 && cx < w) buf[(cy + d) * w + cx] = v;
    }
}

static void saveBuf(const std::vector<unsigned char>& buf, int w, int h, const char* name) {
    std::vector<unsigned char> copy = buf;
    SciImage img(copy.data(), w, h, w, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\shape_features\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

static long countFg(const std::vector<unsigned char>& buf, int w,
                    int r0, int r1, int c0, int c1) {
    long n = 0;
    for (int r = r0; r < r1; ++r)
        for (int c = c0; c < c1; ++c) if (buf[r * w + c] >= 128) ++n;
    return n;
}

// 确定性高斯噪声：xorshift64 + Box-Muller（不依赖 std::normal_distribution 的实现差异）
static uint64_t rngState = 0x9E3779B97F4A7C15ull;
static double rndU() {           // (0,1)
    rngState ^= rngState << 13; rngState ^= rngState >> 7; rngState ^= rngState << 17;
    return ((rngState >> 11) + 1.0) / 9007199254740994.0;
}
static double rndGauss(double sigma) {
    double u1 = rndU(), u2 = rndU();
    return sigma * std::sqrt(-2.0 * std::log(u1)) * std::cos(6.283185307179586 * u2);
}

// 把轮廓数组栅格化进缓冲，返回唯一像素数
static long rasterContours(SciContourArray& arr, std::vector<unsigned char>& buf, int w, int h) {
    long n = 0;
    for (int i = 0; i < arr.Length(); ++i) {
        SciContour c = arr[i];
        SciPointArray pts;
        c.ToPointArray(&pts);
        for (int j = 0; j < pts.Length(); ++j) {
            int x = (int)std::lround(pts[j].x), y = (int)std::lround(pts[j].y);
            if (x < 0 || x >= w || y < 0 || y >= h) continue;
            if (!buf[y * w + x]) { buf[y * w + x] = 1; ++n; }
        }
    }
    return n;
}

// ==================== 1. 骨架 ====================
//   A. Y 形分叉走线，5px 宽（圆盘冲压，含两条斜枝）
//   B. L 形走线，5px 宽（轴对齐，宽度 GT 精确为 5）
//   C. 带孔团块（骨架应形成围绕孔的闭环）
static void runSkeleton() {
    std::vector<unsigned char> scene(W * H, 0);
    // A. Y：茎 (120,190)->(120,120)，两枝到 (70,50)/(170,50)
    stampLine(scene, W, H, 120, 190, 120, 120);
    stampLine(scene, W, H, 120, 120,  70,  50);
    stampLine(scene, W, H, 120, 120, 170,  50);
    // B. L：横臂 rows[300,305) cols[60,220)，竖臂 rows[200,305) cols[60,65)
    fillRect(scene, W, 300, 305, 60, 220, 255);
    fillRect(scene, W, 200, 305, 60,  65, 255);
    // C. 带孔团块 rows[60,180) cols[280,420)，孔 rows[100,140) cols[330,370)
    fillRect(scene, W,  60, 180, 280, 420, 255);
    fillRect(scene, W, 100, 140, 330, 370, 0);
    saveBuf(scene, W, H, "skeleton_scene");

    SciImage src(scene.data(), W, H, W, 1, SCI_IMAGE_8U);
    SciROI roi;
    SciPoint tl(0, 0), br(W, H);            // GenRect1 右下端点排他
    roi.GenRect1(tl, br);

    SCIMV::SciSvSkeleton sk;
    SciContourArray arr;
    long rc = sk.Skeleton(src, roi, &arr);
    std::printf("Skeleton rc=%ld contours=%d\n", rc, arr.Length()); if (rc) std::exit(1);

    std::vector<unsigned char> skBuf(W * H, 0);
    long skPx = rasterContours(arr, skBuf, W, H);
    long fgPx = countFg(scene, W, 0, H, 0, W);
    std::printf("scene fg px=%ld  skeleton px=%ld  (reduction %.1fx)\n",
                fgPx, skPx, (double)fgPx / skPx);

    // 渲染：场景压暗为 100，骨架置 255
    std::vector<unsigned char> vis(W * H);
    for (int i = 0; i < W * H; ++i) vis[i] = skBuf[i] ? 255 : (scene[i] ? 100 : 0);
    saveBuf(vis, W, H, "skeleton_result");

    // Y 形走线的端点/交叉点：取落在 Y 包围盒内的最长轮廓
    int yIdx = -1, yLen = 0;
    for (int i = 0; i < arr.Length(); ++i) {
        SciContour c = arr[i];
        SciPointArray pts; c.ToPointArray(&pts);
        if (pts.Length() == 0) continue;
        bool inY = true;                       // Y 完全位于 x<230, y<210 的包围盒内
        for (int j = 0; j < pts.Length() && inY; ++j)
            inY = pts[j].x < 230 && pts[j].y < 210;
        if (inY && pts.Length() > yLen) { yLen = pts.Length(); yIdx = i; }
    }
    if (yIdx >= 0) {
        SciContour yC = arr[yIdx];
        SciPointArray ends, juncs;
        rc = sk.ExtractJunctions(yC, &ends, &juncs);
        std::printf("ExtractJunctions(Y) rc=%ld endpoints=%d junctions=%d (GT 3 / 1)\n",
                    rc, ends.Length(), juncs.Length());
        if (rc) std::exit(1);
        for (int i = 0; i < ends.Length(); ++i)
            std::printf("  end[%d]  = (%.0f, %.0f)\n", i, ends[i].x, ends[i].y);
        for (int i = 0; i < juncs.Length(); ++i)
            std::printf("  junc[%d] = (%.0f, %.0f)\n", i, juncs[i].x, juncs[i].y);
    } else {
        std::printf("WARN: no contour found in Y bounding box\n");
    }

    // 应用：走线宽度 = 面积 / 骨架长度（对 L 走线，GT = 5px）
    SciROI roiL;
    SciPoint tlL(50, 190), brL(230, 320);
    roiL.GenRect1(tlL, brL);
    SciContourArray arrL;
    rc = sk.Skeleton(src, roiL, &arrL);
    std::printf("Skeleton(L ROI) rc=%ld contours=%d\n", rc, arrL.Length()); if (rc) std::exit(1);
    std::vector<unsigned char> skL(W * H, 0);
    long skLpx = rasterContours(arrL, skL, W, H);
    long areaL = countFg(scene, W, 190, 320, 50, 230);
    std::printf("L trace: area=%ld  skeleton len=%ld  width=area/len=%.2f px (GT 5.00)\n",
                areaL, skLpx, (double)areaL / skLpx);
}

// ==================== 2. 灰度特征 ====================
// 4 个 100x100 纹理块：均匀 140 / 高对比棋盘(40,240, 8px 格) / 水平渐变 40->240 / 噪声 μ=140 σ=20
static void runGreyFeatures() {
    std::vector<unsigned char> g(GW * GH, 20);
    const int pr = 50, pc[4] = { 20, 140, 260, 380 }, PS = 100;
    // A 均匀
    fillRect(g, GW, pr, pr + PS, pc[0], pc[0] + PS, 140);
    // B 棋盘
    for (int r = 0; r < PS; ++r)
        for (int c = 0; c < PS; ++c)
            g[(pr + r) * GW + pc[1] + c] = ((r / 8 + c / 8) % 2) ? 240 : 40;
    // C 渐变
    for (int r = 0; r < PS; ++r)
        for (int c = 0; c < PS; ++c)
            g[(pr + r) * GW + pc[2] + c] = (unsigned char)(40 + 200 * c / (PS - 1));
    // D 噪声（固定种子）
    rngState = 0x9E3779B97F4A7C15ull;
    for (int r = 0; r < PS; ++r)
        for (int c = 0; c < PS; ++c) {
            double v = 140.0 + rndGauss(20.0);
            g[(pr + r) * GW + pc[3] + c] = (unsigned char)(v < 0 ? 0 : (v > 255 ? 255 : v + 0.5));
        }
    saveBuf(g, GW, GH, "gray_regions");

    SciImage src(g.data(), GW, GH, GW, 1, SCI_IMAGE_8U);
    SCIMV::SciSvGreyFeature gf;
    const char* names[4] = { "uniform140", "checker", "gradient", "noise s20" };

    std::printf("\n-- grey features per 100x100 region --\n");
    std::printf("%-11s %7s %7s | %8s %7s | %8s %7s %7s %7s %9s\n",
                "region", "mean", "std", "entropy", "aniso",
                "glcmEnt", "energy", "homog", "corr", "contrast");
    for (int k = 0; k < 4; ++k) {
        // 手算 mean/std（约定：CaculateHist 的 stdValue 不是灰度 std）
        double sum = 0, sum2 = 0;
        for (int r = 0; r < PS; ++r)
            for (int c = 0; c < PS; ++c) {
                double v = g[(pr + r) * GW + pc[k] + c];
                sum += v; sum2 += v * v;
            }
        double mean = sum / (PS * PS);
        double stdv = std::sqrt(sum2 / (PS * PS) - mean * mean);

        SciROI roi;
        SciPoint tl(pc[k], pr), br(pc[k] + PS, pr + PS);  // 排他端点
        roi.GenRect1(tl, br);

        double ent = 0, aniso = 0;
        long rc = gf.GetEntropyGreyFeature(src, roi, &ent, &aniso);
        if (rc) { std::printf("GetEntropyGreyFeature rc=%ld\n", rc); std::exit(1); }

        double ge = 0, en = 0, corr = 0, homog = 0, contr = 0;
        rc = gf.GetGLCMFeature(src, roi, SCI_SV_GREYFEATURE_GLCM_DIRECTION_HORIZONTAL, 16,
                               &ge, &en, &corr, &homog, &contr);
        if (rc) { std::printf("GetGLCMFeature rc=%ld\n", rc); std::exit(1); }

        std::printf("%-11s %7.2f %7.2f | %8.4f %7.4f | %8.4f %7.4f %7.4f %7.4f %9.4f\n",
                    names[k], mean, stdv, ent, aniso, ge, en, homog, corr, contr);
    }
}

// ==================== 3. 角点 ====================
// L 形六边形板（6 个直角，GT 已知）+ 圆角矩形干扰件（r=25 圆角，无尖角）
static void runCorners() {
    std::vector<unsigned char> scene(W * H, 40);
    // L 形板 = rows[80,260)x cols[100,170) ∪ rows[80,150)x cols[100,260)，灰度 200
    fillRect(scene, W, 80, 260, 100, 170, 200);
    fillRect(scene, W, 80, 150, 100, 260, 200);
    // 圆角矩形 x[320,440) y[80,200) r=25
    {
        const int x0 = 320, x1 = 440, y0 = 80, y1 = 200, rr = 25;
        for (int y = y0; y < y1; ++y)
            for (int x = x0; x < x1; ++x) {
                double dx = 0, dy = 0;
                if (x < x0 + rr) dx = x0 + rr - 0.5 - x;
                if (x >= x1 - rr) dx = x - (x1 - rr - 0.5);
                if (y < y0 + rr) dy = y0 + rr - 0.5 - y;
                if (y >= y1 - rr) dy = y - (y1 - rr - 0.5);
                if (dx * dx + dy * dy <= (double)rr * rr) scene[y * W + x] = 200;
            }
    }
    // GT：L 板的 6 个角（像素坐标，含 1 个凹角）
    const double gtx[6] = { 100, 259, 259, 170, 169, 100 };
    const double gty[6] = {  80,  80, 149, 150, 259, 259 };

    SciImage src(scene.data(), W, H, W, 1, SCI_IMAGE_8U);
    SciROI roi;
    SciPoint tl(0, 0), br(W, H);
    roi.GenRect1(tl, br);
    SCIMV::SciSvCornerExtraction ce;

    // 强阈值：filterRatio=0.30 只留尖角
    SciPointArray strongPts;
    long rc = ce.ExtractCorners(src, roi, 0 /*Harris*/, 5, 50, 0.30, 10, &strongPts);
    std::printf("\nExtractCorners(Harris,block=5,ratio=0.30) rc=%ld count=%d (GT 6)\n",
                rc, strongPts.Length()); if (rc) std::exit(1);

    std::printf("%-4s %16s %16s %8s\n", "GT#", "GT(x,y)", "found(x,y)", "dist");
    for (int k = 0; k < 6; ++k) {
        double best = 1e9; int bi = -1;
        for (int i = 0; i < strongPts.Length(); ++i) {
            double d = std::hypot(strongPts[i].x - gtx[k], strongPts[i].y - gty[k]);
            if (d < best) { best = d; bi = i; }
        }
        if (bi >= 0)
            std::printf("%-4d (%6.1f,%6.1f) (%6.1f,%6.1f) %7.2f%s\n", k, gtx[k], gty[k],
                        strongPts[bi].x, strongPts[bi].y, best, best <= 2.0 ? "" : "  <-- >2px!");
        else
            std::printf("%-4d (%6.1f,%6.1f)   -- none --\n", k, gtx[k], gty[k]);
    }

    // 渲染：十字标注
    std::vector<unsigned char> vis = scene;
    for (int i = 0; i < strongPts.Length(); ++i)
        drawCross(vis, W, H, strongPts[i].x, strongPts[i].y, 6, 255);
    saveBuf(vis, W, H, "corners_result");

    // 参数敏感性：弱阈值把圆角也当成"角点"
    SciPointArray weakPts;
    rc = ce.ExtractCorners(src, roi, 0, 5, 50, 0.02, 10, &weakPts);
    std::printf("ExtractCorners(ratio=0.02) rc=%ld count=%d", rc, weakPts.Length());
    if (rc) std::exit(1);
    int onRounded = 0;
    for (int i = 0; i < weakPts.Length(); ++i)
        if (weakPts[i].x > 300 && weakPts[i].y > 60 && weakPts[i].y < 220) ++onRounded;
    std::printf("  (%d of them on the rounded distractor)\n", onRounded);
    std::printf("param sweep: ratio 0.30 -> %d corners, ratio 0.02 -> %d corners\n",
                strongPts.Length(), weakPts.Length());

    std::vector<unsigned char> vis2 = scene;
    for (int i = 0; i < weakPts.Length(); ++i)
        drawCross(vis2, W, H, weakPts[i].x, weakPts[i].y, 6, 255);
    saveBuf(vis2, W, H, "corners_weak");
}

int main() {
    runSkeleton();
    runGreyFeatures();
    runCorners();
    std::printf("\nCH25 EXAMPLE OK\n");
    return 0;
}
