// 第 20 章 卡尺测量与亚像素定位
//
// SDK 使用：
//   SciSvCaliper::Caliper —— 单边模式（mode=0/pattern=0）。实测本版 DLL 的若干怪癖：
//     * 只有 polarity1=2 能找到边（语义实测为"由黑到白"，与头文件注释相反；0/1 均报 122504007）；
//     * 边对（edge2Idx>=1）从不输出宽度（widthArr 恒为 0），微分卡尺 mode=1 恒报 122504007；
//     * 拟合线强制竖直（angle 恒 90），x = 各搜索行边缘位置的均值，坐标为像素角点约定（整数边界 +0.5）。
//     因此"卡尺宽度"用两次单边调用（direction=2 找右边缘、direction=3 找左边缘）的 x 差实现，
//     量出的是水平宽度 = 真实宽度 / cos(倾角)。
//   SciSvLineLocator::LinePointsLocator —— 亚像素边缘点（每条搜索线一个点），配合自写 LSQ 拟合
//     x = a*y + b（近竖直边，规避 FitLine 对竖直点集的缺陷），两线垂直距离即卡尺宽度。
//     projectWidth（投影宽度，垂直搜索方向的灰度平均）的重复精度收益在此演示。
#pragma warning(disable:4828)   // SDK 头文件为 GBK 编码，/utf-8 下抑制 C4828
#include "SciData.h"
#include "SciSvCaliper.h"
#include "SciSvLineLocator.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>

static const int W = 480, H = 360;
static const double PI = 3.14159265358979323846;
static const double EDGE_L = 180.3, EDGE_R = 300.3;   // 名义边缘位置（像素中心坐标），真值宽度 120.0
static const double TILT_DEG = 2.0;                   // 工件倾角
static const double GT_WIDTH = EDGE_R - EDGE_L;       // = 120.0（垂直于边缘的宽度）

// 合成场景：背景 200，暗条 60，边缘在旋转坐标 u 上位于 EDGE_L/EDGE_R。
// aa=true 时用解析抗锯齿渲染（1px 线性灰度斜坡，保留亚像素边缘相位）；
// aa=false 时按像素中心硬判决（边缘量化到像素栅格，亚像素信息被破坏）。
static std::vector<unsigned char> makeScene(double angDeg, double sigma, unsigned seed, bool aa) {
    std::vector<unsigned char> img(W * H);
    double a = angDeg * PI / 180.0, ca = std::cos(a), sa = std::sin(a);
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c) {
            double u = (c - 240.0) * ca + (r - 180.0) * sa + 240.0;   // 旋转坐标（等距变换，宽度不变）
            double cov;
            if (aa) {
                double l = u - EDGE_L + 0.5; l = l < 0 ? 0 : (l > 1 ? 1 : l);
                double rr = EDGE_R - u + 0.5; rr = rr < 0 ? 0 : (rr > 1 ? 1 : rr);
                cov = l * rr;                                          // 1px 斜坡的解析覆盖率
            } else {
                cov = (u >= EDGE_L && u <= EDGE_R) ? 1.0 : 0.0;        // 硬边缘
            }
            img[r * W + c] = (unsigned char)(200.0 - 140.0 * cov + 0.5);
        }
    if (sigma > 0) {
        std::mt19937 rng(seed);
        std::normal_distribution<double> n(0.0, sigma);
        for (auto& p : img) {
            int v = (int)(p + n(rng) + 0.5);
            p = (unsigned char)(v < 0 ? 0 : (v > 255 ? 255 : v));
        }
    }
    return img;
}

static void saveImg(std::vector<unsigned char> buf, int w, int h, const char* name) {
    SciImage img(buf.data(), w, h, w, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\caliper_measurement\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

static void drawLine(std::vector<unsigned char>& buf, int x0, int y0, int x1, int y1, unsigned char v) {
    int dx = std::abs(x1 - x0), sx = x0 < x1 ? 1 : -1;
    int dy = -std::abs(y1 - y0), sy = y0 < y1 ? 1 : -1;
    int err = dx + dy;
    for (;;) {
        if (x0 >= 0 && x0 < W && y0 >= 0 && y0 < H) buf[y0 * W + x0] = v;
        if (x0 == x1 && y0 == y1) break;
        int e2 = 2 * err;
        if (e2 >= dy) { err += dy; x0 += sx; }
        if (e2 <= dx) { err += dx; y0 += sy; }
    }
}

static void drawCross(std::vector<unsigned char>& buf, double x, double y, unsigned char v) {
    int cx = (int)(x + 0.5), cy = (int)(y + 0.5);
    for (int d = -3; d <= 3; ++d) {
        if (cx + d >= 0 && cx + d < W && cy >= 0 && cy < H) buf[cy * W + cx + d] = v;
        if (cy + d >= 0 && cy + d < H && cx >= 0 && cx < W) buf[(cy + d) * W + cx] = v;
    }
}

static void drawRect(std::vector<unsigned char>& buf, int x0, int y0, int x1, int y1, unsigned char v) {
    drawLine(buf, x0, y0, x1, y0, v);
    drawLine(buf, x1, y0, x1, y1, v);
    drawLine(buf, x1, y1, x0, y1, v);
    drawLine(buf, x0, y1, x0, y0, v);
}

static void stats(const std::vector<double>& v, double* mean, double* sd, double* mn, double* mx) {
    double s = 0, s2 = 0; *mn = 1e9; *mx = -1e9;
    for (double w : v) { s += w; s2 += w * w; if (w < *mn) *mn = w; if (w > *mx) *mx = w; }
    *mean = s / v.size();
    double var = s2 / v.size() - *mean * *mean;
    *sd = std::sqrt(var > 0 ? var : 0);
}

// ---- SDK 卡尺：单边模式。direction=2 从左到右找右边缘（暗->亮），direction=3 从右到左找左边缘。
// 返回拟合（竖直）边缘线的 x（像素角点约定），失败返回 -1。
static double sdkEdgeX(SciImage& src, int direction) {
    SciROI roi;
    SciPoint tl(150, 80), br(340, 280);
    roi.GenRect1(tl, br);
    SciRegion region;
    EdgeDirection dir;
    dir.direction1 = direction; dir.direction2 = direction;
    dir.polarity1 = 2;          // 实测唯一可用极性（沿搜索方向暗->亮；与头文件注释相反）
    dir.polarity2 = 0;
    EdgeFilter filter;
    filter.searchLineCount = 20; filter.edgeWidth = 2; filter.projectWidth = 1;
    filter.sensitivity = 30; filter.strengthThresh = 30; filter.strengthLimit = 255;
    EdgeScoring scoring;
    scoring.maxResultNum = 5; scoring.expectDist = 120; scoring.sortMethod = 0;
    double avg = 0;
    SciVarArray widthArr, scoreArr, ang1Arr, ang2Arr;
    int mxi = -1, mni = -1;
    SciPointArray pos1, pos2;
    SCIMV::SciSvCaliper cal;
    long rc = cal.Caliper(src, roi, region, /*mode 卡尺*/0, dir, filter, /*trend*/0,
                          /*pattern 指定边缘*/0, /*edge1Idx*/1, /*edge2Idx 单边*/0, scoring,
                          &avg, &widthArr, &scoreArr, &mxi, &mni, &pos1, &ang1Arr, &pos2, &ang2Arr);
    if (rc != 0 || pos1.Length() < 2) { std::printf("SciSvCaliper d=%d rc=%ld\n", direction, rc); return -1; }
    return 0.5 * (pos1[0].x + pos1[1].x);   // 拟合线两端点（强制竖直，x 相同）
}

// ---- LinePointsLocator 找一条近竖直边缘的亚像素点集，并自拟合 x = a*y + b
static bool llEdgeFit(SciImage& src, int x0, int x1, int polarity, int projectWidth,
                      double* a, double* b, SciPointArray* outPts = NULL) {
    SciROI roi;
    SciPoint tl(x0, 60), br(x1, 300);
    roi.GenRect1(tl, br);
    SciRegion region;
    SCIMV::SciSvLineLocator loc;
    SciPointArray pts;
    long rc = loc.LinePointsLocator(src, roi, region, /*strengthThresh*/30, /*direction 左->右*/2,
                                    polarity, /*edgeWidth*/2, projectWidth, /*edgeType 最佳*/2,
                                    /*searchLineCount*/16, /*findPointType 一阶导*/1, &pts);
    if (rc != 0 || pts.Length() < 8) {
        std::printf("LinePointsLocator rc=%ld pts=%d\n", rc, pts.Length());
        return false;
    }
    double sy = 0, sx = 0, syy = 0, sxy = 0;
    int n = pts.Length();
    for (int i = 0; i < n; ++i) {
        sy += pts[i].y; sx += pts[i].x;
        syy += pts[i].y * pts[i].y; sxy += pts[i].x * pts[i].y;
    }
    double d = n * syy - sy * sy;
    *a = (n * sxy - sx * sy) / d;
    *b = (sx - *a * sy) / n;
    if (outPts) *outPts = pts;
    return true;
}

// 两条近平行边缘线的垂直距离（在 ROI 中心高度评估）
static double llWidth(SciImage& src, int projectWidth, SciPointArray* ptsL = NULL, SciPointArray* ptsR = NULL,
                      double* xLeft = NULL, double* fitA = NULL) {
    double a1, b1, a2, b2;
    if (!llEdgeFit(src, 150, 215, /*白->黑*/1, projectWidth, &a1, &b1, ptsL)) return -1;
    if (!llEdgeFit(src, 270, 335, /*黑->白*/0, projectWidth, &a2, &b2, ptsR)) return -1;
    double yc = 180.0;
    double xl = a1 * yc + b1, xr = a2 * yc + b2;
    double am = 0.5 * (a1 + a2);
    if (xLeft) *xLeft = xl;
    if (fitA) *fitA = a1;
    return (xr - xl) / std::sqrt(1.0 + am * am);
}

int main() {
    // ---------- 1. 场景：480x360，暗条名义宽度恰 120.0 px（解析抗锯齿亚像素边缘），倾 2°，噪声 σ=4
    auto scene = makeScene(TILT_DEG, 4.0, 42, true);
    saveImg(scene, W, H, "scene");
    SciImage src(scene.data(), W, H, W, 1, SCI_IMAGE_8U);

    double gtHoriz = GT_WIDTH / std::cos(TILT_DEG * PI / 180.0);   // 水平方向真值 = 120.073

    // ---------- 2. SDK 卡尺：两次单边调用组成边对
    double xR = sdkEdgeX(src, 2);     // 从左到右：搜到右边缘（暗->亮）
    double xL = sdkEdgeX(src, 3);     // 从右到左：搜到左边缘（暗->亮）
    if (xR < 0 || xL < 0) return 1;
    double wSdk = xR - xL;            // 两条竖直拟合线的水平距离
    std::printf("SDK Caliper: xL=%.4f xR=%.4f width=%.4f (GT horiz=%.4f, GT perp=%.1f, err=%.4f)\n",
                xL, xR, wSdk, gtHoriz, GT_WIDTH, wSdk - gtHoriz);

    // LinePointsLocator + 自拟合（垂直宽度，作为本章亚像素测量主力）
    SciPointArray ptsL, ptsR;
    double xlFit = 0, slope = 0;
    double wLL = llWidth(src, 15, &ptsL, &ptsR, &xlFit, &slope);
    if (wLL < 0) return 1;
    std::printf("LinePointsLocator caliper: width=%.4f (GT=%.1f, err=%+.4f), fitted tilt=%.3f deg (GT=2.0)\n",
                wLL, GT_WIDTH, wLL - GT_WIDTH, std::atan(-slope) * 180.0 / PI);

    // 结果图：卡尺 ROI + SDK 拟合边缘线 + 亚像素边缘点
    {
        auto vis = scene;
        drawRect(vis, 150, 80, 339, 279, 255);                       // SDK 卡尺 ROI
        for (int r = 80; r < 280; ++r) {                             // SDK 拟合的两条（竖直）边缘线
            int cl = (int)(xL + 0.5), cr = (int)(xR + 0.5);
            if (cl >= 0 && cl < W) vis[r * W + cl] = 255;
            if (cr >= 0 && cr < W) vis[r * W + cr] = 0;
        }
        for (int i = 0; i < ptsL.Length(); ++i) drawCross(vis, ptsL[i].x, ptsL[i].y, 255);
        for (int i = 0; i < ptsR.Length(); ++i) drawCross(vis, ptsR[i].x, ptsR[i].y, 0);
        saveImg(vis, W, H, "caliper_result");
    }

    // ---------- 3. 重复精度研究：50 次独立噪声试验（种子 1000+t，逐试验固定）
    std::vector<double> wsSdk, wsPw1, wsPw15;
    for (int t = 0; t < 50; ++t) {
        auto buf = makeScene(TILT_DEG, 4.0, 1000 + t, true);
        SciImage img(buf.data(), W, H, W, 1, SCI_IMAGE_8U);
        double r = sdkEdgeX(img, 2), l = sdkEdgeX(img, 3);
        if (r < 0 || l < 0) return 1;
        wsSdk.push_back(r - l);
        double w1 = llWidth(img, 1);          // 无投影平均
        double w15 = llWidth(img, 15);        // 垂直搜索方向 15px 投影平均
        if (w1 < 0 || w15 < 0) return 1;
        wsPw1.push_back(w1);
        wsPw15.push_back(w15);
    }
    double m, sd, mn, mx;
    stats(wsSdk, &m, &sd, &mn, &mx);
    std::printf("Repeatability SDK caliper (50 trials):     mean=%.4f std=%.4f min=%.4f max=%.4f (GT horiz=%.4f)\n",
                m, sd, mn, mx, gtHoriz);
    double sd1, sd15;
    stats(wsPw1, &m, &sd1, &mn, &mx);
    std::printf("Repeatability LL projectWidth=1  (50 trials): mean=%.4f std=%.4f min=%.4f max=%.4f\n", m, sd1, mn, mx);
    double meanAA15;
    stats(wsPw15, &meanAA15, &sd15, &mn, &mx);
    std::printf("Repeatability LL projectWidth=15 (50 trials): mean=%.4f std=%.4f min=%.4f max=%.4f\n", meanAA15, sd15, mn, mx);
    std::printf("projection averaging gain: std %.4f -> %.4f (x%.1f better)\n", sd1, sd15, sd1 / sd15);

    // ---------- 4. 边缘剖面与亚像素定位可视化（左边缘，y=180 一条扫描线 + 15 行投影平均）
    {
        const int X0 = 168, X1 = 193, NPRO = X1 - X0 + 1;
        std::vector<double> raw(NPRO), avg(NPRO, 0.0);
        for (int i = 0; i < NPRO; ++i) raw[i] = scene[180 * W + X0 + i];
        for (int r = 173; r <= 187; ++r)                       // 15 行投影平均（卡尺的降噪手段）
            for (int i = 0; i < NPRO; ++i) avg[i] += scene[r * W + X0 + i];
        for (auto& v : avg) v /= 15.0;
        // 平均剖面的一阶差分极小值 + 抛物线插值 -> 亚像素边缘位置
        int kBest = 1;
        double dBest = 0;
        std::vector<double> diff(NPRO - 1);
        for (int i = 0; i + 1 < NPRO; ++i) {
            diff[i] = avg[i + 1] - avg[i];
            if (diff[i] < dBest) { dBest = diff[i]; kBest = i; }
        }
        double d0 = diff[kBest - 1], d1 = diff[kBest], d2 = diff[kBest + 1];
        double denom = d0 - 2 * d1 + d2;
        double delta = denom != 0 ? 0.5 * (d0 - d2) / denom : 0;
        double xSub = X0 + kBest + 0.5 + delta;                 // 像素中心坐标
        std::printf("Edge profile @y=180: gradient-min at x=%d..%d, parabola subpixel edge=%.3f "
                    "(LL fitted line @y=180: %.3f, both pixel-center coords)\n",
                    X0 + kBest, X0 + kBest + 1, xSub, xlFit - 0.5);   // LL 输出为角点约定，-0.5 转像素中心
        // 绘图：480x360，x 轴 = 像素列，y 轴 = 灰度 0..255
        std::vector<unsigned char> plot(W * H, 255);
        const int PL = 50, PR = 460, PT = 40, PB = 320;
        auto px = [&](double x) { return PL + (int)((x - X0) / (double)(NPRO - 1) * (PR - PL) + 0.5); };
        auto py = [&](double g) { return PB - (int)(g / 255.0 * (PB - PT) + 0.5); };
        drawLine(plot, PL, PB, PR, PB, 0);
        drawLine(plot, PL, PB, PL, PT, 0);
        for (int i = 0; i < NPRO; i += 5) drawLine(plot, px(X0 + i), PB, px(X0 + i), PB + 5, 0);
        for (int g = 0; g <= 250; g += 50) drawLine(plot, PL - 5, py(g), PL, py(g), 0);
        for (int i = 0; i < NPRO; ++i) {                        // 原始单行采样：灰色小方块
            int cx = px(X0 + i), cy = py(raw[i]);
            for (int rr = cy - 2; rr <= cy + 2; ++rr)
                for (int cc = cx - 2; cc <= cx + 2; ++cc)
                    if (rr >= 0 && rr < H && cc >= 0 && cc < W) plot[rr * W + cc] = 160;
        }
        for (int i = 1; i < NPRO; ++i)                          // 平均剖面：黑色折线
            drawLine(plot, px(X0 + i - 1), py(avg[i - 1]), px(X0 + i), py(avg[i]), 0);
        int xe = px(xSub);                                      // 亚像素边缘位置：竖直虚线
        for (int r = PT; r <= PB; r += 6) drawLine(plot, xe, r, xe, r + 2, 0);
        saveImg(plot, W, H, "edge_profile");
    }

    // ---------- 5. 偏差检验：抗锯齿渲染 vs 硬边缘渲染
    // 5a. 无噪声、无旋转：量化偏差直接可见
    {
        auto bufAA = makeScene(0.0, 0.0, 0, true);
        auto bufHd = makeScene(0.0, 0.0, 0, false);
        SciImage iAA(bufAA.data(), W, H, W, 1, SCI_IMAGE_8U);
        SciImage iHd(bufHd.data(), W, H, W, 1, SCI_IMAGE_8U);
        double xAA = 0, xHd = 0;
        double wAA = llWidth(iAA, 15, NULL, NULL, &xAA);
        double wHd = llWidth(iHd, 15, NULL, NULL, &xHd);
        if (wAA < 0 || wHd < 0) return 1;
        std::printf("Bias (no noise, no tilt): AA  edge x=%.3f (GT %.1f, bias %+.3f), width=%.4f (bias %+.4f)\n",
                    xAA - 0.5, EDGE_L, xAA - 0.5 - EDGE_L, wAA, wAA - GT_WIDTH);
        std::printf("Bias (no noise, no tilt): HARD edge x=%.3f (GT %.1f, bias %+.3f), width=%.4f (bias %+.4f)\n",
                    xHd - 0.5, EDGE_L, xHd - 0.5 - EDGE_L, wHd, wHd - GT_WIDTH);
        std::printf("  -> 硬边缘把 180.3 量化到像素栅格(180.5)，位置偏差 +0.2 px；两端相位相同故宽度偏差互相抵消\n");
    }
    // 5b. 有噪声 + 2° 倾斜的 50 次硬边缘试验：噪声/倾斜抖动使量化偏差平均化
    {
        std::vector<double> wsHd;
        for (int t = 0; t < 50; ++t) {
            auto buf = makeScene(TILT_DEG, 4.0, 1000 + t, false);
            SciImage img(buf.data(), W, H, W, 1, SCI_IMAGE_8U);
            double w = llWidth(img, 15);
            if (w < 0) return 1;
            wsHd.push_back(w);
        }
        double mh, sh, mnh, mxh;
        stats(wsHd, &mh, &sh, &mnh, &mxh);
        std::printf("Bias (sigma=4, tilt=2deg, 50 trials): AA mean=%.4f (bias %+.4f) vs HARD mean=%.4f (bias %+.4f)\n",
                    meanAA15, meanAA15 - GT_WIDTH, mh, mh - GT_WIDTH);
    }

    // ---------- 6. 左边缘 8 倍放大对比图：抗锯齿斜坡 vs 硬边缘阶梯（无噪声、2° 倾斜）
    {
        auto bufAA = makeScene(TILT_DEG, 0.0, 0, true);
        auto bufHd = makeScene(TILT_DEG, 0.0, 0, false);
        const int CX0 = 174, CW = 18, CY0 = 165, CH = 30, Z = 8, GAP = 8;
        int zw = CW * Z * 2 + GAP, zh = CH * Z;
        std::vector<unsigned char> zoom(zw * zh, 255);
        for (int pass = 0; pass < 2; ++pass) {
            const auto& s = pass == 0 ? bufAA : bufHd;
            int ox = pass * (CW * Z + GAP);
            for (int r = 0; r < CH * Z; ++r)
                for (int c = 0; c < CW * Z; ++c)
                    zoom[r * zw + ox + c] = s[(CY0 + r / Z) * W + CX0 + c / Z];
        }
        saveImg(zoom, zw, zh, "edge_zoom");
    }

    std::printf("CH20 EXAMPLE OK (SDK caliper w=%.4f; LL w=%.4f; std pw1=%.4f pw15=%.4f)\n",
                wSdk, wLL, sd1, sd15);
    return 0;
}
