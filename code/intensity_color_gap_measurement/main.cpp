#pragma warning(disable:4828) // SDK 头文件为 GBK 编码
#include "SciData.h"
#include "SciSvIntensityMeasurement.h"
#include "SciSvColorMeasurement.h"
#include "SciSvPitchMeasurer.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>

static unsigned char clamp8(double v) {
    return (unsigned char)(v < 0 ? 0 : (v > 255 ? 255 : v + 0.5));
}

// 统一保存：channels=1 灰度 / channels=3 BGR 交错
static void saveImg(const std::vector<unsigned char>& buf, int w, int h, int ch, const char* name) {
    SciImage img(const_cast<unsigned char*>(buf.data()), w * ch, h, w, ch, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\intensity_color_gap_measurement\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

// ============================================================
// 第一部分：亮度测量（SciSvIntensityMeasurement）
// 场景：4 颗 LED 圆斑，名义亮度 220/180/220/100；第 2 颗实际只有 140（暗灯缺陷）
// ============================================================
static const int W1 = 520, H1 = 200;
static const int    NLED = 4;
static const double LED_CX[NLED] = { 80, 200, 320, 440 };
static const double LED_CY = 100, LED_R = 30, ROI_R = 24;
static const double LED_NOMINAL[NLED] = { 220, 180, 220, 100 };  // 设计亮度
static const double LED_ACTUAL[NLED] = { 220, 180, 140, 100 };  // 实际渲染（#2 偏暗）
static const double BG1 = 30, NOISE1 = 4.0;
static const double DIM_TOL = 40.0;          // 实测均值低于名义值超过 40 灰度级判为暗灯

static std::vector<unsigned char> makeIntensityScene() {
    std::vector<unsigned char> img((size_t)W1 * H1, (unsigned char)BG1);
    for (int y = 0; y < H1; ++y)
        for (int x = 0; x < W1; ++x)
            for (int k = 0; k < NLED; ++k) {
                double dx = x - LED_CX[k], dy = y - LED_CY;
                if (dx * dx + dy * dy < LED_R * LED_R) img[(size_t)y * W1 + x] = clamp8(LED_ACTUAL[k]);
            }
    std::mt19937 rng(22);
    std::normal_distribution<double> noise(0.0, NOISE1);
    for (auto& p : img) p = clamp8(p + noise(rng));
    return img;
}

static void drawCircleOutline(std::vector<unsigned char>& buf, int w, int h,
                              double cx, double cy, double r, unsigned char val) {
    for (int t = 0; t < 720; ++t) {
        double a = t * 3.14159265358979 / 360.0;
        int x = (int)(cx + r * std::cos(a) + 0.5), y = (int)(cy + r * std::sin(a) + 0.5);
        if (x >= 0 && x < w && y >= 0 && y < h) buf[(size_t)y * w + x] = val;
    }
}

// 缺陷标记：圆斑上画对角十字
static void drawDefectCross(std::vector<unsigned char>& buf, int w, int h,
                            double cx, double cy, double r, unsigned char val) {
    for (int d = -(int)r; d <= (int)r; ++d)
        for (int t = -1; t <= 1; ++t) {
            int x1 = (int)cx + d + t, y1 = (int)cy + d, x2 = (int)cx + d + t, y2 = (int)cy - d;
            if (x1 >= 0 && x1 < w && y1 >= 0 && y1 < h) buf[(size_t)y1 * w + x1] = val;
            if (x2 >= 0 && x2 < w && y2 >= 0 && y2 < h) buf[(size_t)y2 * w + x2] = val;
        }
}

// ============================================================
// 第二部分：颜色测量（SciSvColorMeasurement）
// 场景：4 个色块（蓝/绿/红/橙红），其中红与橙红目视接近，用 ΔE 量化区分
// ============================================================
static const int W2 = 480, H2 = 120, CELL2 = 120;
static const unsigned char PATCH_BGR[4][3] = {
    { 200,  80,  40 },   // P0 blue
    {  60, 180,  60 },   // P1 green
    {  40,  40, 200 },   // P2 red
    {  45,  60, 205 },   // P3 red-orange（与 P2 目视接近）
};
static const char* PNAME[4] = { "blue", "green", "red", "red-orange" };
static const double NOISE2 = 5.0;

static std::vector<unsigned char> makeColorScene() {
    std::vector<unsigned char> img((size_t)W2 * H2 * 3, 150);   // 灰底
    std::mt19937 rng(23);
    std::normal_distribution<double> noise(0.0, NOISE2);
    for (int k = 0; k < 4; ++k)
        for (int y = 20; y < 100; ++y)
            for (int x = k * CELL2 + 20; x < k * CELL2 + 100; ++x)
                for (int c = 0; c < 3; ++c)
                    img[((size_t)y * W2 + x) * 3 + c] = clamp8(PATCH_BGR[k][c] + noise(rng));
    return img;
}

// BGR(0..255) -> HSV（SDK 8U 约定，实测：H = 角度*256/360 即 0..256，S/V 0..255）
static void bgr2hsv(double b, double g, double r, double hsv[3]) {
    double mx = std::fmax(r, std::fmax(g, b)), mn = std::fmin(r, std::fmin(g, b));
    double d = mx - mn, h = 0;
    if (d > 1e-9) {
        if (mx == r)      h = 60.0 * (g - b) / d;
        else if (mx == g) h = 120.0 + 60.0 * (b - r) / d;
        else              h = 240.0 + 60.0 * (r - g) / d;
        if (h < 0) h += 360.0;
    }
    hsv[0] = h * 256.0 / 360.0;
    hsv[1] = (mx > 1e-9) ? d / mx * 255.0 : 0.0;
    hsv[2] = mx;
}

// sRGB(0..255, D65) -> CIELAB，用于 ΔE76
static double srgbLin(double c) {
    c /= 255.0;
    return (c <= 0.04045) ? c / 12.92 : std::pow((c + 0.055) / 1.055, 2.4);
}
static double labF(double t) {
    return (t > 0.008856) ? std::cbrt(t) : 7.787 * t + 16.0 / 116.0;
}
static void bgr2lab(double b, double g, double r, double lab[3]) {
    double R = srgbLin(r), G = srgbLin(g), B = srgbLin(b);
    double X = (0.4124 * R + 0.3576 * G + 0.1805 * B) / 0.95047;
    double Y = 0.2126 * R + 0.7152 * G + 0.0722 * B;
    double Z = (0.0193 * R + 0.1192 * G + 0.9505 * B) / 1.08883;
    double fx = labF(X), fy = labF(Y), fz = labF(Z);
    lab[0] = 116.0 * fy - 16.0;
    lab[1] = 500.0 * (fx - fy);
    lab[2] = 200.0 * (fy - fz);
}

// ============================================================
// 第三部分：间隙/间距测量（SciSvPitchMeasurer）
// 场景：连接器 8 根竖直亮引脚，宽 14px，名义中心距 40px；第 5 号引脚右移 3px
// ============================================================
static const int W3 = 460, H3 = 240;
static const int NPIN = 8, PIN_W = 14;
static const double BG3 = 30, PIN_VAL = 200, NOISE3 = 4.0;
static const double NOM_PITCH = 40.0, PITCH_TOL = 1.5;
static double PIN_LEFT[NPIN];   // 左边缘 x（main 里初始化，#5 偏移 +3）
static double PIN_CTR[NPIN];    // 真值中心

static std::vector<unsigned char> makePitchScene() {
    std::vector<unsigned char> img((size_t)W3 * H3, (unsigned char)BG3);
    for (int k = 0; k < NPIN; ++k)
        for (int y = 40; y < 200; ++y)
            for (int x = (int)PIN_LEFT[k]; x < (int)PIN_LEFT[k] + PIN_W; ++x)
                img[(size_t)y * W3 + x] = clamp8(PIN_VAL);
    std::mt19937 rng(24);
    std::normal_distribution<double> noise(0.0, NOISE3);
    for (auto& p : img) p = clamp8(p + noise(rng));
    return img;
}

static void drawVLine(std::vector<unsigned char>& buf, int w, int h, double x, int y0, int y1,
                      unsigned char val) {
    int xi = (int)(x + 0.5);
    if (xi < 0 || xi >= w) return;
    for (int y = y0; y <= y1 && y < h; ++y)
        if (y >= 0) buf[(size_t)y * w + xi] = val;
}

static void drawRectOutline(std::vector<unsigned char>& buf, int w, int h,
                            int x0, int y0, int x1, int y1, unsigned char val) {
    for (int x = x0; x <= x1; ++x) {
        if (y0 >= 0 && y0 < h && x >= 0 && x < w) buf[(size_t)y0 * w + x] = val;
        if (y1 >= 0 && y1 < h && x >= 0 && x < w) buf[(size_t)y1 * w + x] = val;
    }
    for (int y = y0; y <= y1; ++y) {
        if (x0 >= 0 && x0 < w && y >= 0 && y < h) buf[(size_t)y * w + x0] = val;
        if (x1 >= 0 && x1 < w && y >= 0 && y < h) buf[(size_t)y * w + x1] = val;
    }
}

int main() {
    // ======================================================
    // 1. 亮度测量
    // ======================================================
    auto scene1 = makeIntensityScene();
    saveImg(scene1, W1, H1, 1, "intensity_scene");

    SCIMV::SciSvIntensityMeasurement im;
    SciImage img1(scene1.data(), W1, H1, W1, 1, SCI_IMAGE_8U);
    auto vis1 = scene1;
    double iMaxMeanErr = 0, iMaxStdErr = 0;
    int dimCount = 0, dimIdx = -1;
    std::printf("--- intensity measurement (circle ROI r=%.0f, thresholds 0..255) ---\n", ROI_R);
    std::printf("%-4s %8s %8s | %8s %8s %6s %6s %6s %8s | %s\n",
                "LED", "nominal", "GT mean", "meas avg", "meas std", "min", "max", "median", "pixels", "verdict");
    for (int k = 0; k < NLED; ++k) {
        SciROI roi;
        SciPoint ctr(LED_CX[k], LED_CY);
        roi.GenCircle(ctr, ROI_R);
        double avg = 0, sd = 0, mn = 0, mx = 0, med = 0, total = 0;
        long rc = im.MeasureIntensity(img1, roi, /*lower*/0, /*upper*/255,
                                      NULL, &avg, &sd, &mn, &mx, &med, NULL, &total, NULL, NULL);
        if (rc != 0) { std::printf("MeasureIntensity LED#%d rc=%ld\n", k, rc); return 1; }
        bool dim = (avg < LED_NOMINAL[k] - DIM_TOL);
        if (dim) { ++dimCount; dimIdx = k; }
        std::printf("#%-3d %8.0f %8.0f | %8.2f %8.2f %6.0f %6.0f %6.0f %8.0f | %s\n",
                    k, LED_NOMINAL[k], LED_ACTUAL[k], avg, sd, mn, mx, med, total,
                    dim ? "DIM DEFECT" : "OK");
        double em = std::fabs(avg - LED_ACTUAL[k]), es = std::fabs(sd - NOISE1);
        if (em > iMaxMeanErr) iMaxMeanErr = em;
        if (es > iMaxStdErr) iMaxStdErr = es;
        drawCircleOutline(vis1, W1, H1, LED_CX[k], LED_CY, ROI_R, 255);
        if (dim) drawDefectCross(vis1, W1, H1, LED_CX[k], LED_CY, LED_R + 6, 255);
    }
    std::printf("intensity: max |mean err|=%.2f, max |std err vs sigma=4|=%.2f, dim flagged=%d (LED#%d)\n",
                iMaxMeanErr, iMaxStdErr, dimCount, dimIdx);
    saveImg(vis1, W1, H1, 1, "intensity_result");

    // ======================================================
    // 2. 颜色测量
    // ======================================================
    auto scene2 = makeColorScene();
    saveImg(scene2, W2, H2, 3, "color_scene");

    SCIMV::SciSvColorMeasurement cmeas;
    SciImage img2(scene2.data(), W2 * 3, H2, W2, 3, SCI_IMAGE_8U);
    double measBGR[4][3];                        // SDK 实测 BGR 均值（ΔE 用）
    double cMaxMeanErr = 0, cMaxStdErr = 0;
    // SDK 实测约定：colorSpace=0 时 avg/std 按 R,G,B 顺序返回（与存储的 BGR 相反）；
    // colorSpace=2 时 H 为角度*256/360（0..256，红色在 0/256 处回绕），S/V 为 0..255
    std::printf("--- color measurement (rect ROI 64x64 inside each patch) ---\n");
    std::printf("%-11s | %18s | %24s | %20s | %20s\n",
                "patch", "GT BGR", "meas BGR (std)", "meas HSV (SDK)", "ref HSV (same conv)");
    for (int k = 0; k < 4; ++k) {
        SciROI roi;
        SciPoint tl(k * CELL2 + 28, 28), br(k * CELL2 + 92, 92);   // GenRect1 排他端点
        roi.GenRect1(tl, br);
        SciVarArray avgRGB, stdRGB;
        long rc = cmeas.MeasureColor(img2, roi, /*colorSpace RGB*/0,
                                     0, 255, 0, 255, 0, 255, /*model*/0,
                                     NULL, &avgRGB, &stdRGB, NULL, NULL);
        if (rc != 0 || avgRGB.Length() < 3) {
            std::printf("MeasureColor(RGB) patch#%d rc=%ld len=%d\n", k, rc, avgRGB.Length());
            return 1;
        }
        SciROI roiHSV;                            // ROI 为非 const 引用，每次调用用新变量
        roiHSV.GenRect1(tl, br);
        SciVarArray avgHSV, stdHSV;
        long rc2 = cmeas.MeasureColor(img2, roiHSV, /*colorSpace HSV*/2,
                                      0, 255, 0, 255, 0, 255, /*model*/0,
                                      NULL, &avgHSV, &stdHSV, NULL, NULL);
        if (rc2 != 0 || avgHSV.Length() < 3) {
            std::printf("MeasureColor(HSV) patch#%d rc=%ld len=%d\n", k, rc2, avgHSV.Length());
            return 1;
        }
        for (int c = 0; c < 3; ++c) {
            measBGR[k][c] = avgRGB[2 - c].D();                     // SDK 返回 R,G,B -> 转回 B,G,R
            double em = std::fabs(measBGR[k][c] - PATCH_BGR[k][c]);
            double es = std::fabs(stdRGB[c].D() - NOISE2);
            if (em > cMaxMeanErr) cMaxMeanErr = em;
            if (es > cMaxStdErr) cMaxStdErr = es;
        }
        double refHSV[3];
        bgr2hsv(PATCH_BGR[k][0], PATCH_BGR[k][1], PATCH_BGR[k][2], refHSV);
        std::printf("%-11s | (%3d,%3d,%3d)      | (%5.1f,%5.1f,%5.1f) (%.1f,%.1f,%.1f) | (%5.1f,%5.1f,%5.1f) | (%5.1f,%5.1f,%5.1f)\n",
                    PNAME[k], PATCH_BGR[k][0], PATCH_BGR[k][1], PATCH_BGR[k][2],
                    measBGR[k][0], measBGR[k][1], measBGR[k][2],
                    stdRGB[2].D(), stdRGB[1].D(), stdRGB[0].D(),
                    avgHSV[0].D(), avgHSV[1].D(), avgHSV[2].D(),
                    refHSV[0], refHSV[1], refHSV[2]);
    }
    // 目视接近的 P2（red）与 P3（red-orange）的量化区分
    double lab2[3], lab3[3];
    bgr2lab(measBGR[2][0], measBGR[2][1], measBGR[2][2], lab2);
    bgr2lab(measBGR[3][0], measBGR[3][1], measBGR[3][2], lab3);
    double dE76 = std::sqrt((lab2[0] - lab3[0]) * (lab2[0] - lab3[0]) +
                            (lab2[1] - lab3[1]) * (lab2[1] - lab3[1]) +
                            (lab2[2] - lab3[2]) * (lab2[2] - lab3[2]));
    double dBGR = std::sqrt((measBGR[2][0] - measBGR[3][0]) * (measBGR[2][0] - measBGR[3][0]) +
                            (measBGR[2][1] - measBGR[3][1]) * (measBGR[2][1] - measBGR[3][1]) +
                            (measBGR[2][2] - measBGR[3][2]) * (measBGR[2][2] - measBGR[3][2]));
    std::printf("color: max |mean err|=%.2f, max |std err vs sigma=5|=%.2f\n", cMaxMeanErr, cMaxStdErr);
    std::printf("red vs red-orange (measured means): Euclidean BGR dist=%.2f, CIE76 dE=%.2f (>2.3 JND -> distinguishable)\n",
                dBGR, dE76);

    // ======================================================
    // 3. 间隙/间距测量
    // ======================================================
    for (int k = 0; k < NPIN; ++k) {
        PIN_LEFT[k] = 80.0 + NOM_PITCH * k + (k == 5 ? 3.0 : 0.0);   // #5 右移 3px（缺陷）
        PIN_CTR[k] = PIN_LEFT[k] + PIN_W / 2.0;
    }
    auto scene3 = makePitchScene();
    saveImg(scene3, W3, H3, 1, "pitch_scene");

    SCIMV::SciSvPitchMeasurer pm;
    SciImage img3(scene3.data(), W3, H3, W3, 1, SCI_IMAGE_8U);
    SciROI band;
    SciPoint btl(50, 100), bbr(410, 140);
    band.GenRect1(btl, bbr);
    SciRegion emptyRegion;
    EdgeDirection dir;                 // 从左到右扫描；边1 黑->白（引脚左缘），边2 白->黑（右缘）
    dir.direction1 = 2; dir.direction2 = 2; dir.polarity1 = 0; dir.polarity2 = 1;
    EdgeFilter filter;
    filter.searchLineCount = 1; filter.edgeWidth = 2; filter.projectWidth = 2;
    filter.sensitivity = 30; filter.strengthThresh = 5; filter.strengthLimit = 255;

    std::vector<double> ctrs;          // 实测引脚中心
    bool sdkPitchOK = false;
    for (int pattern = 0; pattern < 2 && !sdkPitchOK; ++pattern) {   // 0=宽度模式，1=中心节距
        double avgWidth = 0, avgPitch = 0;
        SciVarArray widthArr, intervalArr, pitchArr, ang1, ang2;
        SciPointArray edge1, edge2;
        int maxW = 0, minW = 0, maxP = 0, minP = 0;
        long rc = pm.PitchMeasurer(img3, band, emptyRegion, dir, pattern, filter,
                                   /*intervalCount1*/0, /*intervalCount2*/0,
                                   /*widthThresh*/5.0, /*widthLimit*/30.0, /*pairsCount*/NPIN,
                                   &avgWidth, &avgPitch, &widthArr, &intervalArr, &pitchArr,
                                   &maxW, &minW, &maxP, &minP, &edge1, &ang1, &edge2, &ang2);
        std::printf("PitchMeasurer pattern=%d rc=%ld edge1 pts=%d pitches=%d\n",
                    pattern, rc, edge1.Length(), pitchArr.Length());
        // SDK 实测：每条边缘线以 2 个端点（扫描带上/下沿）的形式输出，8 根引脚 -> 16 点
        if (rc == 0 && pitchArr.Length() == NPIN - 1 &&
            (edge1.Length() == NPIN || edge1.Length() == 2 * NPIN) &&
            edge2.Length() == edge1.Length()) {
            int step = edge1.Length() / NPIN;
            ctrs.clear();
            for (int k = 0; k < NPIN; ++k) {
                double e1 = 0, e2 = 0;
                for (int j = 0; j < step; ++j) {
                    e1 += edge1[k * step + j].x;
                    e2 += edge2[k * step + j].x;
                }
                ctrs.push_back((e1 + e2) / (2.0 * step));         // 左右边缘中点 = 引脚中心
            }
            sdkPitchOK = true;
            std::printf("SDK widths:");
            for (int k = 0; k < widthArr.Length(); ++k) std::printf(" %.2f", widthArr[k].D());
            std::printf(" (avg %.2f, GT %d)\nSDK pitches:", avgWidth, PIN_W);
            for (int k = 0; k < pitchArr.Length(); ++k) std::printf(" %.2f", pitchArr[k].D());
            std::printf(" (avg %.2f)\nSDK maxPitchIdx=%d minPitchIdx=%d\n", avgPitch, maxP, minP);
        }
    }
    if (!sdkPitchOK) {
        // 退路：带内逐列投影 + 半高交叉亚像素定位（手写卡尺式多边缘扫描）
        std::printf("SDK PitchMeasurer unusable -> manual projection fallback\n");
        std::vector<double> prof(W3, 0.0);
        for (int x = 0; x < W3; ++x) {
            double s = 0;
            for (int y = 100; y < 140; ++y) s += scene3[(size_t)y * W3 + x];
            prof[x] = s / 40.0;
        }
        double thr = (BG3 + PIN_VAL) / 2.0;
        ctrs.clear();
        for (int x = 1; x < W3; ++x) {
            if (prof[x - 1] < thr && prof[x] >= thr) {               // 上升缘（亚像素插值）
                double rise = (x - 1) + (thr - prof[x - 1]) / (prof[x] - prof[x - 1]);
                for (int x2 = x; x2 < W3 - 1; ++x2)
                    if (prof[x2] >= thr && prof[x2 + 1] < thr) {     // 配对下降缘
                        double fall = x2 + (prof[x2] - thr) / (prof[x2] - prof[x2 + 1]);
                        ctrs.push_back((rise + fall) / 2.0);
                        x = x2 + 1;
                        break;
                    }
            }
        }
    }

    double pMaxCtrErr = 0, pMaxPitchErr = 0;
    int badPitch = -1;
    auto vis3 = scene3;
    drawRectOutline(vis3, W3, H3, 50, 100, 409, 139, 255);           // 扫描带
    if ((int)ctrs.size() == NPIN) {
        std::printf("--- pin centers (%s) ---\n", sdkPitchOK ? "SDK PitchMeasurer" : "fallback");
        for (int k = 0; k < NPIN; ++k) {
            double err = ctrs[k] - PIN_CTR[k];
            if (std::fabs(err) > pMaxCtrErr) pMaxCtrErr = std::fabs(err);
            std::printf("pin#%d: meas=%.2f GT=%.1f err=%+.2f\n", k, ctrs[k], PIN_CTR[k], err);
            drawVLine(vis3, W3, H3, ctrs[k], 16, 36, 255);
        }
        std::printf("--- pitches (nominal %.0f, tol +-%.1f) ---\n", NOM_PITCH, PITCH_TOL);
        for (int k = 0; k + 1 < NPIN; ++k) {
            double p = ctrs[k + 1] - ctrs[k];
            double gt = PIN_CTR[k + 1] - PIN_CTR[k];
            bool bad = std::fabs(p - NOM_PITCH) > PITCH_TOL;
            if (bad && badPitch < 0) badPitch = k;
            if (std::fabs(p - gt) > pMaxPitchErr) pMaxPitchErr = std::fabs(p - gt);
            std::printf("pitch %d-%d: meas=%.2f GT=%.1f err=%+.2f %s\n",
                        k, k + 1, p, gt, p - gt, bad ? "DEVIANT" : "OK");
            if (bad) {                                               // 缺陷节距：双竖线 + 底部横条标记
                double mid = (ctrs[k] + ctrs[k + 1]) / 2.0;
                drawVLine(vis3, W3, H3, mid - 2, 206, 230, 255);
                drawVLine(vis3, W3, H3, mid + 2, 206, 230, 255);
                for (int x = (int)ctrs[k]; x <= (int)ctrs[k + 1]; ++x)
                    if (x >= 0 && x < W3) vis3[(size_t)218 * W3 + x] = 255;
            }
        }
    } else {
        std::printf("pitch demo failed: found %d pins (expect %d)\n", (int)ctrs.size(), NPIN);
        return 1;
    }
    saveImg(vis3, W3, H3, 1, "pitch_result");

    std::printf("CH22 EXAMPLE OK (intensity: meanErr<=%.2f stdErr<=%.2f dim=LED#%d; "
                "color: meanErr<=%.2f dE(red,red-orange)=%.2f; "
                "pitch[%s]: ctrErr<=%.2f pitchErr<=%.2f deviant=%d-%d)\n",
                iMaxMeanErr, iMaxStdErr, dimIdx, cMaxMeanErr, dE76,
                sdkPitchOK ? "SDK" : "fallback", pMaxCtrErr, pMaxPitchErr, badPitch, badPitch + 1);
    return 0;
}
