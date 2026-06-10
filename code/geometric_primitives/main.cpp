#include "SciData.h"
#include "SciSvLineLocator.h"
#include "SciSvEllipseLocator.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>

static const int W = 640, H = 480;

// 暗矩形件（左边缘 x≈160，带微小起伏与一段毛刺）+ 暗背景上的通孔（圆心 (430,240) 半径 70 露出亮背景）
// 通孔右侧 ±20° 扇区半径凸出到 78（孔沿缺陷），用于演示圆拟合的异常点剔除
static std::vector<unsigned char> makeScene() {
    std::vector<unsigned char> img(W * H, 200);
    std::mt19937 rng(3);
    std::normal_distribution<double> burr(0.0, 1.2);
    for (int r = 60; r < 420; ++r) {
        int edge = 160 + (int)(burr(rng) + 0.5);      // 边缘微小起伏
        if (r > 180 && r < 200) edge += 12;            // 一段毛刺（异常点源）
        for (int c = edge; c < 620; ++c) img[r * W + c] = 70;
    }
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c) {
            double dx = c - 430.0, dy = r - 240.0;
            double ang = std::atan2(dy, dx) * 180.0 / 3.14159265358979;
            double rad = (ang > -20.0 && ang < 20.0) ? 78.0 : 70.0; // 右侧扇区孔沿缺陷
            if (dx * dx + dy * dy < rad * rad) img[r * W + c] = 200; // 孔露出背景亮度
        }
    std::normal_distribution<double> noise(0.0, 8.0);
    for (auto& p : img) {
        int v = (int)(p + noise(rng) + 0.5);
        p = (unsigned char)(v < 0 ? 0 : (v > 255 ? 255 : v));
    }
    return img;
}

static void drawCross(std::vector<unsigned char>& buf, double x, double y, unsigned char v) {
    int cx = (int)(x + 0.5), cy = (int)(y + 0.5);
    for (int d = -3; d <= 3; ++d) {
        if (cx + d >= 0 && cx + d < W && cy >= 0 && cy < H) buf[cy * W + cx + d] = v;
        if (cy + d >= 0 && cy + d < H && cx >= 0 && cx < W) buf[(cy + d) * W + cx] = v;
    }
}

static void saveImg(std::vector<unsigned char> base, const char* name) {
    SciImage img(base.data(), W, H, W, 1, SCI_IMAGE_8U);
    char path[512];
    // 假定从 code/<章名>/ 运行：向上两级到仓库根
    std::snprintf(path, sizeof(path), "..\\..\\figures\\geometric_primitives\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

static void saveWithPoints(std::vector<unsigned char> base, SciPointArray& pts,
                           unsigned char v, const char* name) {
    for (int i = 0; i < pts.Length(); ++i) drawCross(base, pts[i].x, pts[i].y, v);
    saveImg(base, name);
}

// 内点 RMSE：只统计到拟合直线距离不超过 thr 的点（统一规则，便于公平比较两种拟合）
static double inlierRMSE(const SciVarArray& dist, double thr) {
    double s = 0; int n = 0;
    for (int i = 0; i < dist.Length(); ++i) {
        double d = dist[i].D();
        if (std::fabs(d) <= thr) { s += d * d; ++n; }
    }
    return n > 0 ? std::sqrt(s / n) : -1.0;
}

int main() {
    auto buf = makeScene();
    saveImg(buf, "scene");

    SciImage src(buf.data(), W, H, W, 1, SCI_IMAGE_8U);
    SciRegion emptyRegion;

    // --- 找线：ROI 横跨左边缘，从左到右扫描 ---
    SciROI lineROI;
    SciPoint lineTL(100, 70), lineBR(240, 410);
    lineROI.GenRect1(lineTL, lineBR);
    SCIMV::SciSvLineLocator lineLoc;
    SciPointArray edgePts;
    long rc = lineLoc.LinePointsLocator(src, lineROI, emptyRegion,
        /*strengthThresh*/ 25, /*direction 左->右*/ 2, /*polarity 白->黑*/ 1,
        /*edgeWidth*/ 3, /*projectWidth*/ 5, /*edgeType 最佳*/ 2,
        /*searchLineCount*/ 60, /*findPointType 一阶导*/ 1, &edgePts);
    std::printf("LinePointsLocator rc=%ld pts=%d\n", rc, edgePts.Length());
    if (rc != 0 || edgePts.Length() < 10) return 1;
    saveWithPoints(buf, edgePts, 255, "line_edge_points");

    // 最小二乘：rejectRatio=1、rejectDist=20，让毛刺点留在拟合中，体现其对结果的拉偏
    SciOverlay lineLSQ, lineHuber;
    float rmseLSQ = 0, rmseHuber = 0;
    SciVarArray distLSQ, distHuber;
    rc = lineLoc.FitLine(edgePts, /*fitMethod LSQ*/ 0, 1, 20, 0, 0, &lineLSQ, &rmseLSQ, &distLSQ);
    std::printf("FitLine LSQ rc=%ld (SDK RMSE=%.3f)\n", rc, rmseLSQ); // SDK 值为全点 RMSE（含毛刺离群点），对比用下方内点 RMSE
    if (rc != 0) return 1;
    // Huber 加权：注意当前版本 SDK 在 fitMethod=1 时 dstRMSE 输出 NaN（SDK 缺陷），
    // 故两种拟合统一改用 dstPtPositionArr（各点到拟合线的距离）手工计算内点 RMSE
    rc = lineLoc.FitLine(edgePts, /*fitMethod Huber*/ 1, 10, 5, 0, 0, &lineHuber, &rmseHuber, &distHuber);
    std::printf("FitLine Huber rc=%ld\n", rc);
    if (rc != 0) return 1;
    double rmseInLSQ = inlierRMSE(distLSQ, 5.0);
    double rmseInHuber = inlierRMSE(distHuber, 5.0);
    std::printf("InlierRMSE(|d|<=5px): LSQ=%.3f Huber=%.3f\n", rmseInLSQ, rmseInHuber);

    // --- 找圆：圆形 ROI 罩住孔 ---
    SciROI circleROI;
    SciPoint center(430, 240);
    // ROI 半径 = expectRadius + radiusRange = 70 + 25
    circleROI.GenCircle(center, 95);
    SCIMV::SciSvEllipseLocator circleLoc;
    SciOverlay circleShape;
    SciPointArray circlePts, circleEffect, circleReject;
    rc = circleLoc.EllipseLocator(src, circleROI, emptyRegion, /*isEllipse*/ false,
        /*strengthThresh*/ 25, /*direction 顺时针*/ 0, /*polarity*/ 2,
        /*edgeWidth*/ 3, /*projectWidth*/ 5, /*edgeType*/ 2, /*fitMethod Huber*/ 1,
        /*searchLineCount*/ 48, /*rejectRatio*/ 10, /*rejectDist*/ 5,
        /*expectRadius*/ 70, /*radiusRange*/ 25,
        &circleShape, &circlePts, &circleEffect, &circleReject);
    std::printf("EllipseLocator rc=%ld pts=%d effect=%d reject=%d\n",
                rc, circlePts.Length(), circleEffect.Length(), circleReject.Length());
    if (rc != 0) return 1;
    saveWithPoints(buf, circlePts, 255, "circle_edge_points");
    saveWithPoints(buf, circleReject, 0, "circle_reject_points");

    std::printf("CH14 EXAMPLE OK (LSQ RMSE=%.3f vs Huber RMSE=%.3f)\n", rmseInLSQ, rmseInHuber);
    return 0;
}
