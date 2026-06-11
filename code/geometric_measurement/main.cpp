// 第 21 章 几何测量：点线距离 / 线线夹角 / 平行度 / 圆度 / 直线度
// 场景为解析亚像素渲染的"机加工件"：两条名义平行边（夹角真值 0.8°）、
// 一个圆孔（r=45 圆心已知）、一个角点（左边缘与上边缘交点）。
// 测量全部通过 SciSvGeometryMeasure 的 SDK 接口完成；
// 圆度/直线度按 GD&T 定义（径向/法向偏差 max-min）由 FitLine/拟合圆的偏差数组计算，
// 并与 SciSvGDTTools 的归一化指标（[0,1]）对照。
#pragma warning(disable:4828) // SDK 头文件为 GBK 编码
#include "SciData.h"
#include "SciSvLineLocator.h"
#include "SciSvEllipseLocator.h"
#include "SciSvGeometryMeasure.h"
#include "SciSvGDTTools.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include <vector>

static const int W = 480, H = 360;
static const double PI = 3.14159265358979323846;
// 真值几何：上边缘倾角 1.5°，下边缘倾角 2.3°（夹角差 0.8°），左边缘竖直 x=50
static const double TH1 = 1.5 * PI / 180.0, TH2 = 2.3 * PI / 180.0;
static const double TOP_Y0 = 80.0, BOT_Y0 = 290.0, LEFT_X = 50.0;
static const double HX = 240.0, HY = 185.0, HR = 45.0;   // 圆孔真值

static double yTop(double x) { return TOP_Y0 + std::tan(TH1) * x; }
static double yBot(double x) { return BOT_Y0 + std::tan(TH2) * x; }

// 解析亚像素渲染：有符号距离 d -> 覆盖率 clamp(d+0.5, 0, 1)（1px 反走样）
static double cov(double d) { return d < -0.5 ? 0.0 : (d > 0.5 ? 1.0 : d + 0.5); }

static std::vector<unsigned char> makeScene() {
    std::vector<unsigned char> img(W * H);
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c) {
            double x = (double)c, y = (double)r;
            double plate = cov(y - yTop(x)) * cov(yBot(x) - y) * cov(x - LEFT_X);
            double hole = cov(HR - std::hypot(x - HX, y - HY)); // 孔内露出亮背景
            double v = 200.0 + (70.0 - 200.0) * plate * (1.0 - hole);
            img[r * W + c] = (unsigned char)(v + 0.5);
        }
    std::mt19937 rng(21);                       // 固定种子保证可复现
    std::normal_distribution<double> noise(0.0, 4.0);
    for (auto& p : img) {
        int v = (int)(p + noise(rng) + 0.5);
        p = (unsigned char)(v < 0 ? 0 : (v > 255 ? 255 : v));
    }
    return img;
}

// ---- 画图辅助（在 8U 灰度缓冲上） ----
static void drawSeg(std::vector<unsigned char>& buf, int w, int h,
                    double x0, double y0, double x1, double y1, unsigned char v) {
    double dx = x1 - x0, dy = y1 - y0;
    int n = (int)std::ceil(std::max(std::fabs(dx), std::fabs(dy))) + 1;
    for (int i = 0; i <= n; ++i) {
        double t = (double)i / n;
        int x = (int)(x0 + t * dx + 0.5), y = (int)(y0 + t * dy + 0.5);
        if (x >= 0 && x < w && y >= 0 && y < h) buf[y * w + x] = v;
    }
}
static void drawCross(std::vector<unsigned char>& buf, int w, int h,
                      double cx, double cy, int half, unsigned char v) {
    drawSeg(buf, w, h, cx - half, cy, cx + half, cy, v);
    drawSeg(buf, w, h, cx, cy - half, cx, cy + half, v);
}
static void drawCircleOutline(std::vector<unsigned char>& buf, int w, int h,
                              double cx, double cy, double r, unsigned char v) {
    for (int i = 0; i < 1440; ++i) {
        double a = i * PI / 720.0;
        int x = (int)(cx + r * std::cos(a) + 0.5), y = (int)(cy + r * std::sin(a) + 0.5);
        if (x >= 0 && x < w && y >= 0 && y < h) buf[y * w + x] = v;
    }
}
// 沿拟合直线（两端点定义）按 x 范围画截线
static void drawLineByX(std::vector<unsigned char>& buf, int w, int h,
                        SciPoint& p1, SciPoint& p2, double xa, double xb, unsigned char v) {
    double k = (p2.y - p1.y) / (p2.x - p1.x);
    drawSeg(buf, w, h, xa, p1.y + k * (xa - p1.x), xb, p1.y + k * (xb - p1.x), v);
}

static bool saveImg(const std::vector<unsigned char>& base, int w, int h, const char* name) {
    std::vector<unsigned char> copy(base);
    SciImage img(copy.data(), w, h, w, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\geometric_measurement\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); return false; }
    return true;
}

// 边缘点提取 + LSQ 拟合（rejectRatio=1/rejectDist=20 保留全部点，距离数组用于直线度）
static bool locateAndFitLine(SciImage& src, SciROI& roi, int direction, int polarity,
                             int searchLineCount, bool vertical, const char* tag,
                             SciPointArray* pts, SciOverlay* line, SciVarArray* dist) {
    SciRegion emptyRegion;
    SCIMV::SciSvLineLocator loc;
    long rc = loc.LinePointsLocator(src, roi, emptyRegion, /*strengthThresh*/25, direction,
        polarity, /*edgeWidth*/3, /*projectWidth*/5, /*edgeType 最佳*/2,
        searchLineCount, /*findPointType 一阶导*/1, pts);
    std::printf("[%s] LinePointsLocator rc=%ld pts=%d\n", tag, rc, pts->Length());
    if (rc != 0 || pts->Length() < 10) return false;
    float rmse = 0;
    if (!vertical) {
        rc = loc.FitLine(*pts, /*LSQ*/0, 1, 20, 0, 0, line, &rmse, dist);
    } else {
        // FitLine 对严格竖直点集返回垃圾线（见 CONVENTIONS）：交换 x/y 拟合后再换回端点
        SciPointArray swapped;
        for (int i = 0; i < pts->Length(); ++i) {
            SciPoint p((*pts)[i].y, (*pts)[i].x);
            swapped.Append(p);
        }
        SciOverlay lineSwapped;
        rc = loc.FitLine(swapped, 0, 1, 20, 0, 0, &lineSwapped, &rmse, dist);
        if (rc == 0) {
            SciPoint a, b;
            if (!lineSwapped.GetLine(&a, &b)) { std::printf("[%s] GetLine failed\n", tag); return false; }
            SciPoint a2(a.y, a.x), b2(b.y, b.x);
            line->GenLine(a2, b2);
        }
    }
    std::printf("[%s] FitLine LSQ rc=%ld RMSE=%.4f\n", tag, rc, rmse);
    return rc == 0;
}

// 圆度（GD&T）：边缘点到拟合圆心的径向偏差 max-min；同时输出各点 (角度, 偏差) 供极坐标图
static double roundnessMaxMin(SciPointArray& pts, double cx, double cy, double r,
                              std::vector<double>* phi, std::vector<double>* dev) {
    double mn = 1e18, mx = -1e18;
    for (int i = 0; i < pts.Length(); ++i) {
        double dx = pts[i].x - cx, dy = pts[i].y - cy;
        double d = std::hypot(dx, dy) - r;
        mn = std::min(mn, d); mx = std::max(mx, d);
        if (phi) phi->push_back(std::atan2(dy, dx));
        if (dev) dev->push_back(d);
    }
    return mx - mn;
}

// 在极坐标图上画一圈偏差轮廓（偏差放大 MAG 倍叠加到名义半径 R0 上，闭合折线）
static void drawPolarProfile(std::vector<unsigned char>& buf, int w, int h,
                             const std::vector<double>& phi, const std::vector<double>& dev,
                             double cx, double cy, double R0, double MAG, unsigned char v) {
    std::vector<int> idx(phi.size());
    for (size_t i = 0; i < idx.size(); ++i) idx[i] = (int)i;
    std::sort(idx.begin(), idx.end(), [&](int a, int b) { return phi[a] < phi[b]; });
    for (size_t i = 0; i < idx.size(); ++i) {
        int a = idx[i], b = idx[(i + 1) % idx.size()];
        double ra = R0 + MAG * dev[a], rb = R0 + MAG * dev[b];
        drawSeg(buf, w, h, cx + ra * std::cos(phi[a]), cy + ra * std::sin(phi[a]),
                cx + rb * std::cos(phi[b]), cy + rb * std::sin(phi[b]), v);
    }
}

// 各点到直线（两端点定义）的有符号法向偏差——直线度的"数学本体"
static std::vector<double> devToLine(SciPointArray& pts, SciPoint& a, SciPoint& b) {
    double dx = b.x - a.x, dy = b.y - a.y, n = std::hypot(dx, dy);
    std::vector<double> dev(pts.Length());
    for (int i = 0; i < pts.Length(); ++i)
        dev[i] = ((pts[i].x - a.x) * dy - (pts[i].y - a.y) * dx) / n;
    return dev;
}

// 直线度（GD&T）：法向偏差的 max-min
static double straightnessMaxMin(const std::vector<double>& dev) {
    double mn = 1e18, mx = -1e18;
    for (double d : dev) { mn = std::min(mn, d); mx = std::max(mx, d); }
    return mx - mn;
}

int main() {
    auto buf = makeScene();
    if (!saveImg(buf, W, H, "scene")) return 2;

    SciImage src(buf.data(), W, H, W, 1, SCI_IMAGE_8U);
    SCIMV::SciSvGeometryMeasure gm;
    SCIMV::SciSvGDTTools gdt;

    // --- 1. 提取三条边 + 圆孔 ---
    SciROI topROI, botROI, leftROI;
    SciPoint topTL(60, 40), topBR(460, 130);   // 上边缘：从上向下扫，白->黑
    SciPoint botTL(60, 250), botBR(460, 340);  // 下边缘：从上向下扫，黑->白
    SciPoint leftTL(20, 110), leftBR(90, 260); // 左边缘（竖直）：从左向右扫，白->黑
    topROI.GenRect1(topTL, topBR);
    botROI.GenRect1(botTL, botBR);
    leftROI.GenRect1(leftTL, leftBR);

    SciPointArray topPts, botPts, leftPts;
    SciOverlay topLine, botLine, leftLine;
    SciVarArray topDist, botDist, leftDist;
    if (!locateAndFitLine(src, topROI, 0, 1, 60, false, "top", &topPts, &topLine, &topDist)) return 1;
    if (!locateAndFitLine(src, botROI, 0, 0, 60, false, "bottom", &botPts, &botLine, &botDist)) return 1;
    if (!locateAndFitLine(src, leftROI, 2, 1, 40, true, "left", &leftPts, &leftLine, &leftDist)) return 1;

    SciROI circleROI;
    SciPoint holeC(HX, HY);
    circleROI.GenCircle(holeC, 65);            // expectRadius + radiusRange = 45 + 20
    SCIMV::SciSvEllipseLocator circleLoc;
    SciOverlay circleShape;
    SciPointArray circlePts, circleEffect, circleReject; // 四个输出都必须传实体（SDK 缺陷）
    SciRegion emptyRegion;
    long rc = circleLoc.EllipseLocator(src, circleROI, emptyRegion, /*isEllipse*/false,
        /*strengthThresh*/25, /*direction*/0, /*polarity*/2,
        /*edgeWidth*/3, /*projectWidth*/5, /*edgeType*/2, /*fitMethod LSQ*/0,
        /*searchLineCount*/48, /*rejectRatio*/1, /*rejectDist*/20,
        /*expectRadius*/(float)HR, /*radiusRange*/20.0f,
        &circleShape, &circlePts, &circleEffect, &circleReject);
    std::printf("[hole] EllipseLocator rc=%ld pts=%d effect=%d reject=%d\n",
                rc, circlePts.Length(), circleEffect.Length(), circleReject.Length());
    if (rc != 0 || circlePts.Length() < 10) return 1;
    SciPoint cFit; double rFit = 0;
    if (!circleShape.GetCircle(&cFit, &rFit)) { std::printf("GetCircle failed\n"); return 1; }
    std::printf("[hole] fitted center=(%.3f, %.3f) r=%.3f\n", cFit.x, cFit.y, rFit);

    SciPoint t1, t2, b1, b2, l1, l2;
    if (!topLine.GetLine(&t1, &t2) || !botLine.GetLine(&b1, &b2) || !leftLine.GetLine(&l1, &l2)) {
        std::printf("GetLine failed\n"); return 1;
    }

    // --- 2. SDK 几何测量 ---
    // 2a. 线线夹角（mode=1：直线间夹角 [0,90]），真值 0.8°
    double angleMeas = 0;
    rc = gm.IncludedAngle(t1, t2, b1, b2, /*mode 直线夹角*/1, &angleMeas);
    std::printf("IncludedAngle rc=%ld angle=%.4f deg\n", rc, angleMeas);
    if (rc != 0) return 1;
    const double angleGT = 2.3 - 1.5;

    // 2b. 孔心到上边缘的点线距离
    double holeDistMeas = 0;
    rc = gm.PointToLineDistance(cFit, t1, t2, &holeDistMeas);
    std::printf("PointToLineDistance(hole->top) rc=%ld d=%.4f\n", rc, holeDistMeas);
    if (rc != 0) return 1;
    const double holeDistGT = (HY - yTop(HX)) * std::cos(TH1); // 垂直距离 = y 向差 × cosθ

    // 2c. 角点 = 上边缘与左边缘的交点（SDK LinesIntersection），真值 (50, yTop(50))
    SciPoint cornerMeas;
    rc = gm.LinesIntersection(t1, t2, /*lineType 直线*/0, l1, l2, 0, /*parallelThresh*/7, &cornerMeas);
    std::printf("LinesIntersection rc=%ld corner=(%.3f, %.3f)\n", rc, cornerMeas.x, cornerMeas.y);
    if (rc != 0) return 1;
    const double cornerGTx = LEFT_X, cornerGTy = yTop(LEFT_X);

    // 2d. 角点到下边缘的点线距离
    double cornerDistMeas = 0;
    rc = gm.PointToLineDistance(cornerMeas, b1, b2, &cornerDistMeas);
    std::printf("PointToLineDistance(corner->bottom) rc=%ld d=%.4f\n", rc, cornerDistMeas);
    if (rc != 0) return 1;
    const double cornerDistGT = (yBot(cornerGTx) - cornerGTy) * std::cos(TH2);

    // 2e. 角点到孔心的点点距离
    double cornerHoleMeas = 0;
    rc = gm.PointToPointDistance(cornerMeas, cFit, &cornerHoleMeas);
    std::printf("PointToPointDistance(corner->hole) rc=%ld d=%.4f\n", rc, cornerHoleMeas);
    if (rc != 0) return 1;
    const double cornerHoleGT = std::hypot(HX - cornerGTx, HY - cornerGTy);

    // 2f. 平行度：以上边缘为基准，下边缘各点到基准线距离的 max-min（GD&T 平行度公差带宽）
    double parMin = 0, parMax = 0;
    SciPoint parNear, parFar;
    rc = gm.PointsToLineDistance(botPts, t1, t2, &parMin, &parMax, &parNear, &parFar);
    std::printf("PointsToLineDistance(bottom->top) rc=%ld min=%.4f max=%.4f\n", rc, parMin, parMax);
    if (rc != 0) return 1;
    const double parMeas = parMax - parMin;
    double bxMin = 1e18, bxMax = -1e18; // 真值随被测点 x 跨度而定，用实测跨度计算
    for (int i = 0; i < botPts.Length(); ++i) {
        bxMin = std::min(bxMin, botPts[i].x); bxMax = std::max(bxMax, botPts[i].x);
    }
    const double parGT = (std::tan(TH2) - std::tan(TH1)) * (bxMax - bxMin) * std::cos(TH1);

    // --- 3. 圆度：径向偏差 max-min；再加人工平面缺陷（10% 弧段内推 3px）重测 ---
    std::vector<double> phiClean, devClean;
    const double roundClean = roundnessMaxMin(circlePts, cFit.x, cFit.y, rFit, &phiClean, &devClean);

    const int nFlat = (circlePts.Length() + 5) / 10; // 10% 的边缘点
    SciPointArray defectPts;
    for (int i = 0; i < circlePts.Length(); ++i) {
        SciPoint p(circlePts[i].x, circlePts[i].y);
        if (i < nFlat) { // 连续弧段沿径向内推 3px（模拟孔沿压伤/平面缺陷）
            double dx = p.x - cFit.x, dy = p.y - cFit.y, d = std::hypot(dx, dy);
            p.x -= 3.0 * dx / d; p.y -= 3.0 * dy / d;
        }
        defectPts.Append(p);
    }
    SciOverlay defectCircle;
    double defectRMS = 0;
    rc = gm.LeastSquareCircleFit(defectPts, /*iterations*/1, /*resLimit*/1000.0, &defectCircle, &defectRMS);
    std::printf("LeastSquareCircleFit(defect) rc=%ld rms=%.4f\n", rc, defectRMS);
    if (rc != 0) return 1;
    SciPoint cDef; double rDef = 0;
    if (!defectCircle.GetCircle(&cDef, &rDef)) { std::printf("GetCircle(defect) failed\n"); return 1; }
    std::vector<double> phiDef, devDef;
    const double roundDefect = roundnessMaxMin(defectPts, cDef.x, cDef.y, rDef, &phiDef, &devDef);

    // SciSvGDTTools 的归一化圆度（[0,1]，越接近 1 越圆）作对照
    double gdtRoundClean = 0, gdtRoundDefect = 0;
    rc = gdt.Roundness(circlePts, SCI_ROUNDNESS_FITTING_CIRCLE_ERROR, &gdtRoundClean);
    std::printf("GDT Roundness(clean) rc=%ld v=%.4f\n", rc, gdtRoundClean);
    if (rc != 0) return 1;
    rc = gdt.Roundness(defectPts, SCI_ROUNDNESS_FITTING_CIRCLE_ERROR, &gdtRoundDefect);
    std::printf("GDT Roundness(defect) rc=%ld v=%.4f\n", rc, gdtRoundDefect);
    if (rc != 0) return 1;

    // --- 4. 直线度：上边缘干净 vs 加 2px 凸起 ---
    // FitLine 的 dstPtPositionArr 与按端点重算的法向偏差不完全一致（语义不透明），
    // 直线度统一用拟合线端点手工重算（devToLine），dstPtPositionArr 仅作参考打印
    const std::vector<double> devClean2 = devToLine(topPts, t1, t2);
    const double straightClean = straightnessMaxMin(devClean2);
    SciPointArray bumpPts;
    int nBump = 0;
    for (int i = 0; i < topPts.Length(); ++i) {
        SciPoint p(topPts[i].x, topPts[i].y);
        if (p.x >= 220 && p.x <= 280) { p.y += 2.0; ++nBump; } // 法向≈y 向的 2px 凸起
        bumpPts.Append(p);
    }
    std::printf("bump points: %d of %d\n", nBump, topPts.Length());
    SCIMV::SciSvLineLocator refit;
    SciOverlay bumpLine;
    float bumpRMSE = 0;
    SciVarArray bumpDist;
    rc = refit.FitLine(bumpPts, 0, 1, 20, 0, 0, &bumpLine, &bumpRMSE, &bumpDist);
    std::printf("FitLine(bump) rc=%ld\n", rc);
    if (rc != 0) return 1;
    SciPoint bp1, bp2;
    if (!bumpLine.GetLine(&bp1, &bp2)) { std::printf("GetLine(bump) failed\n"); return 1; }
    const std::vector<double> devBump2 = devToLine(bumpPts, bp1, bp2);
    const double straightBump = straightnessMaxMin(devBump2);
    {   // 参考：dstPtPositionArr 给出的 max-min（与手工重算可能有差异）
        double mn = 1e18, mx = -1e18;
        for (int i = 0; i < bumpDist.Length(); ++i) {
            mn = std::min(mn, bumpDist[i].D()); mx = std::max(mx, bumpDist[i].D());
        }
        std::printf("bump straightness: manual=%.4f dstPtPositionArr=%.4f\n", straightBump, mx - mn);
    }

    double gdtStraightClean = 0, gdtStraightBump = 0;
    rc = gdt.Straightness(topPts, /*最小二乘*/0, &gdtStraightClean);
    std::printf("GDT Straightness(clean) rc=%ld v=%.4f\n", rc, gdtStraightClean);
    if (rc != 0) return 1;
    rc = gdt.Straightness(bumpPts, 0, &gdtStraightBump);
    std::printf("GDT Straightness(bump) rc=%ld v=%.4f\n", rc, gdtStraightBump);
    if (rc != 0) return 1;

    // --- 5. 图：测量叠加图 ---
    {
        std::vector<unsigned char> ov(buf);
        drawLineByX(ov, W, H, t1, t2, 30, 470, 255);
        drawLineByX(ov, W, H, b1, b2, 30, 470, 255);
        {   // 左边缘拟合线：从角点沿拟合方向向下画
            double dx = l2.x - l1.x, dy = l2.y - l1.y, n = std::hypot(dx, dy);
            double sgn = dy >= 0 ? 1.0 : -1.0; // 统一向 y 增方向延伸
            drawSeg(ov, W, H, cornerMeas.x, cornerMeas.y,
                    cornerMeas.x + sgn * dx / n * 215.0, cornerMeas.y + sgn * dy / n * 215.0, 255);
        }
        drawCircleOutline(ov, W, H, cFit.x, cFit.y, rFit, 255);
        drawCross(ov, W, H, cFit.x, cFit.y, 5, 255);
        drawCross(ov, W, H, cornerMeas.x, cornerMeas.y, 5, 0);
        SciPoint foot;
        rc = gm.PerpendicularProjection(cFit, t1, t2, &foot);        // 孔心->上边缘垂足
        if (rc != 0) { std::printf("PerpendicularProjection rc=%ld\n", rc); return 1; }
        drawSeg(ov, W, H, cFit.x, cFit.y, foot.x, foot.y, 0);
        SciPoint foot2;
        rc = gm.PerpendicularProjection(cornerMeas, b1, b2, &foot2); // 角点->下边缘垂足
        if (rc != 0) { std::printf("PerpendicularProjection2 rc=%ld\n", rc); return 1; }
        drawSeg(ov, W, H, cornerMeas.x, cornerMeas.y, foot2.x, foot2.y, 0);
        if (!saveImg(ov, W, H, "measure_overlay")) return 2;
    }

    // --- 6. 图：圆度极坐标偏差图（偏差放大 ×20 叠加在名义圆上） ---
    {
        const int PW = 360, PH = 360;
        std::vector<unsigned char> plot(PW * PH, 255);
        const double pcx = 180, pcy = 180, R0 = 120, MAG = 20;
        drawCircleOutline(plot, PW, PH, pcx, pcy, R0, 200);          // 名义圆（参考）
        drawCross(plot, PW, PH, pcx, pcy, 4, 200);
        drawPolarProfile(plot, PW, PH, phiClean, devClean, pcx, pcy, R0, MAG, 150); // 干净孔
        drawPolarProfile(plot, PW, PH, phiDef, devDef, pcx, pcy, R0, MAG, 0);       // 平面缺陷
        if (!saveImg(plot, PW, PH, "roundness_plot")) return 2;
    }

    // --- 7. 图：直线度偏差剖面（×20 放大，上=干净边，下=2px 凸起边） ---
    {
        const int PW = 480, PH = 220;
        std::vector<unsigned char> plot(PW * PH, 255);
        const double ax1 = 60, ax2 = 160, MAG = 20;
        drawSeg(plot, PW, PH, 10, ax1, PW - 10, ax1, 200);
        drawSeg(plot, PW, PH, 10, ax2, PW - 10, ax2, 200);
        auto plotProfile = [&](SciPointArray& pts, const std::vector<double>& dev, double axis, unsigned char v) {
            std::vector<int> idx(pts.Length());
            for (int i = 0; i < (int)idx.size(); ++i) idx[i] = i;
            std::sort(idx.begin(), idx.end(), [&](int a, int b) { return pts[a].x < pts[b].x; });
            double px = -1, py = -1;
            for (int k = 0; k < (int)idx.size(); ++k) {
                int i = idx[k];
                double x = 10 + (pts[i].x - 60.0) / 400.0 * (PW - 20);
                double y = axis - dev[i] * MAG;
                if (k > 0) drawSeg(plot, PW, PH, px, py, x, y, v);
                px = x; py = y;
            }
        };
        plotProfile(topPts, devClean2, ax1, 120);
        plotProfile(bumpPts, devBump2, ax2, 0);
        if (!saveImg(plot, PW, PH, "straightness_profile")) return 2;
    }

    // --- 8. 汇总表：实测 vs 真值 ---
    // SDK 定位器的坐标约定为像素中心 (0.5, 0.5)，绝对坐标真值需 +0.5；距离/角度真值不受影响
    const double PXC = 0.5;
    std::printf("\n==== CH21 measured vs ground truth ====\n");
    std::printf("%-38s meas=%9.4f  GT=%9.4f\n", "line-line angle (deg)", angleMeas, angleGT);
    std::printf("%-38s meas=%9.4f  GT=%9.4f\n", "hole center -> top edge dist (px)", holeDistMeas, holeDistGT);
    std::printf("%-38s meas=(%.3f, %.3f)  GT=(%.3f, %.3f)\n", "corner point (px)",
                cornerMeas.x, cornerMeas.y, cornerGTx + PXC, cornerGTy + PXC);
    std::printf("%-38s meas=%9.4f  GT=%9.4f\n", "corner -> bottom edge dist (px)", cornerDistMeas, cornerDistGT);
    std::printf("%-38s meas=%9.4f  GT=%9.4f\n", "corner -> hole center dist (px)", cornerHoleMeas, cornerHoleGT);
    std::printf("%-38s meas=%9.4f  GT=%9.4f (span %.1f px)\n", "parallelism bottom|top (px)", parMeas, parGT, bxMax - bxMin);
    std::printf("%-38s meas=(%.3f, %.3f)  GT=(%.3f, %.3f)\n", "hole center (px)", cFit.x, cFit.y, HX + PXC, HY + PXC);
    std::printf("%-38s meas=%9.4f  GT=%9.4f\n", "hole radius (px)", rFit, HR);
    std::printf("%-38s clean=%8.4f  defect=%8.4f (defect expected ~3.0)\n", "roundness max-min (px)", roundClean, roundDefect);
    std::printf("%-38s clean=%8.4f  defect=%8.4f\n", "GDT Roundness [0,1]", gdtRoundClean, gdtRoundDefect);
    std::printf("%-38s clean=%8.4f  bump  =%8.4f (bump expected ~2.0)\n", "straightness max-min (px)", straightClean, straightBump);
    std::printf("%-38s clean=%8.6f  bump  =%8.6f\n", "GDT Straightness [0,1]", gdtStraightClean, gdtStraightBump);
    std::printf("CH21 EXAMPLE OK\n");
    return 0;
}
