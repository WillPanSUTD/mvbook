// 第 21 章 几何测量：点线距离 / 线线夹角 / 平行度 / 圆度 / 直线度
// 真实样图：Smart3 1.9.2.2「几何关系示例方案」手机盖板玻璃（2592×1944 单通道灰度）。
// 白色背景上一块竖置矩形盖板：外轮廓为暗色边框（bezel），四条直边 + 四个圆角；
// 顶部边框内有一个圆形摄像头孔与一条听筒条形孔。盖板四角为真实倒圆角——
// 角点只能作为两条拟合直边的"虚拟交点"求出，正是工业测量定义角点的标准做法。
// 全部几何量通过 SciSvGeometryMeasure 测得；圆度/直线度/平行度按 GD&T 定义由
// 拟合残差自算 max-min 公差带宽（px），并与 SciSvGDTTools 的归一化指标 [0,1] 对照。
// 真实零件无解析真值：报告为实测值，不编造真值对比。
#pragma warning(disable:4828) // SDK 头文件为 GBK 编码
#include "SciData.h"
#include "SciSvLineLocator.h"
#include "SciSvEllipseLocator.h"
#include "SciSvGeometryMeasure.h"
#include "SciSvGDTTools.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

static int W = 0, H = 0;            // 运行时由样图尺寸确定
static const double PI = 3.14159265358979323846;

// ---- 画图辅助：对比描绘（亮处画黑、暗处画白，保证在亮背景/暗边框上都可见） ----
static inline void stamp(std::vector<unsigned char>& b, int x, int y, int hw) {
    for (int dy = -hw; dy <= hw; ++dy)
        for (int dx = -hw; dx <= hw; ++dx) {
            int xx = x + dx, yy = y + dy;
            if (xx >= 0 && xx < W && yy >= 0 && yy < H)
                b[yy * W + xx] = (b[yy * W + xx] > 128) ? 0 : 255;
        }
}
static void drawSeg(std::vector<unsigned char>& b, double x0, double y0,
                    double x1, double y1, int hw) {
    double dx = x1 - x0, dy = y1 - y0;
    int n = (int)std::ceil(std::max(std::fabs(dx), std::fabs(dy))) + 1;
    for (int i = 0; i <= n; ++i) {
        double t = (double)i / n;
        stamp(b, (int)(x0 + t * dx + 0.5), (int)(y0 + t * dy + 0.5), hw);
    }
}
static void drawCross(std::vector<unsigned char>& b, double cx, double cy, int half, int hw) {
    drawSeg(b, cx - half, cy, cx + half, cy, hw);
    drawSeg(b, cx, cy - half, cx, cy + half, hw);
}
static void drawCircleOutline(std::vector<unsigned char>& b, double cx, double cy,
                              double r, int hw) {
    int steps = (int)(2 * PI * r) + 16;
    for (int i = 0; i < steps; ++i) {
        double a = i * 2 * PI / steps;
        stamp(b, (int)(cx + r * std::cos(a) + 0.5), (int)(cy + r * std::sin(a) + 0.5), hw);
    }
}
// 沿拟合直线（两端点定义）按参数 x 范围画一段
static void drawLineByX(std::vector<unsigned char>& b, SciPoint& p1, SciPoint& p2,
                        double xa, double xb, int hw) {
    double k = (p2.y - p1.y) / (p2.x - p1.x);
    drawSeg(b, xa, p1.y + k * (xa - p1.x), xb, p1.y + k * (xb - p1.x), hw);
}
static void drawLineByY(std::vector<unsigned char>& b, SciPoint& p1, SciPoint& p2,
                        double ya, double yb, int hw) {
    double k = (p2.x - p1.x) / (p2.y - p1.y);
    drawSeg(b, p1.x + k * (ya - p1.y), ya, p1.x + k * (yb - p1.y), yb, hw);
}

static bool saveImg(const std::vector<unsigned char>& base, int w, int h, const char* name) {
    std::vector<unsigned char> copy(base);
    SciImage img(copy.data(), w, h, w, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\geometric_measurement\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); return false; }
    return true;
}

// 边缘点提取 + LSQ 拟合（rejectRatio=1/rejectDist=20 保留全部点，距离数组留作参考）
static bool locateAndFitLine(SciImage& src, SciROI& roi, int direction, int polarity,
                             int searchLineCount, bool vertical, const char* tag,
                             SciPointArray* pts, SciOverlay* line, float* rmse) {
    SciRegion emptyRegion;
    SCIMV::SciSvLineLocator loc;
    SciVarArray dist;
    long rc = loc.LinePointsLocator(src, roi, emptyRegion, /*strengthThresh*/25, direction,
        polarity, /*edgeWidth*/3, /*projectWidth*/5, /*edgeType 最佳*/2,
        searchLineCount, /*findPointType 一阶导*/1, pts);
    std::printf("[%s] LinePointsLocator rc=%ld pts=%d\n", tag, rc, pts->Length());
    if (rc != 0 || pts->Length() < 10) return false;
    if (!vertical) {
        rc = loc.FitLine(*pts, /*LSQ*/0, 1, 20, 0, 0, line, rmse, &dist);
    } else {
        // FitLine 对严格竖直点集返回垃圾线（见 CONVENTIONS）：交换 x/y 拟合后再换回端点
        SciPointArray swapped;
        for (int i = 0; i < pts->Length(); ++i) { SciPoint p((*pts)[i].y, (*pts)[i].x); swapped.Append(p); }
        SciOverlay lineSwapped;
        rc = loc.FitLine(swapped, 0, 1, 20, 0, 0, &lineSwapped, rmse, &dist);
        if (rc == 0) {
            SciPoint a, b;
            if (!lineSwapped.GetLine(&a, &b)) { std::printf("[%s] GetLine failed\n", tag); return false; }
            SciPoint a2(a.y, a.x), b2(b.y, b.x);
            line->GenLine(a2, b2);
        }
    }
    std::printf("[%s] FitLine LSQ rc=%ld all-pt RMSE=%.4f span~%d\n", tag, rc, *rmse, pts->Length());
    return rc == 0;
}

// 各点到直线（两端点定义）的有符号法向偏差——直线度的"数学本体"
static std::vector<double> devToLine(SciPointArray& pts, SciPoint& a, SciPoint& b) {
    double dx = b.x - a.x, dy = b.y - a.y, n = std::hypot(dx, dy);
    std::vector<double> dev(pts.Length());
    for (int i = 0; i < pts.Length(); ++i)
        dev[i] = ((pts[i].x - a.x) * dy - (pts[i].y - a.y) * dx) / n;
    return dev;
}
static double rangeMaxMin(const std::vector<double>& d) {
    double mn = 1e18, mx = -1e18;
    for (double v : d) { mn = std::min(mn, v); mx = std::max(mx, v); }
    return mx - mn;
}

// 圆度（GD&T）：边缘点到拟合圆心的径向偏差 max-min；同时输出 (角度, 偏差) 供极坐标图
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
static void drawPolarProfile(std::vector<unsigned char>& buf, int w, int h,
                             const std::vector<double>& phi, const std::vector<double>& dev,
                             double cx, double cy, double R0, double MAG, unsigned char v) {
    std::vector<int> idx(phi.size());
    for (size_t i = 0; i < idx.size(); ++i) idx[i] = (int)i;
    std::sort(idx.begin(), idx.end(), [&](int a, int b) { return phi[a] < phi[b]; });
    auto put = [&](int x, int y) { if (x >= 0 && x < w && y >= 0 && y < h) buf[y * w + x] = v; };
    auto seg = [&](double xa, double ya, double xb, double yb) {
        double dx = xb - xa, dy = yb - ya; int n = (int)std::ceil(std::max(std::fabs(dx), std::fabs(dy))) + 1;
        for (int i = 0; i <= n; ++i) { double t = (double)i / n; put((int)(xa + t * dx + 0.5), (int)(ya + t * dy + 0.5)); }
    };
    for (size_t i = 0; i < idx.size(); ++i) {
        int a = idx[i], b = idx[(i + 1) % idx.size()];
        double ra = R0 + MAG * dev[a], rb = R0 + MAG * dev[b];
        seg(cx + ra * std::cos(phi[a]), cy + ra * std::sin(phi[a]),
            cx + rb * std::cos(phi[b]), cy + rb * std::sin(phi[b]));
    }
}

int main() {
    // --- 载入真实样图 ---
    SciImage src;
    if (!src.ReadImage("sample\\cover_glass.jpg")) { std::printf("ReadImage cover_glass.jpg failed\n"); return 1; }
    W = src.Width(); H = src.Height();
    int ch = src.Channels(), step = src.Step();
    std::printf("Loaded cover_glass.jpg: %dx%d channels=%d step=%d\n", W, H, ch, step);
    std::vector<unsigned char> buf(W * H);
    const unsigned char* p = src.ImageData();
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c) {
            const unsigned char* px = p + r * step + c * ch;
            buf[r * W + c] = (ch >= 3) ? (unsigned char)(((int)px[0] + px[1] + px[2]) / 3) : px[0];
        }
    if (!saveImg(buf, W, H, "scene")) return 2;

    SCIMV::SciSvGeometryMeasure gm;
    SCIMV::SciSvGDTTools gdt;

    // --- 1. 四条外轮廓直边 ---
    // 暗色盖板置于白色背景：向边框内扫为白->黑（polarity 1），向外为黑->白（polarity 0）。
    // ROI 避开四角圆角段，落在直边主体上。
    SciROI topROI, botROI, leftROI, rightROI;
    SciPoint topTL(1080, 70),  topBR(1750, 135);     // 顶边（短边，水平）
    SciPoint botTL(1080, 1815), botBR(1750, 1905);   // 底边（短边，水平）
    SciPoint leftTL(905, 420),  leftBR(1010, 1480);  // 左边（长边，竖直）
    SciPoint rightTL(1795, 420), rightBR(1905, 1480);// 右边（长边，竖直）
    topROI.GenRect1(topTL, topBR);
    botROI.GenRect1(botTL, botBR);
    leftROI.GenRect1(leftTL, leftBR);
    rightROI.GenRect1(rightTL, rightBR);

    SciPointArray topPts, botPts, leftPts, rightPts;
    SciOverlay topLine, botLine, leftLine, rightLine;
    float rmseTop = 0, rmseBot = 0, rmseLeft = 0, rmseRight = 0;
    if (!locateAndFitLine(src, topROI,   0, 1, 60, false, "top",   &topPts,   &topLine,   &rmseTop))   return 1;
    if (!locateAndFitLine(src, botROI,   0, 0, 60, false, "bottom",&botPts,   &botLine,   &rmseBot))   return 1;
    if (!locateAndFitLine(src, leftROI,  2, 1, 90, true,  "left",  &leftPts,  &leftLine,  &rmseLeft))  return 1;
    if (!locateAndFitLine(src, rightROI, 2, 0, 90, true,  "right", &rightPts, &rightLine, &rmseRight)) return 1;

    // --- 2. 摄像头圆孔（顶部边框内，白孔暗框：由里到外为白->黑 polarity 1） ---
    SciROI circleROI;
    SciPoint holeApprox(1722, 166);
    circleROI.GenCircle(holeApprox, 56);
    SCIMV::SciSvEllipseLocator circleLoc;
    SciOverlay circleShape;
    SciPointArray circlePts, circleEffect, circleReject; // 四个输出都必须传实体（SDK 缺陷）
    SciRegion emptyRegion;
    long rc = circleLoc.EllipseLocator(src, circleROI, emptyRegion, /*isEllipse*/false,
        /*strengthThresh*/25, /*direction 由里到外*/0, /*polarity 白->黑*/1,
        /*edgeWidth*/3, /*projectWidth*/5, /*edgeType*/2, /*fitMethod LSQ*/0,
        /*searchLineCount*/48, /*rejectRatio*/10, /*rejectDist*/5,
        /*expectRadius*/33.0f, /*radiusRange*/16.0f,
        &circleShape, &circlePts, &circleEffect, &circleReject);
    std::printf("[hole] EllipseLocator rc=%ld pts=%d effect=%d reject=%d\n",
                rc, circlePts.Length(), circleEffect.Length(), circleReject.Length());
    if (rc != 0 || circlePts.Length() < 10) return 1;
    SciPoint cFit; double rFit = 0;
    if (!circleShape.GetCircle(&cFit, &rFit)) { std::printf("GetCircle failed\n"); return 1; }
    std::printf("[hole] fitted center=(%.3f, %.3f) r=%.3f\n", cFit.x, cFit.y, rFit);

    SciPoint t1, t2, b1, b2, l1, l2, r1, r2;
    if (!topLine.GetLine(&t1, &t2) || !botLine.GetLine(&b1, &b2) ||
        !leftLine.GetLine(&l1, &l2) || !rightLine.GetLine(&r1, &r2)) {
        std::printf("GetLine failed\n"); return 1;
    }

    // --- 3. SDK 几何测量 ---
    // 3a. 线线夹角（mode=1：直线间夹角 [0,90]）
    double angTopBot = 0, angLeftRight = 0, angTopLeft = 0, angTopRight = 0;
    rc = gm.IncludedAngle(t1, t2, b1, b2, 1, &angTopBot);   if (rc) return 1;
    rc = gm.IncludedAngle(l1, l2, r1, r2, 1, &angLeftRight); if (rc) return 1;
    rc = gm.IncludedAngle(t1, t2, l1, l2, 1, &angTopLeft);   if (rc) return 1;
    rc = gm.IncludedAngle(t1, t2, r1, r2, 1, &angTopRight);  if (rc) return 1;
    std::printf("angle top|bottom=%.4f  left|right=%.4f  top^left=%.4f  top^right=%.4f\n",
                angTopBot, angLeftRight, angTopLeft, angTopRight);

    // 3b. 角点 = 顶边 ∩ 左边（盖板为真实倒圆角，角点只能作虚拟交点）
    SciPoint cornerTL;
    rc = gm.LinesIntersection(t1, t2, /*lineType 直线*/0, l1, l2, 0, /*parallelThresh*/7, &cornerTL);
    std::printf("corner(top^left) rc=%ld = (%.3f, %.3f)\n", rc, cornerTL.x, cornerTL.y);
    if (rc) return 1;

    // 3c. 摄像头孔心到顶边 / 右边的点线距离（真实装配间隙）
    double hole2top = 0, hole2right = 0, corner2hole = 0;
    rc = gm.PointToLineDistance(cFit, t1, t2, &hole2top);   if (rc) return 1;
    rc = gm.PointToLineDistance(cFit, r1, r2, &hole2right); if (rc) return 1;
    rc = gm.PointToPointDistance(cornerTL, cFit, &corner2hole); if (rc) return 1;
    std::printf("hole->top=%.4f  hole->right=%.4f  corner->hole=%.4f\n",
                hole2top, hole2right, corner2hole);

    // 3d. 盖板宽/高（点集到对边直线距离的均值）+ 平行度（max-min 带宽）
    double wMin = 0, wMax = 0, hMin = 0, hMax = 0;
    SciPoint pn, pf;
    rc = gm.PointsToLineDistance(rightPts, l1, l2, &wMin, &wMax, &pn, &pf); if (rc) return 1; // 左|右
    rc = gm.PointsToLineDistance(botPts,   t1, t2, &hMin, &hMax, &pn, &pf); if (rc) return 1; // 顶|底
    const double panelW = 0.5 * (wMin + wMax), parLR = wMax - wMin;
    const double panelH = 0.5 * (hMin + hMax), parTB = hMax - hMin;
    std::printf("panelW=%.3f (par L|R=%.4f)  panelH=%.3f (par T|B=%.4f)\n",
                panelW, parLR, panelH, parTB);

    // --- 4. 圆度：摄像头孔缘真实径向偏差 max-min（无人为缺陷） ---
    std::vector<double> phiH, devH;
    const double roundHole = roundnessMaxMin(circlePts, cFit.x, cFit.y, rFit, &phiH, &devH);
    std::printf("roundness(hole) max-min=%.4f px  (N=%d, r=%.3f)\n", roundHole, circlePts.Length(), rFit);

    // --- 5. 直线度：左、右两条长边的真实法向偏差 max-min（无人为缺陷） ---
    const std::vector<double> devLeft  = devToLine(leftPts,  l1, l2);
    const std::vector<double> devRight = devToLine(rightPts, r1, r2);
    const double straightLeft  = rangeMaxMin(devLeft);
    const double straightRight = rangeMaxMin(devRight);
    std::printf("straightness left=%.4f px (N=%d, span~%.0f)  right=%.4f px (N=%d)\n",
                straightLeft, leftPts.Length(),
                std::hypot(l2.x - l1.x, l2.y - l1.y), straightRight, rightPts.Length());

    // --- 6. SciSvGDTTools 归一化指标 [0,1] 对照 ---
    double gdtRound = 0, gdtStrL = 0, gdtStrR = 0;
    rc = gdt.Roundness(circlePts, SCI_ROUNDNESS_FITTING_CIRCLE_ERROR, &gdtRound); if (rc) return 1;
    rc = gdt.Straightness(leftPts, /*最小二乘*/0, &gdtStrL); if (rc) return 1;
    rc = gdt.Straightness(rightPts, 0, &gdtStrR); if (rc) return 1;
    std::printf("GDT Roundness=%.6f  Straightness(left)=%.6f  Straightness(right)=%.6f\n",
                gdtRound, gdtStrL, gdtStrR);

    // --- 7. 图：测量叠加（全图 + 四边直线 + 圆 + 角点 + 距离垂足） ---
    {
        std::vector<unsigned char> ov(buf);
        const int LW = 3;
        drawLineByX(ov, t1, t2, 980, 1820, LW);    // 顶边（延伸覆盖直边段）
        drawLineByX(ov, b1, b2, 980, 1820, LW);    // 底边
        drawLineByY(ov, l1, l2, 140, 1850, LW);    // 左边
        drawLineByY(ov, r1, r2, 140, 1850, LW);    // 右边
        drawCircleOutline(ov, cFit.x, cFit.y, rFit, 2);
        drawCross(ov, cFit.x, cFit.y, 22, 2);      // 孔心
        drawCross(ov, cornerTL.x, cornerTL.y, 30, 3); // 角点（虚拟交点）
        SciPoint foot1, foot2;
        rc = gm.PerpendicularProjection(cFit, t1, t2, &foot1); if (rc) { std::printf("perp1 rc=%ld\n", rc); return 1; }
        rc = gm.PerpendicularProjection(cFit, r1, r2, &foot2); if (rc) { std::printf("perp2 rc=%ld\n", rc); return 1; }
        drawSeg(ov, cFit.x, cFit.y, foot1.x, foot1.y, 2); // 孔心->顶边垂距
        drawSeg(ov, cFit.x, cFit.y, foot2.x, foot2.y, 2); // 孔心->右边垂距
        drawSeg(ov, cornerTL.x, cornerTL.y, cFit.x, cFit.y, 2); // 角点->孔心
        if (!saveImg(ov, W, H, "measure_overlay")) return 2;
    }

    // --- 8. 图：圆度极坐标偏差图（径向偏差 ×60 叠加在名义圆上） ---
    {
        const int PW = 360, PH = 360;
        std::vector<unsigned char> plot(PW * PH, 255);
        const double pcx = 180, pcy = 180, R0 = 120, MAG = 60;
        // 名义参考圆（灰）
        for (int i = 0; i < 1440; ++i) { double a = i * PI / 720.0; int x = (int)(pcx + R0 * std::cos(a) + 0.5), y = (int)(pcy + R0 * std::sin(a) + 0.5); if (x >= 0 && x < PW && y >= 0 && y < PH) plot[y * PW + x] = 205; }
        { int x = (int)pcx, y = (int)pcy; for (int d = -4; d <= 4; ++d) { if (x + d >= 0 && x + d < PW) plot[y * PW + x + d] = 205; if (y + d >= 0 && y + d < PH) plot[(y + d) * PW + x] = 205; } }
        drawPolarProfile(plot, PW, PH, phiH, devH, pcx, pcy, R0, MAG, 0); // 真实孔缘偏差
        if (!saveImg(plot, PW, PH, "roundness_plot")) return 2;
    }

    // --- 9. 图：直线度偏差剖面（×40 放大，上=左长边，下=右长边） ---
    {
        const int PW = 480, PH = 220;
        std::vector<unsigned char> plot(PW * PH, 255);
        const double ax1 = 70, ax2 = 165, MAG = 40;
        auto axis = [&](double a) { for (int x = 10; x < PW - 10; ++x) plot[(int)a * PW + x] = 205; };
        axis(ax1); axis(ax2);
        auto plotProfile = [&](SciPointArray& pts, const std::vector<double>& dev, double ay, unsigned char v) {
            std::vector<int> idx(pts.Length());
            for (int i = 0; i < (int)idx.size(); ++i) idx[i] = i;
            std::sort(idx.begin(), idx.end(), [&](int a, int b) { return pts[a].y < pts[b].y; });
            double y0 = 420, y1 = 1480; // 长边 y 跨度
            double px = -1, py = -1;
            for (int k = 0; k < (int)idx.size(); ++k) {
                int i = idx[k];
                double x = 10 + (pts[i].y - y0) / (y1 - y0) * (PW - 20);
                double y = ay - dev[i] * MAG;
                if (k > 0) { double dx = x - px, dy = y - py; int n = (int)std::ceil(std::max(std::fabs(dx), std::fabs(dy))) + 1;
                    for (int s = 0; s <= n; ++s) { double t = (double)s / n; int xx = (int)(px + t * dx + 0.5), yy = (int)(py + t * dy + 0.5); if (xx >= 0 && xx < PW && yy >= 0 && yy < PH) plot[yy * PW + xx] = v; } }
                px = x; py = y;
            }
        };
        plotProfile(leftPts, devLeft, ax1, 90);
        plotProfile(rightPts, devRight, ax2, 0);
        if (!saveImg(plot, PW, PH, "straightness_profile")) return 2;
    }

    // --- 10. 汇总：全部实测值（真实零件，无解析真值） ---
    std::printf("\n==== CH21 geometric measurement on real cover-glass (px) ====\n");
    std::printf("%-34s %10.4f\n", "angle top|bottom (deg)", angTopBot);
    std::printf("%-34s %10.4f\n", "angle left|right (deg)", angLeftRight);
    std::printf("%-34s %10.4f\n", "corner squareness top^left (deg)", angTopLeft);
    std::printf("%-34s (%.3f, %.3f)\n", "corner top^left (px)", cornerTL.x, cornerTL.y);
    std::printf("%-34s %10.4f\n", "hole center -> top edge (px)", hole2top);
    std::printf("%-34s %10.4f\n", "hole center -> right edge (px)", hole2right);
    std::printf("%-34s %10.4f\n", "corner -> hole center (px)", corner2hole);
    std::printf("%-34s (%.3f, %.3f) r=%.3f\n", "hole center / radius (px)", cFit.x, cFit.y, rFit);
    std::printf("%-34s %10.3f\n", "panel width L<->R (px)", panelW);
    std::printf("%-34s %10.3f\n", "panel height T<->B (px)", panelH);
    std::printf("%-34s %10.4f\n", "parallelism left|right (px)", parLR);
    std::printf("%-34s %10.4f\n", "parallelism top|bottom (px)", parTB);
    std::printf("%-34s %10.4f\n", "roundness hole max-min (px)", roundHole);
    std::printf("%-34s %10.4f\n", "straightness left edge (px)", straightLeft);
    std::printf("%-34s %10.4f\n", "straightness right edge (px)", straightRight);
    std::printf("%-34s %10.4f\n", "edge LSQ RMSE top (px)", rmseTop);
    std::printf("%-34s %10.4f\n", "edge LSQ RMSE left (px)", rmseLeft);
    std::printf("%-34s clean=%.6f\n", "GDT Roundness [0,1]", gdtRound);
    std::printf("%-34s L=%.6f R=%.6f\n", "GDT Straightness [0,1]", gdtStrL, gdtStrR);
    std::printf("CH21 EXAMPLE OK\n");
    return 0;
}
