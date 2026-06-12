// 第 20 章 卡尺测量与亚像素定位
//
// 真实样图：Smart3 卡尺示例方案 connector_001.jpg —— Micro-USB 连接器侧切面。
//   暗背景上明亮的金属外壳与一排明亮的接触端子（pin）。每个端子是一条竖直亮条，
//   端子两侧为暗背景：这正是卡尺的本职场景——沿水平方向搜索，量端子宽度与端子间距。
//
// SDK 使用：SciSvCaliper::Caliper —— 单边模式（mode=0/pattern=0）。本版 DLL 怪癖（与手册不符，实测）：
//     * 只有 polarity1=2 能找到边（语义实测为"沿搜索方向由暗到亮"，与头文件注释相反；0/1 均报 122504007）；
//     * 边对（edge2Idx>=1）从不输出宽度（widthArr 恒为 0），微分卡尺 mode=1 恒报 122504007；
//     * 拟合线强制竖直（angle 恒 90），x = 各搜索行边缘位置的均值，坐标为像素角点约定（整数边界 +0.5）。
//   因此端子宽度用两次单边调用求差：direction=2（从左向右）命中端子左缘（暗->亮），
//   direction=3（从右向左）命中端子右缘（沿搜索方向同为暗->亮）；两条竖直拟合线 x 之差即宽度。
//   SciSvLineLocator::LinePointsLocator —— 每条搜索线一个亚像素边缘点，作竖直宽度/倾角交叉验证。
#pragma warning(disable:4828)   // SDK 头文件为 GBK 编码，/utf-8 下抑制 C4828
#include "SciData.h"
#include "SciSvCaliper.h"
#include "SciSvLineLocator.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

static int W = 0, H = 0;                 // 运行时由样图决定
static const double PI = 3.14159265358979323846;

// 端子（pin）几何（connector_001.jpg，实测）：明亮竖条 ~34px 宽，暗间隙 ~40px。
// 端子 A 约 x∈[1003,1037]，端子 B 约 x∈[1077,1109]；左缘梯度在 y∈[780,920] 强而稳定，
// 此区间外端子顶/根部对比度骤降——卡尺 ROI 与逐行采样均限于该清晰带内。
static const int BAND_Y0 = 790, BAND_Y1 = 900;
static const int A_X0 = 985,  A_X1 = 1052;   // 仅含端子 A 的 ROI（两侧留暗边距）
static const int B_X0 = 1058, B_X1 = 1125;   // 仅含端子 B 的 ROI
static const int A_LEDGE_LO = 996, A_LEDGE_HI = 1012;   // 端子 A 左缘逐行亚像素搜索窗

static void saveImg(const std::vector<unsigned char>& buf, int w, int h, const char* name) {
    SciImage img(const_cast<unsigned char*>(buf.data()), w, h, w, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\caliper_measurement\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

static void drawLine(std::vector<unsigned char>& buf, int w, int h,
                     int x0, int y0, int x1, int y1, unsigned char v) {
    int dx = std::abs(x1 - x0), sx = x0 < x1 ? 1 : -1;
    int dy = -std::abs(y1 - y0), sy = y0 < y1 ? 1 : -1;
    int err = dx + dy;
    for (;;) {
        if (x0 >= 0 && x0 < w && y0 >= 0 && y0 < h) buf[y0 * w + x0] = v;
        if (x0 == x1 && y0 == y1) break;
        int e2 = 2 * err;
        if (e2 >= dy) { err += dy; x0 += sx; }
        if (e2 <= dx) { err += dx; y0 += sy; }
    }
}

static void drawRect(std::vector<unsigned char>& buf, int w, int h,
                     int x0, int y0, int x1, int y1, unsigned char v) {
    drawLine(buf, w, h, x0, y0, x1, y0, v);
    drawLine(buf, w, h, x1, y0, x1, y1, v);
    drawLine(buf, w, h, x1, y1, x0, y1, v);
    drawLine(buf, w, h, x0, y1, x0, y0, v);
}

static void drawCross(std::vector<unsigned char>& buf, int w, int h, double x, double y, unsigned char v) {
    int cx = (int)(x + 0.5), cy = (int)(y + 0.5);
    for (int d = -4; d <= 4; ++d) {
        if (cx + d >= 0 && cx + d < w && cy >= 0 && cy < h) buf[cy * w + cx + d] = v;
        if (cy + d >= 0 && cy + d < h && cx >= 0 && cx < w) buf[(cy + d) * w + cx] = v;
    }
}

static void stats(const std::vector<double>& v, double* mean, double* sd, double* mn, double* mx) {
    double s = 0, s2 = 0; *mn = 1e18; *mx = -1e18;
    for (double w : v) { s += w; s2 += w * w; if (w < *mn) *mn = w; if (w > *mx) *mx = w; }
    *mean = s / v.size();
    double var = s2 / v.size() - *mean * *mean;
    *sd = std::sqrt(var > 0 ? var : 0);
}

// ---- SDK 卡尺：单边模式。direction=2 从左到右、direction=3 从右到左，polarity=2（暗->亮）。
// ROI = [x0,y0]-[x1,y1]。返回拟合（竖直）边缘线的 x（像素角点约定），失败返回 -1。
static double sdkEdgeX(SciImage& src, int x0, int y0, int x1, int y1, int direction) {
    SciROI roi;
    SciPoint tl(x0, y0), br(x1, y1);
    roi.GenRect1(tl, br);
    SciRegion region;
    EdgeDirection dir;
    dir.direction1 = direction; dir.direction2 = direction;
    dir.polarity1 = 2;          // 实测唯一可用极性（沿搜索方向暗->亮；与头文件注释相反）
    dir.polarity2 = 0;
    EdgeFilter filter;
    filter.searchLineCount = 20; filter.edgeWidth = 3; filter.projectWidth = 1;
    filter.sensitivity = 30; filter.strengthThresh = 30; filter.strengthLimit = 255;
    EdgeScoring scoring;
    scoring.maxResultNum = 5; scoring.expectDist = 34; scoring.sortMethod = 0;
    double avg = 0;
    SciVarArray widthArr, scoreArr, ang1Arr, ang2Arr;
    int mxi = -1, mni = -1;
    SciPointArray pos1, pos2;
    SCIMV::SciSvCaliper cal;
    long rc = cal.Caliper(src, roi, region, /*mode 卡尺*/0, dir, filter, /*trend*/0,
                          /*pattern 指定边缘*/0, /*edge1Idx*/1, /*edge2Idx 单边*/0, scoring,
                          &avg, &widthArr, &scoreArr, &mxi, &mni, &pos1, &ang1Arr, &pos2, &ang2Arr);
    if (rc != 0 || pos1.Length() < 2) { std::printf("SciSvCaliper d=%d rc=%ld n=%d\n", direction, rc, pos1.Length()); return -1; }
    return 0.5 * (pos1[0].x + pos1[1].x);   // 拟合线竖直，两端点 x 相同
}

// 给定 ROI 的端子左缘、右缘（两次单边调用），返回 width=右-左，并输出左右缘 x。
static bool sdkPin(SciImage& src, int x0, int y0, int x1, int y1, double* xl, double* xr, double* width) {
    double e2 = sdkEdgeX(src, x0, y0, x1, y1, 2);   // 从左向右搜索命中的边
    double e3 = sdkEdgeX(src, x0, y0, x1, y1, 3);   // 从右向左搜索命中的边
    if (e2 < 0 || e3 < 0) return false;
    *xl = std::min(e2, e3); *xr = std::max(e2, e3); *width = *xr - *xl;   // 两缘按 x 排序
    return true;
}

// ---- 自写：单行剖面的上升沿（暗->亮）亚像素位置（一阶差分极大 + 抛物线插值），失败返回 -1。
static double subpixRisingEdge(const std::vector<unsigned char>& buf, int stride, int row, int xlo, int xhi) {
    int kBest = -1; double dBest = -1e9;
    for (int x = xlo; x + 1 <= xhi; ++x) {
        double d = (double)buf[row * stride + x + 1] - buf[row * stride + x];
        if (d > dBest) { dBest = d; kBest = x; }
    }
    if (kBest <= xlo || kBest + 1 >= xhi) return -1;
    double d0 = (double)buf[row * stride + kBest]     - buf[row * stride + kBest - 1];
    double d1 = (double)buf[row * stride + kBest + 1] - buf[row * stride + kBest];
    double d2 = (double)buf[row * stride + kBest + 2] - buf[row * stride + kBest + 1];
    double denom = d0 - 2 * d1 + d2;
    double delta = denom != 0 ? 0.5 * (d0 - d2) / denom : 0;
    return kBest + 0.5 + delta;   // 像素中心坐标
}

// ---- LinePointsLocator 找近竖直边缘点集，自拟合 x = a*y + b（规避 FitLine 竖直缺陷）
static bool llEdgeFit(SciImage& src, int x0, int x1, int polarity,
                      double* a, double* b, SciPointArray* outPts) {
    SciROI roi;
    SciPoint tl(x0, BAND_Y0), br(x1, BAND_Y1);
    roi.GenRect1(tl, br);
    SciRegion region;
    SCIMV::SciSvLineLocator loc;
    SciPointArray pts;
    long rc = loc.LinePointsLocator(src, roi, region, /*strengthThresh*/30, /*direction 左->右*/2,
                                    polarity, /*edgeWidth*/3, /*projectWidth*/1, /*edgeType 最佳*/2,
                                    /*searchLineCount*/16, /*findPointType 一阶导*/1, &pts);
    if (rc != 0 || pts.Length() < 8) { std::printf("LinePointsLocator rc=%ld pts=%d\n", rc, pts.Length()); return false; }
    int n = pts.Length();
    double sy = 0, sx = 0, syy = 0, sxy = 0;
    for (int i = 0; i < n; ++i) { sy += pts[i].y; sx += pts[i].x; syy += pts[i].y * pts[i].y; sxy += pts[i].x * pts[i].y; }
    double d = n * syy - sy * sy;
    *a = (n * sxy - sx * sy) / d;
    *b = (sx - *a * sy) / n;
    if (outPts) *outPts = pts;
    return true;
}

int main() {
    // ---------- 1. 载入真实样图 ----------
    SciImage src;
    if (!src.ReadImage("sample\\connector_001.jpg")) { std::printf("ReadImage failed\n"); return 1; }
    W = src.Width(); H = src.Height();
    int ch = src.Channels(), step = src.Step();
    std::printf("Loaded connector_001.jpg: %dx%d channels=%d step=%d\n", W, H, ch, step);
    std::vector<unsigned char> buf(W * H);
    const unsigned char* p = src.ImageData();
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c) {
            const unsigned char* px = p + r * step + c * ch;
            buf[r * W + c] = (ch >= 3) ? (unsigned char)(((int)px[0] + px[1] + px[2]) / 3) : px[0];
        }
    saveImg(buf, W, H, "scene");

    // ---------- 2. SDK 卡尺：端子宽度与端子间距（两次单边调用） ----------
    double aL, aR, wA, bL, bR, wB;
    if (!sdkPin(src, A_X0, BAND_Y0, A_X1, BAND_Y1, &aL, &aR, &wA)) return 1;
    if (!sdkPin(src, B_X0, BAND_Y0, B_X1, BAND_Y1, &bL, &bR, &wB)) return 1;
    double cA = 0.5 * (aL + aR), cB = 0.5 * (bL + bR);
    double pitch = cB - cA;     // 端子中心间距
    double gap   = bL - aR;     // 端子 A 右缘到端子 B 左缘的暗间隙宽度
    std::printf("Pin A: left=%.4f right=%.4f width=%.4f  (center=%.4f)\n", aL, aR, wA, cA);
    std::printf("Pin B: left=%.4f right=%.4f width=%.4f  (center=%.4f)\n", bL, bR, wB, cB);
    std::printf("Pitch (A->B center)=%.4f   Gap (A.right->B.left)=%.4f\n", pitch, gap);

    // ---------- 3. 亚像素重复精度：在 ROI 上下微移（±8px，17 次）下测同一组量，取标准差 ----------
    std::vector<double> vWA, vWB, vPitch, vGap;
    for (int dy = -8; dy <= 8; ++dy) {
        double l1, r1, w1, l2, r2, w2;
        if (!sdkPin(src, A_X0, BAND_Y0 + dy, A_X1, BAND_Y1 + dy, &l1, &r1, &w1) ||
            !sdkPin(src, B_X0, BAND_Y0 + dy, B_X1, BAND_Y1 + dy, &l2, &r2, &w2)) {
            std::printf("  (shift dy=%d skipped: caliper found no edge)\n", dy);
            continue;
        }
        vWA.push_back(w1); vWB.push_back(w2);
        vPitch.push_back(0.5 * (l2 + r2) - 0.5 * (l1 + r1));
        vGap.push_back(l2 - r1);
    }
    std::printf("Repeatability trials succeeded: %d / 17\n", (int)vWA.size());
    double m, sd, mn, mx;
    stats(vWA, &m, &sd, &mn, &mx);
    std::printf("Repeatability Pin A width (17 ROI shifts): mean=%.4f std=%.4f min=%.4f max=%.4f\n", m, sd, mn, mx);
    double sdWB; stats(vWB, &m, &sdWB, &mn, &mx);
    std::printf("Repeatability Pin B width (17 ROI shifts): mean=%.4f std=%.4f min=%.4f max=%.4f\n", m, sdWB, mn, mx);
    double sdPitch; stats(vPitch, &m, &sdPitch, &mn, &mx);
    std::printf("Repeatability Pitch       (17 ROI shifts): mean=%.4f std=%.4f min=%.4f max=%.4f\n", m, sdPitch, mn, mx);
    double sdGap; stats(vGap, &m, &sdGap, &mn, &mx);
    std::printf("Repeatability Gap         (17 ROI shifts): mean=%.4f std=%.4f min=%.4f max=%.4f\n", m, sdGap, mn, mx);

    // ---------- 4. 逐搜索行亚像素边缘散布（端子 A 左缘）：自写抛物线插值，报告 edge-position σ ----------
    std::vector<double> edgeXs;
    for (int row = BAND_Y0; row <= BAND_Y1; ++row) {
        double e = subpixRisingEdge(buf, W, row, A_LEDGE_LO, A_LEDGE_HI);
        if (e > 0) edgeXs.push_back(e);
    }
    double eMean, eSd, eMn, eMx;
    stats(edgeXs, &eMean, &eSd, &eMn, &eMx);
    std::printf("Pin A left edge per-row subpixel (%d rows): mean=%.4f std=%.4f min=%.4f max=%.4f\n",
                (int)edgeXs.size(), eMean, eSd, eMn, eMx);

    // ---------- 5. LinePointsLocator 交叉验证：端子 A 的竖直宽度与倾角 ----------
    {
        double a1, b1, a2, b2;
        SciPointArray ptsL, ptsR;
        if (llEdgeFit(src, A_X0, (A_X0 + A_X1) / 2, /*暗->亮*/0, &a1, &b1, &ptsL) &&
            llEdgeFit(src, (A_X0 + A_X1) / 2, A_X1, /*亮->暗*/1, &a2, &b2, &ptsR)) {
            double yc = 0.5 * (BAND_Y0 + BAND_Y1);
            double xl = a1 * yc + b1, xr = a2 * yc + b2, am = 0.5 * (a1 + a2);
            double wPerp = (xr - xl) / std::sqrt(1.0 + am * am);
            std::printf("LinePointsLocator Pin A: horiz width=%.4f perp width=%.4f tilt=%.3f deg\n",
                        xr - xl, wPerp, std::atan(-a1) * 180.0 / PI);
        }
    }

    // ---------- 6. 结果图：卡尺 ROI + 找到的边缘线（crop+放大） ----------
    {
        std::vector<unsigned char> vis = buf;
        drawRect(vis, W, H, A_X0, BAND_Y0, A_X1, BAND_Y1, 255);
        drawRect(vis, W, H, B_X0, BAND_Y0, B_X1, BAND_Y1, 255);
        // 找到的竖直边缘线：左缘亮、右缘暗
        for (double ex : {aL, bL}) { int c = (int)(ex + 0.5); for (int r = BAND_Y0; r <= BAND_Y1; ++r) if (c >= 0 && c < W) vis[r * W + c] = 255; }
        for (double ex : {aR, bR}) { int c = (int)(ex + 0.5); for (int r = BAND_Y0; r <= BAND_Y1; ++r) if (c >= 0 && c < W) vis[r * W + c] = 0; }
        // 逐行亚像素边缘点（端子 A 左缘）
        for (int row = BAND_Y0; row <= BAND_Y1; row += 8) {
            double e = subpixRisingEdge(buf, W, row, A_LEDGE_LO, A_LEDGE_HI);
            if (e > 0) drawCross(vis, W, H, e, row, 128);
        }
        // crop + 3x 放大
        const int CX0 = 955, CY0 = 715, CW = 220, CHh = 235, Z = 3;
        std::vector<unsigned char> zoom(CW * Z * CHh * Z);
        for (int r = 0; r < CHh * Z; ++r)
            for (int c = 0; c < CW * Z; ++c)
                zoom[r * CW * Z + c] = vis[(CY0 + r / Z) * W + CX0 + c / Z];
        saveImg(zoom, CW * Z, CHh * Z, "caliper_result");
    }

    // ---------- 7. 边缘剖面图：端子 A 左缘，单行原始 vs 多行投影平均 + 亚像素位置 ----------
    {
        const int X0 = 988, X1 = 1015, NPRO = X1 - X0 + 1;
        std::vector<double> raw(NPRO), avg(NPRO, 0.0);
        int yMid = (BAND_Y0 + BAND_Y1) / 2;
        for (int i = 0; i < NPRO; ++i) raw[i] = buf[yMid * W + X0 + i];
        int nrows = 0;
        for (int r = BAND_Y0; r <= BAND_Y1; ++r) { for (int i = 0; i < NPRO; ++i) avg[i] += buf[r * W + X0 + i]; ++nrows; }
        for (auto& v : avg) v /= nrows;
        // 平均剖面的亚像素边缘
        int kBest = 1; double dBest = -1e9;
        for (int i = 0; i + 1 < NPRO; ++i) { double d = avg[i + 1] - avg[i]; if (d > dBest) { dBest = d; kBest = i; } }
        double d0 = avg[kBest] - avg[kBest - 1], d1 = avg[kBest + 1] - avg[kBest], d2 = avg[kBest + 2] - avg[kBest + 1];
        double denom = d0 - 2 * d1 + d2;
        double delta = denom != 0 ? 0.5 * (d0 - d2) / denom : 0;
        double xSub = X0 + kBest + 0.5 + delta;
        std::printf("Edge profile @pinA-left: parabola subpixel edge=%.3f (per-row mean=%.3f)\n", xSub, eMean);
        const int PW = 900, PHh = 600;
        std::vector<unsigned char> plot(PW * PHh, 255);
        const int PL = 70, PR = 860, PT = 40, PB = 540;
        auto px = [&](double x) { return PL + (int)((x - X0) / (double)(NPRO - 1) * (PR - PL) + 0.5); };
        auto py = [&](double g) { return PB - (int)(g / 255.0 * (PB - PT) + 0.5); };
        drawLine(plot, PW, PHh, PL, PB, PR, PB, 0);
        drawLine(plot, PW, PHh, PL, PB, PL, PT, 0);
        for (int i = 0; i < NPRO; i += 5) drawLine(plot, PW, PHh, px(X0 + i), PB, px(X0 + i), PB + 6, 0);
        for (int g = 0; g <= 250; g += 50) drawLine(plot, PW, PHh, PL - 6, py(g), PL, py(g), 0);
        for (int i = 0; i < NPRO; ++i) {                  // 单行原始：灰色方块
            int cx = px(X0 + i), cy = py(raw[i]);
            for (int rr = cy - 3; rr <= cy + 3; ++rr) for (int cc = cx - 3; cc <= cx + 3; ++cc)
                if (rr >= 0 && rr < PHh && cc >= 0 && cc < PW) plot[rr * PW + cc] = 160;
        }
        for (int i = 1; i < NPRO; ++i)                    // 平均剖面：黑色折线
            drawLine(plot, PW, PHh, px(X0 + i - 1), py(avg[i - 1]), px(X0 + i), py(avg[i]), 0);
        int xe = px(xSub);
        for (int r = PT; r <= PB; r += 8) drawLine(plot, PW, PHh, xe, r, xe, r + 4, 0);
        saveImg(plot, PW, PHh, "edge_profile");
    }

    // ---------- 8. 边缘梯度 8 倍放大：真实边缘的灰度渐变即亚像素信息的载体 ----------
    {
        const int CX0 = 992, CY0 = 790, CW = 26, CHh = 80, Z = 8;
        std::vector<unsigned char> zoom(CW * Z * CHh * Z);
        for (int r = 0; r < CHh * Z; ++r)
            for (int c = 0; c < CW * Z; ++c)
                zoom[r * CW * Z + c] = buf[(CY0 + r / Z) * W + CX0 + c / Z];
        // 叠加亚像素边缘竖线（端子 A 左缘均值位置）
        int xe = (int)((eMean - CX0) * Z + 0.5);
        for (int r = 0; r < CHh * Z; r += 12) for (int rr = r; rr < r + 6 && rr < CHh * Z; ++rr)
            if (xe >= 0 && xe < CW * Z) zoom[rr * CW * Z + xe] = (zoom[rr * CW * Z + xe] > 128 ? 0 : 255);
        saveImg(zoom, CW * Z, CHh * Z, "edge_zoom");
    }

    std::printf("CH20 EXAMPLE OK (pinA w=%.4f pinB w=%.4f pitch=%.4f; width std=%.4f edge-pos std=%.4f)\n",
                wA, wB, pitch, sd, eSd);
    return 0;
}
