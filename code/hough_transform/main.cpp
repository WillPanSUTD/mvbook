#pragma warning(disable : 4828)   // SDK 头文件为 GBK 编码，屏蔽 /utf-8 下的字符集警告
#include "SciData.h"
#include "SciSvHoughLines.h"
#include "SciSvHoughCircles.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>

static const int W = 480, H = 360;
static const double PI = 3.14159265358979323846;

// ---------- 真值定义 ----------
struct GtSeg { double x1, y1, x2, y2; bool dashed; const char* name; };
static const GtSeg GT_SEGS[3] = {
    { 120,  15,  45, 295, false, "L1" },   // 陡斜线（实线）
    { 140,  45, 455, 125, true,  "L2" },   // 虚线：每 30px 周期只画 16px，断裂率 ~47%
    { 200, 330, 430, 120, false, "L3" },   // 对角线（实线）
};
struct GtCircle { double cx, cy, r, arcBeg, arcEnd; const char* name; };
static const GtCircle GT_CIRCLES[2] = {
    { 150, 230, 50,   0, 360, "C1" },      // 完整圆
    { 380, 270, 60,  80, 296, "C2" },      // 缺损圆：只画 216° 圆弧，缺 40%
};

// 线段两端点 -> 法线式 (rho, theta)，theta∈[0,180) 度，rho 带符号
static void normalForm(double x1, double y1, double x2, double y2,
                       double* rho, double* thetaDeg) {
    double nx = y2 - y1, ny = -(x2 - x1);          // 法向量 = 方向向量旋转 90°
    double th = std::atan2(ny, nx);
    if (th < 0) th += PI;
    if (th >= PI) th -= PI;
    *thetaDeg = th * 180.0 / PI;
    *rho = x1 * std::cos(th) + y1 * std::sin(th);
}

// (rho,theta) 比较：theta 模 180° 回绕时 rho 反号
static bool sameLine(double r1, double t1, double r2, double t2,
                     double tolR, double tolT) {
    double dt = std::fabs(t1 - t2);
    if (dt > 90.0) { dt = 180.0 - dt; r2 = -r2; }
    return dt <= tolT && std::fabs(r1 - r2) <= tolR;
}

// ---------- 场景绘制 ----------
static void strokeSeg(std::vector<unsigned char>& img, const GtSeg& s,
                      unsigned char v, double halfw) {
    double dx = s.x2 - s.x1, dy = s.y2 - s.y1, len = std::sqrt(dx * dx + dy * dy);
    double ux = dx / len, uy = dy / len;
    int x0 = (int)std::floor(std::fmin(s.x1, s.x2) - halfw - 1);
    int x1 = (int)std::ceil(std::fmax(s.x1, s.x2) + halfw + 1);
    int y0 = (int)std::floor(std::fmin(s.y1, s.y2) - halfw - 1);
    int y1 = (int)std::ceil(std::fmax(s.y1, s.y2) + halfw + 1);
    if (x0 < 0) x0 = 0; if (y0 < 0) y0 = 0;
    if (x1 >= W) x1 = W - 1; if (y1 >= H) y1 = H - 1;
    for (int y = y0; y <= y1; ++y)
        for (int x = x0; x <= x1; ++x) {
            double px = x - s.x1, py = y - s.y1;
            double t = px * ux + py * uy;
            if (t < 0 || t > len) continue;
            if (std::fabs(px * uy - py * ux) > halfw) continue;
            if (s.dashed && std::fmod(t, 30.0) >= 16.0) continue;   // 虚线：画 16 空 14
            img[y * W + x] = v;
        }
}

static void strokeArc(std::vector<unsigned char>& img, const GtCircle& c,
                      unsigned char v, double halfw) {
    int x0 = (int)std::floor(c.cx - c.r - halfw - 1), x1 = (int)std::ceil(c.cx + c.r + halfw + 1);
    int y0 = (int)std::floor(c.cy - c.r - halfw - 1), y1 = (int)std::ceil(c.cy + c.r + halfw + 1);
    if (x0 < 0) x0 = 0; if (y0 < 0) y0 = 0;
    if (x1 >= W) x1 = W - 1; if (y1 >= H) y1 = H - 1;
    for (int y = y0; y <= y1; ++y)
        for (int x = x0; x <= x1; ++x) {
            double px = x - c.cx, py = y - c.cy;
            if (std::fabs(std::sqrt(px * px + py * py) - c.r) > halfw) continue;
            double a = std::atan2(py, px) * 180.0 / PI;
            if (a < 0) a += 360.0;
            if (a < c.arcBeg || a > c.arcEnd) continue;             // 缺损扇区不画
            img[y * W + x] = v;
        }
}

static std::vector<unsigned char> makeScene() {
    std::vector<unsigned char> img(W * H, 200);
    for (const auto& s : GT_SEGS) strokeSeg(img, s, 60, 1.4);
    for (const auto& c : GT_CIRCLES) strokeArc(img, c, 60, 1.4);
    std::mt19937 rng(7);
    std::uniform_real_distribution<double> ux(6.0, W - 6.0), uy(6.0, H - 6.0), ur(1.0, 2.2);
    for (int k = 0; k < 40; ++k) {                                  // 40 个杂散斑点
        double cx = ux(rng), cy = uy(rng), rad = ur(rng);
        for (int y = (int)(cy - 3); y <= (int)(cy + 3); ++y)
            for (int x = (int)(cx - 3); x <= (int)(cx + 3); ++x) {
                double dx = x - cx, dy = y - cy;
                if (x >= 0 && x < W && y >= 0 && y < H && dx * dx + dy * dy <= rad * rad)
                    img[y * W + x] = 60;
            }
    }
    std::normal_distribution<double> noise(0.0, 8.0);
    for (auto& p : img) {
        int v = (int)(p + noise(rng) + 0.5);
        p = (unsigned char)(v < 0 ? 0 : (v > 255 ? 255 : v));
    }
    return img;
}

// ---------- 输出工具 ----------
static void saveImg(const std::vector<unsigned char>& buf, int w, int h, const char* name) {
    SciImage img(const_cast<unsigned char*>(buf.data()), w, h, w, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\hough_transform\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

static void setPx(std::vector<unsigned char>& buf, int x, int y, unsigned char v) {
    if (x >= 0 && x < W && y >= 0 && y < H) buf[y * W + x] = v;
}

static void drawSegOverlay(std::vector<unsigned char>& buf, double x1, double y1,
                           double x2, double y2, unsigned char v) {
    double dx = x2 - x1, dy = y2 - y1, len = std::sqrt(dx * dx + dy * dy);
    if (len < 1) return;
    for (double t = 0; t <= len; t += 0.4) {
        int x = (int)(x1 + t * dx / len + 0.5), y = (int)(y1 + t * dy / len + 0.5);
        setPx(buf, x, y, v); setPx(buf, x + 1, y, v); setPx(buf, x, y + 1, v);
    }
}

static void drawCircleOverlay(std::vector<unsigned char>& buf, double cx, double cy,
                              double r, unsigned char v) {
    for (double a = 0; a < 360.0; a += 0.15) {
        int x = (int)(cx + r * std::cos(a * PI / 180.0) + 0.5);
        int y = (int)(cy + r * std::sin(a * PI / 180.0) + 0.5);
        setPx(buf, x, y, v); setPx(buf, x + 1, y, v);
    }
}

static void drawCross(std::vector<unsigned char>& buf, double x, double y, unsigned char v) {
    int cx = (int)(x + 0.5), cy = (int)(y + 0.5);
    for (int d = -4; d <= 4; ++d) { setPx(buf, cx + d, cy, v); setPx(buf, cx, cy + d, v); }
}

int main() {
    auto scene = makeScene();
    saveImg(scene, W, H, "scene");

    // ---------- 1. 手工边缘提取（Sobel 幅值阈值化）：累加器与朴素拟合共用 ----------
    std::vector<unsigned char> edgeImg(W * H, 0);
    std::vector<int> ex, ey;
    for (int y = 2; y < H - 2; ++y)
        for (int x = 2; x < W - 2; ++x) {
            const unsigned char* p = &scene[y * W + x];
            double gx = -(double)p[-W - 1] + p[-W + 1] - 2.0 * p[-1] + 2.0 * p[1] - p[W - 1] + p[W + 1];
            double gy = -(double)p[-W - 1] - 2.0 * p[-W] - p[-W + 1] + p[W - 1] + 2.0 * p[W] + p[W + 1];
            if (std::sqrt(gx * gx + gy * gy) >= 200.0) {            // σ=8 噪声下 7σ 以上，几乎无虚警
                edgeImg[y * W + x] = 255;
                ex.push_back(x); ey.push_back(y);
            }
        }
    std::printf("edge points (Sobel mag>=200): %zu\n", ex.size());
    saveImg(edgeImg, W, H, "edges");

    // ---------- 2. 手工 (rho,theta) 累加器：每个边缘点沿 theta 投一条正弦票 ----------
    const int NTH = 180, RMAX = 600, NR = 2 * RMAX + 1;             // 1° × 1px 分辨率
    double ct[NTH], st[NTH];
    for (int i = 0; i < NTH; ++i) { ct[i] = std::cos(i * PI / 180.0); st[i] = std::sin(i * PI / 180.0); }
    std::vector<int> acc(NTH * NR, 0);
    for (size_t k = 0; k < ex.size(); ++k)
        for (int i = 0; i < NTH; ++i) {
            int bin = (int)std::lround(ex[k] * ct[i] + ey[k] * st[i]) + RMAX;
            ++acc[i * NR + bin];
        }
    int maxAcc = 0;
    for (int v : acc) if (v > maxAcc) maxAcc = v;

    // 可视化：theta 横轴(×2 放大到 360 列)，rho 纵轴(2px 合并为 601 行)，sqrt 拉伸
    const int VW = 360, VH = 601;
    std::vector<unsigned char> vis(VW * VH, 0);
    for (int vr = 0; vr < VH; ++vr)
        for (int vt = 0; vt < VW; ++vt) {
            int t = vt / 2, r0 = vr * 2;
            int m = acc[t * NR + r0];
            if (r0 + 1 < NR && acc[t * NR + r0 + 1] > m) m = acc[t * NR + r0 + 1];
            vis[vr * VW + vt] = (unsigned char)(255.0 * std::sqrt((double)m / maxAcc) + 0.5);
        }
    saveImg(vis, VW, VH, "accumulator");

    // 峰值提取：3 次全局最大 + 邻域非极大值抑制（theta±8°，rho±15px）
    std::vector<int> nms = acc;
    double peakR[3], peakT[3]; int peakV[3];
    for (int k = 0; k < 3; ++k) {
        int bi = 0, bv = -1;
        for (int i = 0; i < NTH * NR; ++i) if (nms[i] > bv) { bv = nms[i]; bi = i; }
        int ti = bi / NR, ri = bi % NR;
        double sw = 0, swt = 0, swr = 0;                            // 5×5 加权重心做亚 bin 精化
        for (int dt = -2; dt <= 2; ++dt)
            for (int dr = -2; dr <= 2; ++dr) {
                int t = ti + dt, r = ri + dr;
                if (t < 0 || t >= NTH || r < 0 || r >= NR) continue;
                double w = acc[t * NR + r];
                sw += w; swt += w * t; swr += w * r;
            }
        peakT[k] = swt / sw; peakR[k] = swr / sw - RMAX; peakV[k] = bv;
        for (int t = ti - 8; t <= ti + 8; ++t)
            for (int r = ri - 15; r <= ri + 15; ++r)
                if (t >= 0 && t < NTH && r >= 0 && r < NR) nms[t * NR + r] = 0;
    }

    // 预测 vs 实测：每条真值线匹配最近峰
    std::printf("--- accumulator peaks: predicted vs measured ---\n");
    int peakHit = 0;
    for (const auto& s : GT_SEGS) {
        double gr, gt;
        normalForm(s.x1, s.y1, s.x2, s.y2, &gr, &gt);
        int best = -1;
        for (int k = 0; k < 3; ++k)
            if (sameLine(gr, gt, peakR[k], peakT[k], 8.0, 4.0)) { best = k; break; }
        if (best >= 0) {
            ++peakHit;
            std::printf("%s%s: predicted rho=%7.2f theta=%6.2f | measured rho=%7.2f theta=%6.2f votes=%d\n",
                        s.name, s.dashed ? "(dashed)" : "        ",
                        gr, gt, peakR[best], peakT[best], peakV[best]);
        } else {
            std::printf("%s: predicted rho=%7.2f theta=%6.2f | NO PEAK MATCH\n", s.name, gr, gt);
        }
    }
    if (peakHit < 2) { std::printf("accumulator verification failed\n"); return 1; }

    // ---------- 3. SDK 霍夫直线 ----------
    SciImage src(scene.data(), W, H, W, 1, SCI_IMAGE_8U);
    SciROI fullROI;
    SciPoint tl(0, 0), br(W, H);                                    // GenRect1 右下角排他 -> 传 (W,H)
    fullROI.GenRect1(tl, br);

    // 参数实测说明：
    // 1) AngleCheck 语义与头文件注释相反：false=找角度范围内的直线，true=找范围外的；
    //    传 true+全范围 [-90,90] 会得到 122408001（找不到合适直线）。
    // 2) 默认 Canny 20/40 在 σ=8 噪声下边缘虚警过多，累加器里会出现贯穿全图的
    //    幻影对角线；提到 60/120 后恰好只检出 3 条真值线。
    // 3) 返回端点是无限长直线与图像边界的交点（非线段端点），角度 = 90°-θ。
    SCIMV::SciSvHoughLines houghL;
    SciPointArray term;
    SciVarArray lineAng, lineLen;
    long rc = houghL.FindHoughLines(src, fullROI, /*cannyLow*/ 60, /*cannyHigh*/ 120,
        /*accumThreshold*/ 65, /*minAngle*/ -90, /*maxAngle*/ 90,
        /*AngleGap*/ 5, /*DistGap*/ 10, /*maxNum*/ 6, /*AngleCheck 范围内*/ false,
        &term, &lineAng, &lineLen);
    std::printf("--- SDK FindHoughLines rc=%ld lines=%d (terminal pts=%d) ---\n",
                rc, lineAng.Length(), term.Length());
    if (rc != 0 || term.Length() != 2 * lineAng.Length()) return 1;

    auto linesOver = scene;
    bool gtFound[3] = { false, false, false };
    for (int j = 0; j < lineAng.Length(); ++j) {
        double x1 = term[2 * j].x, y1 = term[2 * j].y;
        double x2 = term[2 * j + 1].x, y2 = term[2 * j + 1].y;
        double dr, dt;
        normalForm(x1, y1, x2, y2, &dr, &dt);
        const char* hit = "unmatched";
        for (int g = 0; g < 3; ++g) {
            double gr, gt;
            normalForm(GT_SEGS[g].x1, GT_SEGS[g].y1, GT_SEGS[g].x2, GT_SEGS[g].y2, &gr, &gt);
            if (sameLine(gr, gt, dr, dt, 8.0, 4.0)) { gtFound[g] = true; hit = GT_SEGS[g].name; break; }
        }
        std::printf("line %d: (%.1f,%.1f)-(%.1f,%.1f) rho=%7.2f theta=%6.2f sdkAngle=%.2f len=%.1f -> %s\n",
                    j, x1, y1, x2, y2, dr, dt, lineAng[j].D(), lineLen[j].D(), hit);
        drawSegOverlay(linesOver, x1, y1, x2, y2, 255);
    }
    saveImg(linesOver, W, H, "hough_lines");
    if (!gtFound[0] || !gtFound[1] || !gtFound[2]) {
        std::printf("SDK missed a ground-truth line (dashed L2 found: %s)\n", gtFound[1] ? "yes" : "NO");
        return 1;
    }
    std::printf("dashed line L2 FOUND despite ~47%% gaps (global voting bridges them)\n");

    // ---------- 4. 反例：对全部边缘点做单直线总体最小二乘拟合（PCA） ----------
    double mx = 0, my = 0;
    for (size_t k = 0; k < ex.size(); ++k) { mx += ex[k]; my += ey[k]; }
    mx /= ex.size(); my /= ey.size();
    double sxx = 0, sxy = 0, syy = 0;
    for (size_t k = 0; k < ex.size(); ++k) {
        double dx = ex[k] - mx, dy = ey[k] - my;
        sxx += dx * dx; sxy += dx * dy; syy += dy * dy;
    }
    sxx /= ex.size(); sxy /= ex.size(); syy /= ex.size();
    double phi = 0.5 * std::atan2(2 * sxy, sxx - syy);              // 主轴方向
    double nth = phi + PI / 2;
    if (nth < 0) nth += PI;
    if (nth >= PI) nth -= PI;
    double nrho = mx * std::cos(nth) + my * std::sin(nth);
    double lamMin = 0.5 * (sxx + syy - std::sqrt((sxx - syy) * (sxx - syy) + 4 * sxy * sxy));
    double naiveRMS = std::sqrt(lamMin);                            // 全点到拟合线的 RMS 距离
    std::printf("--- naive single-line LSQ fit over ALL %zu edge points ---\n", ex.size());
    std::printf("fit: rho=%.2f theta=%.2f deg, RMS distance=%.1f px (garbage: matches none of L1/L2/L3)\n",
                nrho, nth * 180.0 / PI, naiveRMS);
    auto naiveOver = scene;
    {
        double c = std::cos(nth), s = std::sin(nth);
        drawSegOverlay(naiveOver, nrho * c - 800 * s, nrho * s + 800 * c,
                       nrho * c + 800 * s, nrho * s - 800 * c, 255);
    }
    saveImg(naiveOver, W, H, "naive_fit");

    // ---------- 5. SDK 霍夫圆 ----------
    SCIMV::SciSvHoughCircles houghC;
    SciPointArray centers;
    SciVarArray radii;
    // 参数实测说明：edgeThreshold 默认 80 偏低，噪声下会冒出半径贴着 maxRadius 的
    // 幻影圆；提到 160、accumThreshold 65 后即便允许 maxNum=4 也只检出两个真值圆。
    rc = houghC.FindHoughCircles(src, fullROI, /*minDist*/ 100, /*edgeThreshold*/ 160,
        /*accumThreshold*/ 65, /*minRadius*/ 35, /*maxRadius*/ 75, /*maxNum*/ 4,
        &centers, &radii);
    std::printf("--- SDK FindHoughCircles rc=%ld circles=%d ---\n", rc, centers.Length());
    if (rc != 0) return 1;

    auto circOver = scene;
    int circleHit = 0;
    double maxCenterErr = 0, maxRadiusErr = 0;
    for (int j = 0; j < centers.Length(); ++j) {
        double cx = centers[j].x, cy = centers[j].y, r = radii[j].D();
        int best = -1; double bd = 1e9;
        for (int g = 0; g < 2; ++g) {
            double d = std::hypot(cx - GT_CIRCLES[g].cx, cy - GT_CIRCLES[g].cy);
            if (d < bd) { bd = d; best = g; }
        }
        const GtCircle& gc = GT_CIRCLES[best];
        double rErr = std::fabs(r - gc.r);
        std::printf("circle %d: center(%.1f,%.1f) r=%.1f | GT %s%s center(%.0f,%.0f) r=%.0f | cErr=%.2f rErr=%.2f\n",
                    j, cx, cy, r, gc.name, (gc.arcEnd - gc.arcBeg < 360 ? "(occluded 40%)" : ""),
                    gc.cx, gc.cy, gc.r, bd, rErr);
        if (bd <= 8.0 && rErr <= 6.0) {
            ++circleHit;
            if (bd > maxCenterErr) maxCenterErr = bd;
            if (rErr > maxRadiusErr) maxRadiusErr = rErr;
        }
        drawCircleOverlay(circOver, cx, cy, r, 255);
        drawCross(circOver, cx, cy, 255);
    }
    saveImg(circOver, W, H, "hough_circles");
    if (circleHit < 2) { std::printf("SDK missed a circle (occluded C2 critical)\n"); return 1; }

    std::printf("CH15 EXAMPLE OK lines=3/3(dashed found) peaks=%d/3 circles=2/2(occluded found, "
                "cErr<=%.2fpx rErr<=%.2fpx) naiveFitRMS=%.1fpx\n",
                peakHit, maxCenterErr, maxRadiusErr, naiveRMS);
    return 0;
}
