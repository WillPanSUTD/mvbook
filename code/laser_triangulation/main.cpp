#pragma warning(disable : 4828) // SDK 头文件为 GBK 编码，屏蔽 /utf-8 下的字符集警告
#include "SciData.h"
#include "Sci3DData.h"
#ifndef DLL_EXPORTS
#define DLL_EXPORTS // SciSv3DLaserTriangle.h：定义后取 dllimport 路径
#endif
#include "SciSv3DLaserTriangle.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <vector>

// ============================================================
// 第 33 章 激光三角测量：线激光仿真 → 线提取（重心 vs 高斯拟合）
//          → 高度轮廓重建 → 扫描拼接距离图像 → 散斑/曝光权衡
// 几何约定：相机视图中激光线落在 BASEROW（高度 0），物体高度 h
// 使行位置向上偏移 offset = h * KPX（KPX = 0.8 px/mm）。
// ============================================================

static const int W = 640, H = 480;
static const double BASEROW = 360.0; // 高度 0 对应的激光行
static const double KPX = 0.8;       // 行偏移系数 px/mm（三角测量标定结果）
static const double XRES = 0.5;      // 横向分辨率 mm/px
static const double YSTEP = 0.5;     // 扫描步距 mm/线
static const int NSCAN = 200;        // 扫描线数
static const int VIEW_SCAN = 110;    // 单视图取第 110 条扫描线
static const double BG = 30.0;       // 背景灰度
static const double SIGMA = 2.0;     // 激光线高斯截面宽度 px
static const double AMP_NORMAL = 190.0; // 正常段幅值（峰值 30+190=220）
static const double AMP_SAT = 900.0;    // 饱和段幅值（峰值削顶到 255）
static const double AMP_DIM = 70.0;     // 暗激光幅值（峰值 100）
static const double SPECKLE = 0.15;     // 散斑乘性噪声比例
static const double SENSOR_NOISE = 2.0; // 传感器加性噪声 DN

// ---------- 目标几何：平输送带 + 三棱柱(50mm,扫描 60..159) + 半球凸包(30mm) ----------
static double heightAt(int x, int scan) {
    double h = 0.0;
    if (scan >= 60 && scan < 160 && x >= 150 && x <= 290) // 三棱柱，顶脊 x=220
        h = (x <= 220) ? 50.0 * (x - 150) / 70.0 : 50.0 * (290 - x) / 70.0;
    double dx = (x - 460) * XRES, dy = (scan - VIEW_SCAN) * YSTEP; // 半球，r=30mm
    double d2 = dx * dx + dy * dy;
    if (d2 < 900.0) h = std::max(h, std::sqrt(900.0 - d2));
    return h;
}
// 棱柱下坡面被自身顶脊遮挡激光（阴影缺口）
static bool isOccluded(int x, int scan) { return scan >= 60 && scan < 160 && x >= 252 && x <= 288; }
// 棱柱顶面镜面反射导致饱和（削顶）
static bool isSaturated(int x, int scan) { return scan >= 60 && scan < 160 && x >= 196 && x <= 244; }

// ---------- 渲染：单列激光截面（高斯 + 乘性散斑 + 加性噪声 + 8bit 削顶） ----------
static void renderColumn(int x, int scan, double amp, std::mt19937& rng, unsigned char* col) {
    std::normal_distribution<double> g01(0.0, 1.0);
    bool occ = isOccluded(x, scan);
    double a = isSaturated(x, scan) ? AMP_SAT : amp;
    double yc = BASEROW - heightAt(x, scan) * KPX;
    for (int r = 0; r < H; ++r) {
        double v = BG + SENSOR_NOISE * g01(rng);
        if (!occ) {
            double d = (r - yc) / SIGMA;
            double gs = a * std::exp(-0.5 * d * d);
            if (gs > 1e-4) gs *= (1.0 + SPECKLE * g01(rng)); // 散斑为乘性
            v += gs;
        }
        col[r] = (unsigned char)std::min(255.0, std::max(0.0, v + 0.5));
    }
}
static std::vector<unsigned char> renderImage(int scan, double amp, std::mt19937& rng) {
    std::vector<unsigned char> img(W * H);
    std::vector<unsigned char> col(H);
    for (int x = 0; x < W; ++x) {
        renderColumn(x, scan, amp, rng, col.data());
        for (int r = 0; r < H; ++r) img[r * W + x] = col[r];
    }
    return img;
}

// ---------- 线提取：单列重心(CoG) 与 高斯拟合(对 ln(I-b) 抛物线拟合，剔除饱和样本) ----------
struct Extraction { bool valid; double cog; double fit; bool fitOk; };
static Extraction extractColumn(const unsigned char* img, int x, int stride) {
    Extraction e; e.valid = false; e.cog = 0; e.fit = 0; e.fitOk = false;
    int rmax = 0, vmax = -1;
    for (int r = 0; r < H; ++r) { int v = img[r * stride + x]; if (v > vmax) { vmax = v; rmax = r; } }
    if (vmax < (int)BG + 40) return e; // 峰太弱：无激光（遮挡缺口）
    // 削顶时峰是平台：rmax 只是平台的第一行。c0 取平台中心，供"饱和感知"的拟合使用；
    // 而 CoG 故意保留以 rmax 为中心的窗口——这正是常见简单实现，也是削顶偏置的来源。
    double psum = 0; int pcnt = 0;
    for (int r = std::max(0, rmax - 8); r <= std::min(H - 1, rmax + 8); ++r)
        if (img[r * stride + x] >= vmax - 1) { psum += r; ++pcnt; }
    int c0 = (int)std::floor(psum / pcnt + 0.5);
    // 背景估计：峰两侧 10..15 行均值
    double bsum = 0; int bcnt = 0;
    for (int d = 10; d <= 15; ++d) {
        if (c0 - d >= 0) { bsum += img[(c0 - d) * stride + x]; ++bcnt; }
        if (c0 + d < H) { bsum += img[(c0 + d) * stride + x]; ++bcnt; }
    }
    double b = bcnt ? bsum / bcnt : BG;
    // (1) 重心法：以最大像素为中心的 ±6 行窗口内 (I-b) 加权（教科书式实现）
    double sw = 0, swr = 0;
    for (int r = std::max(0, rmax - 6); r <= std::min(H - 1, rmax + 6); ++r) {
        double w = (double)img[r * stride + x] - b;
        if (w > 0) { sw += w; swr += w * r; }
    }
    if (sw <= 0) return e;
    e.valid = true;
    e.cog = swr / sw;
    // (2) 高斯拟合：加权最小二乘拟合 ln(I-b) = A + B(r-c0) + C(r-c0)^2
    //     权重 w=(I-b)^2 补偿对数变换的噪声放大；剔除 I>=250 的饱和样本
    double s0 = 0, s1 = 0, s2 = 0, s3 = 0, s4 = 0, t0 = 0, t1 = 0, t2 = 0; int n = 0;
    for (int r = std::max(0, c0 - 9); r <= std::min(H - 1, c0 + 9); ++r) {
        double v = img[r * stride + x];
        if (v >= 250.0 || v - b < 4.0) continue;
        double z = std::log(v - b), rr = r - c0, wt = (v - b) * (v - b);
        s0 += wt; s1 += wt * rr; s2 += wt * rr * rr; s3 += wt * rr * rr * rr; s4 += wt * rr * rr * rr * rr;
        t0 += wt * z; t1 += wt * z * rr; t2 += wt * z * rr * rr; ++n;
    }
    if (n >= 5) {
        double m[9] = { s0, s1, s2, s1, s2, s3, s2, s3, s4 };
        auto det3 = [](const double* a) {
            return a[0] * (a[4] * a[8] - a[5] * a[7]) - a[1] * (a[3] * a[8] - a[5] * a[6])
                 + a[2] * (a[3] * a[7] - a[4] * a[6]);
        };
        double D = det3(m);
        if (std::fabs(D) > 1e-9) {
            double mB[9] = { s0, t0, s2, s1, t1, s3, s2, t2, s4 };
            double mC[9] = { s0, s1, t0, s1, s2, t1, s2, s3, t2 };
            double Bc = det3(mB) / D, Cc = det3(mC) / D;
            if (Cc < -1e-6) { e.fit = c0 - Bc / (2.0 * Cc); e.fitOk = true; }
        }
    }
    if (!e.fitOk) e.fit = e.cog; // 拟合失败回退重心
    return e;
}

// ---------- 图像/绘图工具 ----------
static bool saveGray(const unsigned char* buf, int w, int h, const char* name) {
    SciImage img((unsigned char*)buf, w, h, w, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\laser_triangulation\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); return false; }
    return true;
}
struct Canvas {
    int w, h; std::vector<unsigned char> buf; // BGR
    Canvas(int w_, int h_) : w(w_), h(h_), buf((size_t)w_ * h_ * 3, 255) {}
    void set(int x, int y, int b, int g, int r) {
        if (x < 0 || y < 0 || x >= w || y >= h) return;
        unsigned char* p = &buf[((size_t)y * w + x) * 3];
        p[0] = (unsigned char)b; p[1] = (unsigned char)g; p[2] = (unsigned char)r;
    }
    void vspan(int x, int y0, int y1, int b, int g, int r) {
        if (y0 > y1) std::swap(y0, y1);
        for (int y = y0; y <= y1; ++y) set(x, y, b, g, r);
    }
    void dot(int x, int y, int rad, int b, int g, int r) {
        for (int dy = -rad; dy <= rad; ++dy)
            for (int dx = -rad; dx <= rad; ++dx)
                if (dx * dx + dy * dy <= rad * rad) set(x + dx, y + dy, b, g, r);
    }
    bool save(const char* name) {
        SciImage img(buf.data(), w * 3, h, w, 3, SCI_IMAGE_8U);
        char path[512];
        std::snprintf(path, sizeof(path), "..\\..\\figures\\laser_triangulation\\%s.png", name);
        if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); return false; }
        return true;
    }
};
// 把折线 ys[x]（NaN 表示缺失）画到画布，纵坐标由 map 给出
template <typename F>
static void drawCurve(Canvas& c, const std::vector<double>& ys, F map, int b, int g, int r) {
    double prev = std::nan("");
    for (int x = 0; x < (int)ys.size(); ++x) {
        if (std::isnan(ys[x])) { prev = ys[x]; continue; }
        int y = map(ys[x]);
        if (!std::isnan(prev)) c.vspan(x, map(prev), y, b, g, r);
        else c.set(x, y, b, g, r);
        prev = ys[x];
    }
}

// ---------- SDK 探针（子进程模式）：尝试 SciSv3DLaserTriangle::FindLaserLine ----------
static int runSdkProbe() {
    std::mt19937 rng(42); // 与主进程同种子，图像逐字节相同
    std::vector<unsigned char> view = renderImage(VIEW_SCAN, AMP_NORMAL, rng);
    SciImage img(view.data(), W, H, W, 1, SCI_IMAGE_8U);
    SciROI roi;
    SciPoint tl(0, 0), br(W, H);
    roi.GenRect1(tl, br);
    SCIMV::SciSv3DLaserTriangle lt;
    SciPointArray pts; SciVarArray grays;
    long rc = lt.FindLaserLine(img, roi, 60, 20, 3, &pts, &grays);
    if (rc != 0) { std::printf("[SDK ] FindLaserLine rc=%ld（失败）\n", rc); return 0; }
    int len = pts.Length();
    double sErr = 0, sErrSat = 0; int nE = 0, nESat = 0, nGapHit = 0;
    for (int i = 0; i < len; ++i) {
        SciPoint p = pts[i];
        int cx = (int)std::floor(p.x + 0.5);
        if (cx < 0 || cx >= W) continue;
        if (isOccluded(cx, VIEW_SCAN)) { ++nGapHit; continue; }
        double gt = BASEROW - heightAt(cx, VIEW_SCAN) * KPX;
        double e = std::fabs(p.y - gt);
        if (isSaturated(cx, VIEW_SCAN)) { sErrSat += e; ++nESat; }
        else { sErr += e; ++nE; }
    }
    std::printf("[SDK ] FindLaserLine: %d 点", len);
    if (nE) std::printf(", 正常段平均|err|=%.4f px (%d 列)", sErr / nE, nE);
    if (nESat) std::printf(", 饱和段=%.4f px (%d 列)", sErrSat / nESat, nESat);
    std::printf(", 缺口内输出 %d 点\n", nGapHit);
    double q = 0;
    long rc2 = lt.AnalysisLaserline(pts, W, &q);
    if (rc2 == 0) std::printf("[SDK ] AnalysisLaserline 质量量化值=%.4f（越小越好）\n", q);
    else std::printf("[SDK ] AnalysisLaserline rc=%ld\n", rc2);
    return 0;
}

int main(int argc, char** argv) {
    std::setvbuf(stdout, NULL, _IONBF, 0); // 无缓冲：崩溃时不丢输出
    if (argc > 1 && std::strcmp(argv[1], "sdkprobe") == 0) return runSdkProbe();
    const char* exePath = argv[0];
    std::printf("=== CH33 激光三角测量 ===\n");
    const double NaN = std::nan("");

    // ---------- 1. 仿真线激光相机视图（单条扫描线 VIEW_SCAN） ----------
    std::mt19937 rngView(42);
    std::vector<unsigned char> view = renderImage(VIEW_SCAN, AMP_NORMAL, rngView);
    if (!saveGray(view.data(), W, H, "laser_view")) return 1;
    std::printf("[仿真] %dx%d 视图：基线行 %.0f, k=%.1f px/mm, 峰值 220/背景 30, sigma=%.0f px\n",
                W, H, BASEROW, KPX, SIGMA);
    std::printf("       饱和段 x=[196,244]（棱柱顶, 削顶 255），遮挡缺口 x=[252,288]\n");

    // ---------- 2. 线提取：逐列 CoG vs 高斯拟合，对照真值 ----------
    std::vector<Extraction> ext(W);
    std::vector<double> gtRow(W);
    for (int x = 0; x < W; ++x) {
        ext[x] = extractColumn(view.data(), x, W);
        gtRow[x] = BASEROW - heightAt(x, VIEW_SCAN) * KPX;
    }
    double sumCogN = 0, sumFitN = 0, maxCogN = 0, maxFitN = 0; int nN = 0;
    double sumCogS = 0, sumFitS = 0, biasCogS = 0, biasFitS = 0; int nS = 0;
    int gapDetected = 0, gapTrue = 0;
    for (int x = 0; x < W; ++x) {
        bool occ = isOccluded(x, VIEW_SCAN);
        if (occ) { ++gapTrue; if (!ext[x].valid) ++gapDetected; continue; }
        if (!ext[x].valid) continue;
        double ec = ext[x].cog - gtRow[x], ef = ext[x].fit - gtRow[x];
        if (isSaturated(x, VIEW_SCAN)) {
            sumCogS += std::fabs(ec); sumFitS += std::fabs(ef);
            biasCogS += ec; biasFitS += ef; ++nS;
        } else {
            sumCogN += std::fabs(ec); sumFitN += std::fabs(ef);
            maxCogN = std::max(maxCogN, std::fabs(ec));
            maxFitN = std::max(maxFitN, std::fabs(ef)); ++nN;
        }
    }
    std::printf("[提取] 正常段 %d 列: CoG 平均|err|=%.4f px (max %.3f), 拟合 平均|err|=%.4f px (max %.3f)\n",
                nN, sumCogN / nN, maxCogN, sumFitN / nN, maxFitN);
    std::printf("[提取] 饱和段 %d 列: CoG 平均|err|=%.4f px (偏置 %+.4f), 拟合 平均|err|=%.4f px (偏置 %+.4f)\n",
                nS, sumCogS / nS, biasCogS / nS, sumFitS / nS, biasFitS / nS);
    std::printf("       —— 削顶破坏峰形对称性信息，CoG 在饱和段误差放大 %.1f 倍；拟合剔除饱和样本后仍可恢复中心\n",
                (sumCogS / nS) / (sumCogN / nN));
    std::printf("[提取] 遮挡缺口: 真值 %d 列, 判为无激光 %d 列（诚实空洞）\n", gapTrue, gapDetected);

    // SDK 对照：SciSv3DLaserTriangle 在本机对任意输入均访问违例崩溃（含官方推荐参数、
    // 干净无噪图、各种 ROI/位深，FindLaserLine/AnalysisLaserline/ReconstructeImage 全部如此），
    // 属 SDK 模块缺陷。为不拖垮示例，将其放进子进程探针：若某版 SDK 修复，对照结果自动出现。
    {
        char cmd[600];
        std::snprintf(cmd, sizeof(cmd), "\"%s\" sdkprobe", exePath);
        int rc = std::system(cmd);
        if (rc != 0)
            std::printf("[SDK ] SciSv3DLaserTriangle 探针子进程异常退出 (0x%08X)——本机 SDK 缺陷，对照改用上面的手写提取\n",
                        (unsigned)rc);
    }

    // 截面对比图：正常列 x=100 vs 饱和列 x=220
    {
        Canvas c(640, 300);
        for (int gx = 0; gx < 640; ++gx) c.set(gx, 290 - 255, 200, 200, 200); // 255 削顶线
        int prevN = -1, prevS = -1;
        for (int rr = 300; rr < 380; ++rr) { // 行 300..379 放大 8 倍
            int gx = (rr - 300) * 8;
            int yN = 290 - view[rr * W + 100], yS = 290 - view[rr * W + 220];
            for (int k = 0; k < 8; ++k) {
                c.vspan(gx + k, (prevN >= 0 && k == 0) ? prevN : yN, yN, 230, 160, 60); // 蓝：正常高斯
                c.vspan(gx + k, (prevS >= 0 && k == 0) ? prevS : yS, yS, 50, 50, 230);  // 红：饱和削顶
            }
            prevN = yN; prevS = yS;
        }
        if (!c.save("cross_section")) return 1;
    }

    // 提取误差曲线图（CoG 红 / 拟合 蓝，底色标出饱和带与遮挡带）
    {
        Canvas c(W, 300);
        for (int x = 196; x <= 244; ++x) c.vspan(x, 0, 299, 200, 240, 255); // 饱和带淡黄
        for (int x = 252; x <= 288; ++x) c.vspan(x, 0, 299, 225, 225, 225); // 遮挡带淡灰
        for (int x = 0; x < W; ++x) c.set(x, 150, 150, 150, 150);           // 零误差线
        std::vector<double> ec(W, NaN), ef(W, NaN);
        for (int x = 0; x < W; ++x)
            if (ext[x].valid) { ec[x] = ext[x].cog - gtRow[x]; ef[x] = ext[x].fit - gtRow[x]; }
        auto mapErr = [](double e) { return std::min(295, std::max(4, (int)(150 - e * 250 + 0.5))); };
        drawCurve(c, ec, mapErr, 50, 50, 230);
        drawCurve(c, ef, mapErr, 230, 160, 60);
        if (!c.save("extraction_error")) return 1;
    }

    // ---------- 3. 高度轮廓重建：h = (BASEROW - row) / k ----------
    std::vector<double> hFit(W, NaN), hCog(W, NaN);
    for (int x = 0; x < W; ++x)
        if (ext[x].valid) {
            hFit[x] = (BASEROW - ext[x].fit) / KPX;
            hCog[x] = (BASEROW - ext[x].cog) / KPX;
        }
    std::printf("[轮廓] 棱柱顶(x=220, GT 50.000mm): 拟合 %.3f mm (err %+.3f), CoG %.3f mm (err %+.3f)\n",
                hFit[220], hFit[220] - 50.0, hCog[220], hCog[220] - 50.0);
    std::printf("[轮廓] 凸包顶(x=460, GT 30.000mm): 拟合 %.3f mm (err %+.3f), CoG %.3f mm (err %+.3f)\n",
                hFit[460], hFit[460] - 30.0, hCog[460], hCog[460] - 30.0);
    std::printf("[轮廓] 缺口 x=[252,288] 输出缺失数据（不插值、不编造）\n");
    {
        Canvas c(W, 360);
        for (int x = 252; x <= 288; ++x) c.vspan(x, 0, 359, 230, 230, 230); // 缺口带
        for (int x = 0; x < W; ++x) c.set(x, 340, 180, 180, 180);           // h=0 基线
        auto mapH = [](double h) { return std::min(355, std::max(4, (int)(340 - h * 5.0 + 0.5))); };
        std::vector<double> gtH(W);
        for (int x = 0; x < W; ++x) gtH[x] = heightAt(x, VIEW_SCAN);
        // GT：浅灰粗线
        for (int x = 0; x < W; ++x) {
            int y = mapH(gtH[x]);
            c.vspan(x, y - 1, y + 1, 190, 190, 190);
        }
        // 提取轮廓：黑点（缺口处自然留洞）
        for (int x = 0; x < W; ++x)
            if (!std::isnan(hFit[x])) c.dot(x, mapH(hFit[x]), 1, 30, 30, 30);
        if (!c.save("profile")) return 1;
    }

    // ---------- 4. 扫描仿真：200 条扫描线拼接距离图像（通向第 IX 部分点云） ----------
    std::vector<double> range((size_t)NSCAN * W, NaN);
    {
        std::vector<unsigned char> col(H);
        for (int s = 0; s < NSCAN; ++s) {
            std::mt19937 rng(1000 + s);
            for (int x = 0; x < W; ++x) {
                renderColumn(x, s, AMP_NORMAL, rng, col.data());
                Extraction e = extractColumn(col.data(), 0, 1);
                if (e.valid) range[(size_t)s * W + x] = (BASEROW - e.fit) / KPX;
            }
        }
        int invalid = 0; double hmax = 0;
        std::vector<unsigned char> gray((size_t)NSCAN * W);
        for (size_t i = 0; i < range.size(); ++i) {
            if (std::isnan(range[i])) { gray[i] = 0; ++invalid; }
            else {
                double h = std::max(0.0, range[i]); hmax = std::max(hmax, h);
                gray[i] = (unsigned char)std::min(255.0, 40.0 + h / 50.0 * 215.0);
            }
        }
        if (!saveGray(gray.data(), W, NSCAN, "range_image")) return 1;
        std::printf("[扫描] %d 线 x %d 列距离图像: 高度峰值 %.3f mm, 无效像素 %d (遮挡阴影)\n",
                    NSCAN, W, hmax, invalid);
        // 用 SDK 的 SciRangeImage 承载同一份数据（第 IX 部分 3D 数据类型的桥）
        std::vector<unsigned short> u16((size_t)NSCAN * W, 0);
        for (size_t i = 0; i < range.size(); ++i)
            if (!std::isnan(range[i])) u16[i] = (unsigned short)(std::max(0.0, range[i]) * 100.0 + 1.5);
        SciRangeImage ri(u16.data(), W, NSCAN, W * (int)sizeof(unsigned short), SCI_DATA_USHORT,
                         1.0, 5002.0, /*resZ*/0.01, /*offZ*/-0.01, /*resX*/XRES, 0.0, /*resY*/YSTEP, 0.0);
        double v = ri.GetValue(100, 220); // 棱柱顶（扫描 100, 列 220），GetValue 返回原始计数
        std::printf("[扫描] SciRangeImage: %dx%d, resZ=%.2f mm, GetValue(100,220)=%.0f -> %.3f mm (GT 50)\n",
                    ri.Width(), ri.Height(), ri.ResolutionZ(), v, v * ri.ResolutionZ() + ri.OffsetZ());
        if (ri.Save("out\\range_image_sci.png"))
            std::printf("[扫描] SciRangeImage 已存 16bit PNG: out\\range_image_sci.png\n");
        else
            std::printf("[扫描] SciRangeImage Save 失败（不影响结果）\n");
    }

    // ---------- 5. 散斑/曝光权衡：平坦区 50 次重复提取的标准差 ----------
    {
        const int X0 = 20, X1 = 119, NX = X1 - X0 + 1, REP = 50;
        double stdOut[2][2]; // [amp][method] method 0=CoG 1=fit
        double amps[2] = { AMP_NORMAL, AMP_DIM };
        for (int a = 0; a < 2; ++a) {
            std::vector<double> cog((size_t)REP * NX), fit((size_t)REP * NX);
            std::vector<unsigned char> col(H);
            for (int rep = 0; rep < REP; ++rep) {
                std::mt19937 rng(20000 + a * 10000 + rep);
                for (int x = X0; x <= X1; ++x) {
                    renderColumn(x, 0, amps[a], rng, col.data()); // 扫描 0：纯平坦区
                    Extraction e = extractColumn(col.data(), 0, 1);
                    cog[(size_t)rep * NX + (x - X0)] = e.valid ? e.cog : NaN;
                    fit[(size_t)rep * NX + (x - X0)] = e.valid ? e.fit : NaN;
                }
            }
            for (int m = 0; m < 2; ++m) {
                const std::vector<double>& v = m ? fit : cog;
                double accum = 0; int ncol = 0;
                for (int x = 0; x < NX; ++x) {
                    double mu = 0; int n = 0;
                    for (int rep = 0; rep < REP; ++rep) {
                        double p = v[(size_t)rep * NX + x];
                        if (!std::isnan(p)) { mu += p; ++n; }
                    }
                    if (n < 2) continue;
                    mu /= n;
                    double s2 = 0;
                    for (int rep = 0; rep < REP; ++rep) {
                        double p = v[(size_t)rep * NX + x];
                        if (!std::isnan(p)) s2 += (p - mu) * (p - mu);
                    }
                    accum += std::sqrt(s2 / (n - 1)); ++ncol;
                }
                stdOut[a][m] = accum / ncol;
            }
        }
        std::printf("[重复] 平坦区 %d 列 x %d 次, 提取位置标准差:\n", NX, REP);
        std::printf("       峰值 220: CoG %.4f px (%.4f mm), 拟合 %.4f px (%.4f mm)\n",
                    stdOut[0][0], stdOut[0][0] / KPX, stdOut[0][1], stdOut[0][1] / KPX);
        std::printf("       峰值 100: CoG %.4f px (%.4f mm), 拟合 %.4f px (%.4f mm)\n",
                    stdOut[1][0], stdOut[1][0] / KPX, stdOut[1][1], stdOut[1][1] / KPX);
        std::printf("       —— 曝光不足时信噪比下降, 重复精度变差; 但过曝(削顶)又引入系统偏置: 曝光需折中\n");
    }

    std::printf("CH33 EXAMPLE OK\n");
    return 0;
}
