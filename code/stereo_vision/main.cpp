#pragma warning(disable : 4828) // SDK 头文件为 GBK 编码，屏蔽 /utf-8 下的字符集警告
#include "SciData.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <random>
#include <vector>

// ============================================================================
// 第 31 章 双目立体视觉：校正立体对合成 + 块匹配 + 一致性校验 + 亚像素 + 深度
// SDK 仅用于图像读写（SciImage::SaveImage）；立体匹配为自包含实现。
// ============================================================================

static const int W = 640, H = 480;
static const double F = 600.0;        // 焦距（像素）
static const double CX = 320.0, CY = 240.0;
static const double BASE = 60.0;      // 基线（mm）
static const double FB = F * BASE;    // 36000 mm·px
static const int D0 = 30, D1 = 56;    // 视差搜索范围（真值约 36~51.4px）
static const int ND = D1 - D0 + 1;
static const int BIG = 1 << 28;       // 代价哨兵（窗口越界）

// ---------- 场景定义（世界坐标，左相机光心为原点，右相机在 +X 方向 60mm） ----------
// 物体 0：背景平面 Z=1000mm
// 物体 1：抬升方盒（前表面 Z=800mm，世界矩形 X∈[-220,-40], Y∈[-150,30]，高 200mm）
// 物体 2：斜坡平面 Z = 1000 - 1.2(X-80)，X∈[80,330]（Z 从 1000 到 700mm）
// 物体 3：球冠（球心 (-140,170,870)，半径 120mm，最近点 Z=750mm）
// 无纹理区：背景平面上世界矩形 X∈[230,380], Y∈[180,330]（均匀灰，设计的失效区）
static const double BOX_Z = 800.0;
static const double BOX_X0 = -220.0, BOX_X1 = -40.0, BOX_Y0 = -150.0, BOX_Y1 = 30.0;
static const double RAMP_X0 = 80.0, RAMP_X1 = 330.0, RAMP_Y0 = -180.0, RAMP_Y1 = 40.0;
static const double SPH_CX = -140.0, SPH_CY = 170.0, SPH_CZ = 870.0, SPH_R = 120.0;
static const double FLAT_X0 = 230.0, FLAT_X1 = 380.0, FLAT_Y0 = 180.0, FLAT_Y1 = 330.0;

// ---------- 程序化纹理：基于世界坐标的两倍频值噪声（视点无关 = 朗伯面假设） ----------
static double hash01(int ix, int iy, int obj) {
    unsigned h = (unsigned)(ix * 374761393) ^ (unsigned)(iy * 668265263)
               ^ (unsigned)(obj * 974593u + 0x9E3779B9u);
    h ^= h >> 13; h *= 1274126177u; h ^= h >> 16;
    return (h & 0xFFFFFF) / (double)0x1000000;
}
static double valueNoise(double x, double y, int obj) {
    int ix = (int)std::floor(x), iy = (int)std::floor(y);
    double fx = x - ix, fy = y - iy;
    fx = fx * fx * (3 - 2 * fx); fy = fy * fy * (3 - 2 * fy); // smoothstep
    double v00 = hash01(ix, iy, obj),     v01 = hash01(ix + 1, iy, obj);
    double v10 = hash01(ix, iy + 1, obj), v11 = hash01(ix + 1, iy + 1, obj);
    return (v00 * (1 - fx) + v01 * fx) * (1 - fy) + (v10 * (1 - fx) + v11 * fx) * fy;
}
// 表面点 (X,Y)（mm）-> 灰度。粗倍频 6mm + 细倍频 2.5mm（Z=1000 处约 3.6px/1.5px）
static double surfaceTex(int obj, double X, double Y) {
    if (obj == 0 && X >= FLAT_X0 && X <= FLAT_X1 && Y >= FLAT_Y0 && Y <= FLAT_Y1)
        return 140.0; // 无纹理区：均匀灰
    double t = 0.65 * valueNoise(X / 6.0, Y / 6.0, obj)
             + 0.35 * valueNoise(X / 2.5, Y / 2.5, obj + 100);
    static const double offset[4] = { 0.0, 25.0, -15.0, 12.0 };
    double v = 70.0 + 125.0 * t + offset[obj];
    return v < 0 ? 0 : (v > 255 ? 255 : v);
}

// ---------- 光线投射：相机位于 (camX,0,0)，像素射线方向 (xn,yn,1) ----------
struct Hit { double Z, X, Y; int obj; };
static Hit castRay(double camX, double xn, double yn) {
    Hit h; h.Z = 1000.0; h.X = xn * 1000.0 + camX; h.Y = yn * 1000.0; h.obj = 0;
    // 方盒前表面（平行于像面的矩形，Z=800）
    {
        double X = xn * BOX_Z + camX, Y = yn * BOX_Z;
        if (X >= BOX_X0 && X <= BOX_X1 && Y >= BOX_Y0 && Y <= BOX_Y1 && BOX_Z < h.Z) {
            h.Z = BOX_Z; h.X = X; h.Y = Y; h.obj = 1;
        }
    }
    // 斜坡平面：Z = 1000 - 1.2(X-80)，X = xn·Z + camX
    {
        double denom = 1.0 + 1.2 * xn;
        if (std::fabs(denom) > 1e-9) {
            double Z = (1096.0 - 1.2 * camX) / denom;
            double X = xn * Z + camX, Y = yn * Z;
            if (Z > 0 && X >= RAMP_X0 && X <= RAMP_X1 && Y >= RAMP_Y0 && Y <= RAMP_Y1
                && Z < h.Z) { h.Z = Z; h.X = X; h.Y = Y; h.obj = 2; }
        }
    }
    // 球冠：|o + t·dir - C|^2 = R^2，取近交点（dir.z=1 故 Z=t）
    {
        double ocx = SPH_CX - camX, ocy = SPH_CY, ocz = SPH_CZ;
        double a = xn * xn + yn * yn + 1.0;
        double b = -2.0 * (xn * ocx + yn * ocy + ocz);
        double c = ocx * ocx + ocy * ocy + ocz * ocz - SPH_R * SPH_R;
        double disc = b * b - 4 * a * c;
        if (disc > 0) {
            double t = (-b - std::sqrt(disc)) / (2 * a);
            if (t > 0 && t < h.Z) {
                h.Z = t; h.X = xn * t + camX; h.Y = yn * t; h.obj = 3;
            }
        }
    }
    return h;
}

// 渲染一个视图（2x2 超采样抗锯齿 + sigma=1 像素噪声）；gtZ 非空时记录中心射线深度
static std::vector<unsigned char> renderView(double camX, unsigned rngSeed,
                                             std::vector<double>* gtZ) {
    std::vector<unsigned char> img(W * H);
    std::mt19937 rng(rngSeed);
    std::normal_distribution<double> noise(0.0, 2.5);
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
            double acc = 0;
            for (int sy = 0; sy < 2; ++sy)
                for (int sx = 0; sx < 2; ++sx) {
                    double u = x + (sx ? 0.25 : -0.25), v = y + (sy ? 0.25 : -0.25);
                    Hit hit = castRay(camX, (u - CX) / F, (v - CY) / F);
                    acc += surfaceTex(hit.obj, hit.X, hit.Y);
                }
            double g = acc / 4.0 + noise(rng);
            img[y * W + x] = (unsigned char)(g < 0 ? 0 : (g > 255 ? 255 : g + 0.5));
            if (gtZ) {
                Hit hc = castRay(camX, (x - CX) / F, (y - CY) / F);
                (*gtZ)[y * W + x] = hc.Z;
            }
        }
    return img;
}

// ---------- 图像保存（SDK 图像 IO） ----------
static bool saveImg(std::vector<unsigned char>& buf, const char* name) {
    SciImage img(buf.data(), W, H, W, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\stereo_vision\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); return false; }
    return true;
}
// 视差图归一化保存：d∈[D0,D1] -> [40,255]，无效像素 = 0（黑）
static bool saveDisp(const std::vector<float>& d, const std::vector<unsigned char>& valid,
                     const char* name) {
    std::vector<unsigned char> buf(W * H, 0);
    for (int i = 0; i < W * H; ++i) {
        if (!valid[i]) continue;
        double g = 40.0 + (d[i] - D0) / (double)(D1 - D0) * 215.0;
        buf[i] = (unsigned char)(g < 0 ? 0 : (g > 255 ? 255 : g + 0.5));
    }
    return saveImg(buf, name);
}

// ---------- 块匹配：SAD + 积分图盒滤波，返回整数/亚像素视差与有效掩码 ----------
struct DispMap {
    std::vector<int> id;          // 整数视差
    std::vector<float> d;         // 亚像素视差（抛物线拟合）
    std::vector<unsigned char> valid;
};
// leftRef=true：参考左图，在右图 x-d 处匹配；false：参考右图，在左图 x+d 处匹配
static DispMap blockMatch(const std::vector<unsigned char>& ref,
                          const std::vector<unsigned char>& tgt,
                          bool leftRef, int win) {
    const int h = win / 2;
    DispMap m;
    m.id.assign(W * H, 0);
    m.d.assign(W * H, 0.0f);
    m.valid.assign(W * H, 0);
    std::vector<int> cost((size_t)ND * W * H, BIG);
    std::vector<int> ad(W * H);
    std::vector<long long> integ((size_t)(W + 1) * (H + 1));
    for (int di = 0; di < ND; ++di) {
        int d = D0 + di, off = leftRef ? -d : d;
        for (int y = 0; y < H; ++y)
            for (int x = 0; x < W; ++x) {
                int xt = x + off;
                if (xt < 0) xt = 0; else if (xt >= W) xt = W - 1; // 钳位区不会被有效窗口用到
                ad[y * W + x] = std::abs((int)ref[y * W + x] - (int)tgt[y * W + xt]);
            }
        for (int y = 0; y <= H; ++y) integ[(size_t)y * (W + 1)] = 0;
        for (int x = 0; x <= W; ++x) integ[x] = 0;
        for (int y = 1; y <= H; ++y)
            for (int x = 1; x <= W; ++x)
                integ[(size_t)y * (W + 1) + x] = ad[(y - 1) * W + (x - 1)]
                    + integ[(size_t)(y - 1) * (W + 1) + x]
                    + integ[(size_t)y * (W + 1) + x - 1]
                    - integ[(size_t)(y - 1) * (W + 1) + x - 1];
        int xlo = std::max(h, h - off), xhi = std::min(W - 1 - h, W - 1 - h - off);
        for (int y = h; y < H - h; ++y)
            for (int x = xlo; x <= xhi; ++x) {
                long long s = integ[(size_t)(y + h + 1) * (W + 1) + x + h + 1]
                            - integ[(size_t)(y - h) * (W + 1) + x + h + 1]
                            - integ[(size_t)(y + h + 1) * (W + 1) + x - h]
                            + integ[(size_t)(y - h) * (W + 1) + x - h];
                cost[((size_t)di * H + y) * W + x] = (int)s;
            }
    }
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
            int best = BIG, bi = -1;
            for (int di = 0; di < ND; ++di) {
                int c = cost[((size_t)di * H + y) * W + x];
                if (c < best) { best = c; bi = di; }
            }
            if (bi < 0 || best >= BIG) continue;
            int i = y * W + x;
            m.id[i] = D0 + bi;
            m.d[i] = (float)(D0 + bi);
            m.valid[i] = 1;
            if (bi > 0 && bi < ND - 1) { // 亚像素：对代价曲线极小值抛物线拟合
                double cm = cost[((size_t)(bi - 1) * H + y) * W + x];
                double cp = cost[((size_t)(bi + 1) * H + y) * W + x];
                if (cm < BIG && cp < BIG) {
                    double denom = cm - 2.0 * best + cp;
                    if (denom > 1e-9) {
                        double offd = 0.5 * (cm - cp) / denom;
                        if (offd > 0.5) offd = 0.5; else if (offd < -0.5) offd = -0.5;
                        m.d[i] = (float)(D0 + bi + offd);
                    }
                }
            }
        }
    return m;
}

// ---------- 误差统计 ----------
struct Stats { double mae, badPct, validPct; long long n; };
static Stats evalDisp(const std::vector<float>& d, const std::vector<unsigned char>& valid,
                      const std::vector<float>& gt, const std::vector<unsigned char>* region,
                      const std::vector<unsigned char>* exclude) {
    Stats s = { 0, 0, 0, 0 };
    long long total = 0, bad = 0;
    double sum = 0;
    for (int i = 0; i < W * H; ++i) {
        if (region && !(*region)[i]) continue;
        if (exclude && (*exclude)[i]) continue;
        ++total;
        if (!valid[i]) continue;
        double e = std::fabs((double)d[i] - gt[i]);
        sum += e;
        if (e > 1.0) ++bad;
        ++s.n;
    }
    s.mae = s.n ? sum / s.n : 0;
    s.badPct = s.n ? 100.0 * bad / s.n : 0;
    s.validPct = total ? 100.0 * s.n / total : 0;
    return s;
}
static std::vector<unsigned char> rectMask(int x0, int y0, int x1, int y1) {
    std::vector<unsigned char> m(W * H, 0);
    for (int y = y0; y <= y1; ++y)
        for (int x = x0; x <= x1; ++x) m[y * W + x] = 1;
    return m;
}
static double medianOf(std::vector<double>& v) {
    if (v.empty()) return 0;
    std::sort(v.begin(), v.end());
    return v[v.size() / 2];
}
// 沿 y 行测量视差边缘位置：在 [xa,xb] 内找首个跨过中值 mid 的 x（rising=由低到高）
static int edgePos(const std::vector<float>& d, const std::vector<unsigned char>& valid,
                   int y, int xa, int xb, double mid, bool rising) {
    for (int x = xa; x <= xb; ++x) {
        int i = y * W + x;
        if (!valid[i]) continue;
        if (rising ? (d[i] > mid) : (d[i] < mid)) return x;
    }
    return -1;
}

int main() {
    std::printf("=== 第 31 章 双目立体视觉：f=%.0fpx B=%.0fmm fB=%.0f 搜索范围 [%d,%d]px ===\n",
                F, BASE, FB, D0, D1);

    // ============ 1. 合成校正立体对（光线投射，逐视图正确处理遮挡） ============
    std::vector<double> gtZ(W * H);
    auto left = renderView(0.0, 11, &gtZ);     // 左相机在原点
    auto right = renderView(BASE, 22, NULL);   // 右相机在 +X 60mm（内容左移）
    if (!saveImg(left, "left") || !saveImg(right, "right")) return 2;

    std::vector<float> gtD(W * H);
    for (int i = 0; i < W * H; ++i) gtD[i] = (float)(FB / gtZ[i]);
    std::vector<unsigned char> allValid(W * H, 1);
    if (!saveDisp(gtD, allValid, "gt_disparity")) return 2;

    // 真值遮挡掩码：像素 x 被遮挡 <=> 存在 x2>x 使 x2-d(x2) <= x-d(x)（逐行从右向左扫）
    std::vector<unsigned char> gtOcc(W * H, 0);
    for (int y = 0; y < H; ++y) {
        double minXr = 1e9;
        for (int x = W - 1; x >= 0; --x) {
            double xr = x - gtD[y * W + x];
            if (xr >= minXr) gtOcc[y * W + x] = 1;
            else minXr = xr;
        }
    }
    long long occN = 0;
    for (int i = 0; i < W * H; ++i) occN += gtOcc[i];
    std::printf("[场景] 真值视差范围 36.0~51.4px；遮挡像素 %.2f%%（近物左缘的背景带）\n",
                100.0 * occN / (W * H));

    // 各区域掩码（用于分区统计）
    auto boxMask = rectMask(175, 145, 265, 240);   // 方盒内部（避开边缘）
    auto rampMask = rectMask(380, 140, 595, 255);  // 斜坡内部（真值为分数视差）
    auto flatMask = rectMask(463, 353, 543, 433);  // 无纹理区内部
    auto bgMask = rectMask(60, 300, 120, 420);     // 纯背景采样区
    // 方盒边缘环带（边界 [155,290]x[127,262] 两侧各 12px）：观察大窗的前景增胖
    std::vector<unsigned char> edgeRing(W * H, 0);
    {
        auto outer = rectMask(143, 115, 302, 274), inner = rectMask(167, 139, 278, 250);
        for (int i = 0; i < W * H; ++i) edgeRing[i] = outer[i] && !inner[i];
    }

    // ============ 2. 块匹配（SAD，窗口 11x11）+ 误差统计 ============
    auto bm11 = blockMatch(left, right, true, 11);
    std::vector<float> raw11(W * H);
    for (int i = 0; i < W * H; ++i) raw11[i] = (float)bm11.id[i];
    if (!saveDisp(raw11, bm11.valid, "disp_raw")) return 2;

    Stats sRawAll = evalDisp(raw11, bm11.valid, gtD, NULL, NULL);
    Stats sRawNoc = evalDisp(raw11, bm11.valid, gtD, NULL, &gtOcc);
    std::printf("[匹配] 11x11 SAD 原始视差: 有效 %.1f%%  全图 MAE=%.3fpx 坏点(>1px)=%.2f%%"
                "  非遮挡 MAE=%.3fpx 坏点=%.2f%%\n",
                sRawAll.validPct, sRawAll.mae, sRawAll.badPct, sRawNoc.mae, sRawNoc.badPct);

    // ============ 3. 左右一致性校验（遮挡 + 无纹理失效区被标记无效） ============
    auto bmR = blockMatch(right, left, false, 11);
    std::vector<unsigned char> lrValid(W * H, 0);
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
            int i = y * W + x;
            if (!bm11.valid[i]) continue;
            int xr = x - (int)std::lround(bm11.d[i]);
            if (xr < 0 || xr >= W || !bmR.valid[y * W + xr]) continue;
            if (std::fabs((double)bm11.d[i] - bmR.d[y * W + xr]) <= 1.0) lrValid[i] = 1;
        }
    if (!saveDisp(bm11.d, lrValid, "disp_checked")) return 2;

    Stats sChkAll = evalDisp(bm11.d, lrValid, gtD, NULL, NULL);
    Stats sChkNoc = evalDisp(bm11.d, lrValid, gtD, NULL, &gtOcc);
    Stats sFlatRaw = evalDisp(raw11, bm11.valid, gtD, &flatMask, NULL);
    Stats sFlatChk = evalDisp(bm11.d, lrValid, gtD, &flatMask, NULL);
    std::printf("[校验] 左右一致性(|dL-dR|<=1): 全图有效率 %.1f%% -> 保留像素 MAE=%.3fpx"
                " 坏点=%.2f%%（非遮挡 MAE=%.3fpx）\n",
                sChkAll.validPct, sChkAll.mae, sChkAll.badPct, sChkNoc.mae);
    std::printf("[校验] 无纹理区: 校验前有效 %.1f%%（但坏点 %.2f%%，全是噪声解）"
                " -> 校验后存活 %.1f%%，且存活者中坏点仍达 %.2f%%（无纹理 = 无立体）\n",
                sFlatRaw.validPct, sFlatRaw.badPct, sFlatChk.validPct, sFlatChk.badPct);

    // ============ 4. 亚像素 vs 整数量化：误差直方图对比 ============
    Stats sSubAll = evalDisp(bm11.d, bm11.valid, gtD, NULL, NULL);
    Stats sSubNoc = evalDisp(bm11.d, bm11.valid, gtD, NULL, &gtOcc);
    Stats sRampRaw = evalDisp(raw11, bm11.valid, gtD, &rampMask, NULL);
    Stats sRampSub = evalDisp(bm11.d, bm11.valid, gtD, &rampMask, NULL);
    std::printf("[亚像素] 全图 MAE: 整数 %.3fpx -> 抛物线拟合 %.3fpx（非遮挡 %.3f -> %.3f）\n",
                sRawAll.mae, sSubAll.mae, sRawNoc.mae, sSubNoc.mae);
    std::printf("[亚像素] 斜坡区(真值为分数视差) MAE: 整数 %.3fpx -> 亚像素 %.3fpx\n",
                sRampRaw.mae, sRampSub.mae);
    {
        const double bins[5] = { 0.125, 0.25, 0.5, 1.0, 1e9 };
        long long hRaw[5] = { 0 }, hSub[5] = { 0 };
        long long n = 0;
        for (int i = 0; i < W * H; ++i) {
            if (!bm11.valid[i] || gtOcc[i]) continue;
            ++n;
            double er = std::fabs(raw11[i] - gtD[i]), es = std::fabs((double)bm11.d[i] - gtD[i]);
            for (int b = 0; b < 5; ++b) if (er <= bins[b]) { ++hRaw[b]; break; }
            for (int b = 0; b < 5; ++b) if (es <= bins[b]) { ++hSub[b]; break; }
        }
        std::printf("[直方图] 非遮挡误差分布 |err| (<=0.125 / <=0.25 / <=0.5 / <=1 / >1):\n");
        std::printf("  整数:   %5.1f%% %5.1f%% %5.1f%% %5.1f%% %5.1f%%\n",
                    100.0 * hRaw[0] / n, 100.0 * hRaw[1] / n, 100.0 * hRaw[2] / n,
                    100.0 * hRaw[3] / n, 100.0 * hRaw[4] / n);
        std::printf("  亚像素: %5.1f%% %5.1f%% %5.1f%% %5.1f%% %5.1f%%\n",
                    100.0 * hSub[0] / n, 100.0 * hSub[1] / n, 100.0 * hSub[2] / n,
                    100.0 * hSub[3] / n, 100.0 * hSub[4] / n);
    }

    // ============ 5. 深度转换 Z = fB/d 与深度分辨率 ============
    {
        std::vector<unsigned char> depthImg(W * H, 0);
        std::vector<double> zBox, zBg;
        for (int i = 0; i < W * H; ++i) {
            if (!lrValid[i] || bm11.d[i] <= 0) continue;
            double Z = FB / bm11.d[i];
            double g = 255.0 - (Z - 650.0) / (1050.0 - 650.0) * 215.0; // 近亮远暗
            depthImg[i] = (unsigned char)(g < 1 ? 1 : (g > 255 ? 255 : g + 0.5));
            if (boxMask[i]) zBox.push_back(Z);
            if (bgMask[i]) zBg.push_back(Z);
        }
        if (!saveImg(depthImg, "depth")) return 2;
        double zBoxMed = medianOf(zBox), zBgMed = medianOf(zBg);
        std::printf("[深度] 背景中位深度 %.1fmm（真值 1000）、方盒面 %.1fmm（真值 800）"
                    " -> 重建盒高 %.1fmm（真值 200）\n",
                    zBgMed, zBoxMed, zBgMed - zBoxMed);
        double dz1000 = 1000.0 * 1000.0 / FB;
        std::printf("[深度] 深度分辨率 dZ=Z^2/(fB): Z=1000mm 处每 1px 视差 = %.1fmm；"
                    "0.1px 亚像素 -> %.2fmm（x10 提升）\n", dz1000, dz1000 * 0.1);
        std::printf("[深度] 对照: Z=800mm 处 %.1fmm/px, Z=700mm 处 %.1fmm/px"
                    "（深度分辨率随 Z^2 恶化）\n",
                    800.0 * 800.0 / FB, 700.0 * 700.0 / FB);
    }

    // ============ 6. 窗口尺寸权衡：5x5 vs 11x11 vs 21x21 ============
    auto bm5 = blockMatch(left, right, true, 5);
    auto bm21 = blockMatch(left, right, true, 21);
    if (!saveDisp(bm5.d, bm5.valid, "disp_win5")) return 2;
    if (!saveDisp(bm21.d, bm21.valid, "disp_win21")) return 2;

    std::printf("[窗口] 误差统计表（非遮挡区域，亚像素视差）:\n");
    std::printf("  %-6s %10s %10s %12s %12s %12s\n",
                "窗口", "MAE(px)", "坏点%", "边缘环坏点%", "斜坡MAE", "无纹理坏点%");
    const DispMap* maps[3] = { &bm5, &bm11, &bm21 };
    const int wins[3] = { 5, 11, 21 };
    for (int k = 0; k < 3; ++k) {
        Stats sn = evalDisp(maps[k]->d, maps[k]->valid, gtD, NULL, &gtOcc);
        Stats se = evalDisp(maps[k]->d, maps[k]->valid, gtD, &edgeRing, &gtOcc);
        Stats sr = evalDisp(maps[k]->d, maps[k]->valid, gtD, &rampMask, NULL);
        Stats sf = evalDisp(maps[k]->d, maps[k]->valid, gtD, &flatMask, NULL);
        std::printf("  %-6d %10.3f %10.2f %12.2f %12.3f %12.2f\n",
                    wins[k], sn.mae, sn.badPct, se.badPct, sr.mae, sf.badPct);
    }
    // 方盒左/右边缘的实测位置（行 y=195；左缘真值 x=155 带 9px 遮挡带，右缘真值 x=290 无遮挡）
    std::printf("[窗口] 方盒边缘定位（行 y=195，视差中值 40.5 交叉点）:\n");
    std::printf("  %-6s %16s %16s\n", "窗口", "左缘(真值155)", "右缘(真值290)");
    for (int k = 0; k < 3; ++k) {
        int eL = edgePos(maps[k]->d, maps[k]->valid, 195, 130, 180, 40.5, true);
        int eR = edgePos(maps[k]->d, maps[k]->valid, 195, 265, 315, 40.5, false);
        std::printf("  %-6d %12d px %12d px\n", wins[k], eL, eR);
    }
    std::printf("  （小窗噪声多、边缘准；大窗平滑但前景增胖 ~ 半窗宽 + 遮挡带）\n");

    std::printf("CH31 EXAMPLE OK\n");
    return 0;
}
