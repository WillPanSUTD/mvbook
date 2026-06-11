#pragma warning(disable : 4828) // SDK 头文件为 GBK 编码，屏蔽 /utf-8 下的字符集警告
#include "SciData.h"
#include "Sci3DData.h"
#ifndef DLL_EXPORTS
#define DLL_EXPORTS // SciSv3DFocus.h：定义后取 dllimport 路径
#endif
#include "SciSv3DFocus.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <vector>

// ============================================================
// 第 36 章 共聚焦成像与聚焦法测高：聚焦变化法（shape-from-focus）
//   1. 合成纹理化阶梯面焦点栈（21 个 z 切片，离焦 → 空变高斯模糊）
//   2. 逐像素聚焦度曲线（9x9 改进拉普拉斯 SML）→ 峰值切片 → 粗高度
//   3. 抛物线亚像素插值 → 连续高度；量化 10μm → 亚微米
//   4. SDK 对照：SciSv3DFocus（子进程探针）
//   5. 纹理依赖：纹理贫乏补丁 → 曲线平坦 → 置信度掩膜
//   6. 聚焦曲线解释图（清晰像素 sharp peak vs 贫纹理像素 flat）
// 范围说明：本例演示聚焦"变化"测高；真正的共聚焦针孔光学（点扫描 +
//   共轭针孔层切）属物理范畴，由章节正文以文字阐述——此处不作仿真。
// ============================================================

static const int    W = 360, H = 240;
static const int    NZ = 21;            // z 切片数
static const double ZSTEP = 10.0;       // 切片间距 μm
// 工作台原点偏置：切片位置 z_k = k*ZSTEP + ZBASE。取 -7μm（非 10 整数倍）使
// 各特征高度不与切片对齐——平坦带也产生真实的 10μm 量化残差（凸显亚像素增益），
// 且最低带(h=0)的聚焦峰落在 slice1 而非边界 slice0（真正的内部测量）。
static const double  ZBASE = -7.0;
static double zAt(int k) { return k * ZSTEP + ZBASE; }
static const double SIG_PER_10UM = 0.4; // 每 10μm 离焦对应的高斯 σ(px)
static const int    NL = 21;            // 预模糊 σ 层级数（σ=0..8px）
static const double SIG_STEP = 0.4;     // 层级 σ 步长

// 带区高度 h(x,y)（μm）：A=0(平), B=50(平), C=100(平), D=斜坡 0..100
static double heightAt(int x) {
    if (x < 90)  return 0.0;
    if (x < 180) return 50.0;
    if (x < 270) return 100.0;
    return 100.0 * (double)(x - 270) / 89.0; // 斜坡：连续高度，凸显量化带阶
}
// 纹理贫乏补丁（设计失败区）：落在 B 带（高度 50）内的矩形
static bool inPoorPatch(int x, int y) {
    return x >= 105 && x < 165 && y >= 30 && y < 140;
}

// ---------- 双线性采样一张随机网格（值噪声基元） ----------
static float bilinGrid(const std::vector<float>& g, int gw, int gh, double fx, double fy) {
    int x0 = (int)std::floor(fx), y0 = (int)std::floor(fy);
    double tx = fx - x0, ty = fy - y0;
    int x1 = std::min(x0 + 1, gw - 1), y1 = std::min(y0 + 1, gh - 1);
    x0 = std::max(0, std::min(x0, gw - 1)); y0 = std::max(0, std::min(y0, gh - 1));
    float a = g[(size_t)y0 * gw + x0], b = g[(size_t)y0 * gw + x1];
    float c = g[(size_t)y1 * gw + x0], d = g[(size_t)y1 * gw + x1];
    return (float)((a * (1 - tx) + b * tx) * (1 - ty) + (c * (1 - tx) + d * tx) * ty);
}

// ---------- 程序化花岗岩纹理：多倍频值噪声(斑块) + 高频细颗粒 ----------
// 聚焦度评价 NEED 纹理：高频能量随离焦衰减，才能定出聚焦峰。
static std::vector<float> buildTexture() {
    struct Oct { int cell; double amp; unsigned seed; };
    Oct octs[3] = { {48, 1.0, 11u}, {24, 0.5, 22u}, {12, 0.25, 33u} };
    std::vector<std::vector<float>> grids; std::vector<int> gws, ghs;
    for (auto& o : octs) {
        int gw = W / o.cell + 2, gh = H / o.cell + 2;
        std::vector<float> g((size_t)gw * gh);
        std::mt19937 r(o.seed); std::uniform_real_distribution<float> u(0.f, 1.f);
        for (auto& v : g) v = u(r);
        grids.push_back(std::move(g)); gws.push_back(gw); ghs.push_back(gh);
    }
    std::mt19937 sp(4242); std::normal_distribution<float> spk(0.f, 1.f);
    std::vector<float> tex((size_t)W * H);
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
            double f = 0, an = 0;
            for (int o = 0; o < 3; ++o) {
                double fx = (double)x / octs[o].cell, fy = (double)y / octs[o].cell;
                f += octs[o].amp * bilinGrid(grids[o], gws[o], ghs[o], fx, fy);
                an += octs[o].amp;
            }
            f /= an;
            double g = 70.0 + 120.0 * f + 18.0 * spk(sp); // 斑块(中频) + 细颗粒(高频)
            if (inPoorPatch(x, y)) g = 128.0 + 2.0 * spk(sp); // 失败区：近均匀(无高频)
            tex[(size_t)y * W + x] = (float)std::min(235.0, std::max(20.0, g));
        }
    return tex;
}

// ---------- 可分离高斯模糊（float，反射边界） ----------
static std::vector<float> gaussBlur(const std::vector<float>& src, double sigma) {
    if (sigma < 1e-6) return src;
    int rad = std::max(1, (int)std::ceil(3.0 * sigma));
    std::vector<double> k(2 * rad + 1); double s = 0;
    for (int i = -rad; i <= rad; ++i) { double v = std::exp(-0.5 * i * i / (sigma * sigma)); k[i + rad] = v; s += v; }
    for (auto& v : k) v /= s;
    auto refl = [](int i, int n) { if (i < 0) i = -i - 1; if (i >= n) i = 2 * n - i - 1; return std::max(0, std::min(i, n - 1)); };
    std::vector<float> tmp((size_t)W * H), dst((size_t)W * H);
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
            double a = 0; for (int i = -rad; i <= rad; ++i) a += k[i + rad] * src[(size_t)y * W + refl(x + i, W)];
            tmp[(size_t)y * W + x] = (float)a;
        }
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
            double a = 0; for (int i = -rad; i <= rad; ++i) a += k[i + rad] * tmp[(size_t)refl(y + i, H) * W + x];
            dst[(size_t)y * W + x] = (float)a;
        }
    return dst;
}

// ---------- 合成焦点栈：空变高斯模糊（σ = 0.4px / 10μm 离焦） + 读出噪声 ----------
// 实现技巧：先把锐利纹理预模糊成 NL 个 σ 层级，逐像素按局部 σ 在层级间线性内插，
// 即可得到空间变化的离焦模糊（避免逐像素巨核卷积）。
static void buildStack(std::vector<std::vector<unsigned char>>& slices) {
    std::vector<float> tex = buildTexture();
    std::vector<std::vector<float>> lev(NL);
    for (int L = 0; L < NL; ++L) lev[L] = gaussBlur(tex, L * SIG_STEP);
    std::vector<float> hmap((size_t)W * H);
    for (int y = 0; y < H; ++y) for (int x = 0; x < W; ++x) hmap[(size_t)y * W + x] = (float)heightAt(x);
    slices.assign(NZ, std::vector<unsigned char>((size_t)W * H));
    for (int k = 0; k < NZ; ++k) {
        double z = zAt(k);
        std::mt19937 rn(7000u + k); std::normal_distribution<float> nz(0.f, 1.f);
        for (int p = 0; p < W * H; ++p) {
            double defocus = std::fabs(z - hmap[p]);
            double sig = SIG_PER_10UM * defocus / 10.0;
            double t = sig / SIG_STEP; if (t > NL - 1) t = NL - 1;
            int L0 = (int)std::floor(t); double fr = t - L0; int L1 = std::min(L0 + 1, NL - 1);
            double v = (1 - fr) * lev[L0][p] + fr * lev[L1][p];
            v += 1.5 * nz(rn); // 传感器读出噪声 → 聚焦峰附近抖动 → 凸显亚像素增益
            slices[k][p] = (unsigned char)std::min(255.0, std::max(0.0, v + 0.5));
        }
    }
}

// ---------- 聚焦度：改进拉普拉斯之和(SML)，9x9 窗 ----------
static void computeFocus(const std::vector<std::vector<unsigned char>>& slices, std::vector<float>& fm) {
    fm.assign((size_t)NZ * W * H, 0.0f);
    std::vector<float> ml((size_t)W * H);
    const int R = 4; // 9x9
    for (int k = 0; k < NZ; ++k) {
        const unsigned char* I = slices[k].data();
        std::fill(ml.begin(), ml.end(), 0.0f);
        for (int y = 1; y < H - 1; ++y)
            for (int x = 1; x < W - 1; ++x) {
                int c = y * W + x;
                float lx = std::fabs(2.0f * I[c] - I[c - 1] - I[c + 1]);
                float ly = std::fabs(2.0f * I[c] - I[c - W] - I[c + W]);
                ml[c] = lx + ly; // 改进拉普拉斯：x/y 二阶差分取绝对值后相加
            }
        float* F = &fm[(size_t)k * W * H];
        for (int y = 0; y < H; ++y)
            for (int x = 0; x < W; ++x) {
                double s = 0;
                for (int dy = -R; dy <= R; ++dy) {
                    int yy = y + dy; if (yy < 0 || yy >= H) continue;
                    for (int dx = -R; dx <= R; ++dx) {
                        int xx = x + dx; if (xx < 0 || xx >= W) continue;
                        s += ml[(size_t)yy * W + xx];
                    }
                }
                F[(size_t)y * W + x] = (float)s; // SML：窗内 ML 求和
            }
    }
}

// ---------- 图像/绘图工具 ----------
static bool saveGray(const unsigned char* buf, int w, int h, const char* name) {
    SciImage img((unsigned char*)buf, w, h, w, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\confocal_focus_variation\\%s.png", name);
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
    void hspan(int y, int x0, int x1, int b, int g, int r) {
        if (x0 > x1) std::swap(x0, x1);
        for (int x = x0; x <= x1; ++x) set(x, y, b, g, r);
    }
    void dot(int x, int y, int rad, int b, int g, int r) {
        for (int dy = -rad; dy <= rad; ++dy)
            for (int dx = -rad; dx <= rad; ++dx)
                if (dx * dx + dy * dy <= rad * rad) set(x + dx, y + dy, b, g, r);
    }
    bool save(const char* name) {
        SciImage img(buf.data(), w * 3, h, w, 3, SCI_IMAGE_8U);
        char path[512];
        std::snprintf(path, sizeof(path), "..\\..\\figures\\confocal_focus_variation\\%s.png", name);
        if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); return false; }
        return true;
    }
};

// ---------- 逐像素聚焦曲线分析结果 ----------
struct PixResult {
    int    peakK;
    double coarseH;   // 量化高度 μm
    double refinedH;  // 亚像素高度 μm
    double normProm;  // 归一化峰显著度 [0,1]
    bool   valid;
};
static PixResult analyzePixel(const std::vector<float>& fm, int p) {
    PixResult r{ 0, 0, 0, 0, false };
    double peak = -1; int kp = 0; double vmin = 1e30;
    for (int k = 0; k < NZ; ++k) {
        double v = fm[(size_t)k * W * H + p];
        if (v > peak) { peak = v; kp = k; }
        if (v < vmin) vmin = v;
    }
    r.peakK = kp;
    r.coarseH = zAt(kp);
    double delta = 0.0;
    if (kp > 0 && kp < NZ - 1) {
        double a = fm[(size_t)(kp - 1) * W * H + p];
        double b = fm[(size_t)kp * W * H + p];
        double c = fm[(size_t)(kp + 1) * W * H + p];
        double den = a - 2 * b + c;
        if (std::fabs(den) > 1e-9) delta = 0.5 * (a - c) / den; // 抛物线顶点
        delta = std::max(-1.0, std::min(1.0, delta));
    }
    r.refinedH = (kp + delta) * ZSTEP + ZBASE;
    r.normProm = (peak > 1e-9) ? (peak - vmin) / (peak + vmin + 1e-9) : 0.0;
    r.valid = (r.normProm > 0.5) && (peak > 50.0); // 显著度 + 绝对地板
    return r;
}

// ---------- SDK 探针（子进程）：SciSv3DFocus 焦点栈测高 ----------
static int runSdkProbe() {
    std::vector<std::vector<unsigned char>> slices;
    buildStack(slices);
    std::vector<SciImage> imgs; imgs.reserve(NZ);
    SciImageArray arr;
    for (int k = 0; k < NZ; ++k) {
        imgs.emplace_back(slices[k].data(), W, H, W, 1, SCI_IMAGE_8U);
        arr.Append(imgs.back());
    }
    SCIMV::SciSv3DFocus fo;
    SciImageArray grad;
    long rc = fo.CalGradArray(arr, 21, &grad); // meanSize=21（文档推荐）
    if (rc != 0) { std::printf("[SDK ] CalGradArray rc=%ld（失败）\n", rc); return 0; }
    std::printf("[SDK ] CalGradArray OK：梯度图栈长度=%d\n", grad.Length());
    SciRangeImage depth; SciImage color;
    rc = fo.CalDepthMapByFocusStack(arr, grad, 31, 31, 1.0, 1.0, ZSTEP, 0, false, 1, &depth, &color);
    if (rc != 0) { std::printf("[SDK ] CalDepthMapByFocusStack rc=%ld（失败）\n", rc); return 0; }
    std::printf("[SDK ] CalDepthMapByFocusStack OK：深度图 %dx%d, resZ=%.2f, offZ=%.2f\n",
                depth.Width(), depth.Height(), depth.ResolutionZ(), depth.OffsetZ());
    // SDK 深度按最佳切片索引 *resZ 给出（不知工作台原点）；叠加 ZBASE 折算到物理高度
    struct S { int x, y; double gt; };
    S pts[3] = { {45, 120, 0.0}, {135, 200, 50.0}, {225, 120, 100.0} };
    for (auto& s : pts) {
        double raw = depth.GetValue(s.y, s.x) * depth.ResolutionZ() + depth.OffsetZ(); // GetValue(row,col)
        std::printf("[SDK ] (x=%d,y=%d) GT=%.0fμm  rawZ=%.2f  折算高度=%.2fμm  误差=%+.2f\n",
                    s.x, s.y, s.gt, raw, raw + ZBASE, raw + ZBASE - s.gt);
    }
    return 0;
}

int main(int argc, char** argv) {
    std::setvbuf(stdout, NULL, _IONBF, 0); // 无缓冲：崩溃时不丢输出
    if (argc > 1 && std::strcmp(argv[1], "sdkprobe") == 0) return runSdkProbe();
    const char* exePath = argv[0];
    std::printf("=== CH36 共聚焦成像与聚焦法测高（聚焦变化法）===\n");
    std::printf("[范围] 本例演示聚焦变化测高；真共聚焦针孔层切物理由章节正文文字阐述\n");

    // ---------- 1. 合成焦点栈 ----------
    std::vector<std::vector<unsigned char>> slices;
    buildStack(slices);
    std::printf("[仿真] %dx%d，%d 个 z 切片 @ %.0fμm；σ=%.1fpx/10μm 离焦；带区 0/50/100μm + 斜坡\n",
                W, H, NZ, ZSTEP, SIG_PER_10UM);

    // 三联蒙太奇：z=3/53/103μm（A/B/C 三阶面依次进入焦点：下方/合焦/上方）
    {
        int ks[3] = { 1, 6, 11 }; int gap = 8;
        int mw = 3 * W + 2 * gap;
        std::vector<unsigned char> mont((size_t)mw * H, 255);
        for (int i = 0; i < 3; ++i) {
            int ox = i * (W + gap);
            for (int y = 0; y < H; ++y)
                for (int x = 0; x < W; ++x)
                    mont[(size_t)y * mw + ox + x] = slices[ks[i]][(size_t)y * W + x];
        }
        if (!saveGray(mont.data(), mw, H, "stack_montage")) return 1;
        std::printf("[图 ] stack_montage.png：z=3/53/103μm（A/B/C 阶面依次清晰）\n");
    }

    // ---------- 2. 逐像素聚焦度 → 粗高度 ----------
    std::vector<float> fm;
    computeFocus(slices, fm);
    std::vector<PixResult> res((size_t)W * H);
    for (int p = 0; p < W * H; ++p) res[p] = analyzePixel(fm, p);

    {
        std::vector<unsigned char> img((size_t)W * H);
        for (int p = 0; p < W * H; ++p)
            img[p] = (unsigned char)std::min(255.0, std::max(0.0, res[p].coarseH / 100.0 * 255.0));
        if (!saveGray(img.data(), W, H, "height_coarse")) return 1;
        std::printf("[图 ] height_coarse.png：量化到 10μm（斜坡带阶可见）\n");
    }

    // ---------- 3. 亚像素细化 ----------
    {
        std::vector<unsigned char> img((size_t)W * H);
        for (int p = 0; p < W * H; ++p)
            img[p] = (unsigned char)std::min(255.0, std::max(0.0, res[p].refinedH / 100.0 * 255.0));
        if (!saveGray(img.data(), W, H, "height_refined")) return 1;
        std::printf("[图 ] height_refined.png：抛物线插值后连续高度\n");
    }

    // 统计：平坦带阶高与 RMS（坐标避开带界 ≥10px 与失败补丁）
    auto regionStats = [&](int x0, int x1, int y0, int y1, double gtFixed, bool slope,
                           double& meanRef, double& rmsCoarse, double& rmsRef, int& n) {
        double sumRef = 0, sc = 0, sr = 0; n = 0;
        for (int y = y0; y < y1; ++y)
            for (int x = x0; x < x1; ++x) {
                int p = y * W + x;
                if (!res[p].valid) continue;
                double gt = slope ? heightAt(x) : gtFixed;
                sumRef += res[p].refinedH;
                double ec = res[p].coarseH - gt, er = res[p].refinedH - gt;
                sc += ec * ec; sr += er * er; ++n;
            }
        meanRef = n ? sumRef / n : 0;
        rmsCoarse = n ? std::sqrt(sc / n) : 0;
        rmsRef = n ? std::sqrt(sr / n) : 0;
    };
    double mA, rcA, rrA, mB, rcB, rrB, mC, rcC, rrC, mS, rcS, rrS;
    int nA, nB, nC, nS;
    regionStats(15, 80, 15, 225, 0.0, false, mA, rcA, rrA, nA);    // A 带 h0
    regionStats(100, 170, 155, 225, 50.0, false, mB, rcB, rrB, nB); // B 带 h50（补丁下方）
    regionStats(190, 260, 15, 225, 100.0, false, mC, rcC, rrC, nC); // C 带 h100
    regionStats(280, 352, 15, 225, 0.0, true, mS, rcS, rrS, nS);    // 斜坡 0..100

    std::printf("\n[测高] 平坦带阶高（亚像素均值 vs GT）：\n");
    std::printf("       A(GT  0): %.3fμm | B(GT 50): %.3fμm | C(GT100): %.3fμm\n", mA, mB, mC);
    std::printf("       阶高 B-A=%.3fμm (GT50), C-B=%.3fμm (GT50), C-A=%.3fμm (GT100)\n",
                mB - mA, mC - mB, mC - mA);
    // 平坦区合并 RMS（量化 vs 亚像素）
    double scF = rcA * rcA * nA + rcB * rcB * nB + rcC * rcC * nC;
    double srF = rrA * rrA * nA + rrB * rrB * nB + rrC * rrC * nC;
    int nF = nA + nB + nC;
    double rmsCoarseFlat = std::sqrt(scF / nF), rmsRefFlat = std::sqrt(srF / nF);
    std::printf("[测高] 平坦区 RMS（%d px）：量化 %.3fμm → 亚像素 %.3fμm（改善 %.1fx）\n",
                nF, rmsCoarseFlat, rmsRefFlat, rmsCoarseFlat / std::max(1e-6, rmsRefFlat));
    std::printf("[测高] 斜坡区 RMS（%d px）：量化 %.3fμm → 亚像素 %.3fμm（改善 %.1fx）\n",
                nS, rcS, rrS, rcS / std::max(1e-6, rrS));
    std::printf("       —— 10μm 切片量化误差(峰落切片之间)经抛物线插值降至亚微米\n");

    // ---------- 4. SDK 对照（子进程探针） ----------
    std::printf("\n[SDK ] SciSv3DFocus 焦点栈测高对照（子进程探针）：\n");
    {
        char cmd[600];
        std::snprintf(cmd, sizeof(cmd), "\"%s\" sdkprobe", exePath);
        int rc = std::system(cmd);
        if (rc != 0)
            std::printf("[SDK ] 探针子进程异常退出 (0x%08X)——3D 模块在本机不可用，对照改用上面手写 SML\n",
                        (unsigned)rc);
    }

    // ---------- 5. 纹理依赖：置信度掩膜 ----------
    {
        std::vector<unsigned char> mask((size_t)W * H);
        for (int p = 0; p < W * H; ++p) mask[p] = res[p].valid ? 255 : 0;
        if (!saveGray(mask.data(), W, H, "confidence_mask")) return 1;
        // 补丁内 vs 补丁外（取 C 带纹理区）有效率
        int inT = 0, inV = 0, outT = 0, outV = 0;
        for (int y = 0; y < H; ++y)
            for (int x = 0; x < W; ++x) {
                int p = y * W + x;
                if (inPoorPatch(x, y)) { ++inT; if (res[p].valid) ++inV; }
                else if (x >= 190 && x < 260 && y >= 15 && y < 225) { ++outT; if (res[p].valid) ++outV; }
            }
        std::printf("\n[纹理] 置信度掩膜（峰显著度阈值 0.5）：\n");
        std::printf("       失败补丁内有效 %.1f%% (%d/%d) | 纹理区有效 %.1f%% (%d/%d)\n",
                    100.0 * inV / inT, inV, inT, 100.0 * outV / outT, outV, outT);
        std::printf("[图 ] confidence_mask.png：贫纹理补丁判为无效（黑）\n");
    }

    // ---------- 6. 聚焦曲线解释图 ----------
    {
        const int CW = 480, CH = 320;
        const int PL = 60, PR = 450, PT = 30, PB = 280;
        Canvas c(CW, CH);
        c.hspan(PB, PL, PR, 0, 0, 0); // x 轴
        c.vspan(PL, PT, PB, 0, 0, 0); // y 轴
        for (int k = 0; k < NZ; k += 5) { // x 刻度（z）
            int x = PL + (int)((double)k / (NZ - 1) * (PR - PL) + 0.5);
            c.vspan(x, PB, PB + 5, 0, 0, 0);
        }
        for (int t = 0; t <= 4; ++t) { int y = PB - t * (PB - PT) / 4; c.hspan(y, PL - 5, PL, 0, 0, 0); }
        // 两个像素：清晰(C 带 GT100) vs 贫纹理(补丁中心)
        int pSharp = 120 * W + 225;
        int pPoor  = 85 * W + 135;
        // 关键：两条曲线用同一尺度（清晰像素峰值）归一化，贫纹理曲线才显其低平本质
        double scale = 1e-9;
        for (int k = 0; k < NZ; ++k) scale = std::max(scale, (double)fm[(size_t)k * W * H + pSharp]);
        for (int pass = 0; pass < 2; ++pass) {
            int p = pass == 0 ? pSharp : pPoor;
            int cb = pass == 0 ? 230 : 120, cg = pass == 0 ? 120 : 120, cr = pass == 0 ? 60 : 120; // 清晰=蓝, 贫纹理=灰
            int px = 0, py = 0;
            for (int k = 0; k < NZ; ++k) {
                double v = std::min(1.0, fm[(size_t)k * W * H + p] / scale);
                int x = PL + (int)((double)k / (NZ - 1) * (PR - PL) + 0.5);
                int y = PB - (int)(v * (PB - PT) + 0.5);
                if (k > 0) { // 连线
                    int n = std::max(std::abs(x - px), std::abs(y - py)) + 1;
                    for (int s = 0; s <= n; ++s) {
                        int xi = px + (x - px) * s / n, yi = py + (y - py) * s / n;
                        c.set(xi, yi, cb, cg, cr);
                    }
                }
                c.dot(x, y, 2, cb, cg, cr);
                px = x; py = y;
            }
        }
        if (!c.save("focus_curves")) return 1;
        std::printf("\n[图 ] focus_curves.png：清晰像素(蓝, 尖峰@z=100) vs 贫纹理像素(灰, 平坦无峰)\n");
    }

    std::printf("\nCH36 EXAMPLE OK\n");
    return 0;
}
