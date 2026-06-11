// 第 35 章 相位偏折术（PMD）—— 镜面物体的坡度测量与三维重建
//
// 原理：屏幕显示正弦条纹，相机经被测镜面"照镜子"观察条纹的反射像。
//   表面局部坡度 s = ∂h/∂x 使反射光线偏转 2s（反射定律的 2 倍角），
//   屏幕距离 L 处观察到的条纹坐标被搬移 2*L*s：
//       φ_obs(x) = (2π/P) * ( x + 2*L*∂h/∂x )          （小角近似）
//   故观测相位减去平面镜参考相位直接给出坡度场——PMD 测的是坡度，不是高度。
//
// 流程：
//   1. 合成镜面：平面镜 + 浅隆起(50μm, FWHM 5mm) + 划痕状凹槽(10μm 深, ~1mm 宽)
//      + 轻微整体弯曲(R=50m)；屏幕距离 L=200mm，条纹周期 P=16mm；
//      x 向与 y 向各 4 张相移图（σ_N=2 噪声），另采平面镜参考组
//   2. 四步相移解码（atan2 手写，SDK DecodePatterns 惰性——见文末探针）+ 空间解包裹
//      （复用 ch32 机制；偏折相位场光滑，单频空间展开即可），减参考 → 坡度图
//   3. 坡度两路径梯形积分 → 高度图；对照 GT 验证隆起高度 / 凹槽深度
//   4. 灵敏度教学点：PMD 测坡度 → 对"窄而浅"的缺陷极敏感。
//      抛物隆起 h(x)=h0*(1-(2x/w)^2)（底宽 w）的最大坡度 |dh/dx|=4*h0/w（在 x=±w/2），
//      可检出条件 4*h_min/w ≈ σ_slope，故  h_min ≈ σ_slope * w / 4。
//      其中 σ_slope = σ_Δφ * P / (2π * 2L)；四步相移 σ_φ = σ_N/(√2*B)，
//      测量-参考相减再乘 √2 → σ_Δφ = σ_N/B。对照 ch32 结构光直接高度噪底 0.0338mm。
//   5. 为什么只适用于镜面：粗糙度(漫反射占比 ρ)上升 → 镜面反射条纹对比度
//      B_eff = (1-ρ)*B*exp(-((2π/P)*2L*σ_θ)²/2) 坍塌（σ_θ=ρ*12mrad 为微面元散射
//      瓣宽，散射瓣对屏幕正弦图样做高斯卷积 → 按特征函数衰减），相位噪声 ∝ 1/B 爆炸
//      —— ch32 调制度故事的对偶。
#pragma warning(disable:4828) // SDK 头文件为 GBK 编码
#include "SciData.h"
#include "Sci3DData.h"
#include "SciSvPhaseMeasure.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>

static const int    W = 320, H = 240;
static const double PI = 3.14159265358979323846;
static const double TWO_PI = 2.0 * PI;
static const double PX = 0.2;            // 像素尺度 mm/px（视场 64mm x 48mm）
static const double L_SCR = 200.0;       // 屏幕到镜面的距离 mm
static const double P_SCR = 16.0;        // 屏幕条纹周期 mm
static const double A_BASE = 120.0, B_GOOD = 80.0;
static const double NOISE_SIGMA = 2.0;   // 传感器高斯噪声（灰度级）
// 表面几何（高度 mm，坐标 mm，原点在视场中心）
static const double BUMP_X = -12.0, BUMP_Y = 0.0, BUMP_H = 0.050;  // 隆起 50μm
static const double BUMP_FWHM = 5.0;                                // 隆起宽度（FWHM）
static const double BUMP_SG = BUMP_FWHM / 2.3548200450309493;       // 高斯 σ
static const double GROOVE_X = 16.0, GROOVE_D = 0.010;              // 凹槽深 10μm
static const double GROOVE_SG = 0.5;                                // 凹槽横向 σ（~1.2mm FWHM）
static const double GROOVE_HALFLEN = 16.0;                          // 凹槽 y 向半长 mm
static const double CURV_R = 50000.0;                               // 整体弯曲半径 50m
static const double SL_NOISE = 0.0338;   // ch32 结构光实测底面高度 RMS 噪底 mm
static const double LOBE_K = 0.012;      // 微面元散射瓣宽系数：σ_θ = ρ*12mrad

// ---------------------------------------------------------------- 基础工具
static double wrapPi(double a) { return a - TWO_PI * std::floor((a + PI) / TWO_PI); }
static double mmX(int x) { return (x - W / 2) * PX; }
static double mmY(int y) { return (y - H / 2) * PX; }

// GT 高度场（mm）
static double gtHeight(double xm, double ym) {
    double h = (xm * xm + ym * ym) / (2.0 * CURV_R);                 // 整体微弯（碗形）
    double dx = xm - BUMP_X, dy = ym - BUMP_Y;
    h += BUMP_H * std::exp(-(dx * dx + dy * dy) / (2.0 * BUMP_SG * BUMP_SG));
    double gx = xm - GROOVE_X;
    double wy = 1.0 / (1.0 + std::exp((std::fabs(ym) - GROOVE_HALFLEN) / 1.0)); // y 向平滑窗
    h -= GROOVE_D * std::exp(-gx * gx / (2.0 * GROOVE_SG * GROOVE_SG)) * wy;
    return h;
}
// GT 坡度（中心差分，δ=5μm）
static double gtSlope(int dir, double xm, double ym) {
    const double d = 0.005;
    if (dir == 0) return (gtHeight(xm + d, ym) - gtHeight(xm - d, ym)) / (2.0 * d);
    return (gtHeight(xm, ym + d) - gtHeight(xm, ym - d)) / (2.0 * d);
}

static void saveImg(const std::vector<unsigned char>& buf, int w, int h, const char* name) {
    SciImage img(const_cast<unsigned char*>(buf.data()), w, h, w, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\deflectometry\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}
static std::vector<unsigned char> toGray(const std::vector<double>& v, double vmin, double vmax) {
    std::vector<unsigned char> out(v.size());
    double s = 255.0 / (vmax - vmin);
    for (size_t i = 0; i < v.size(); ++i) {
        double g = (v[i] - vmin) * s;
        out[i] = (unsigned char)(g < 0 ? 0 : (g > 255 ? 255 : g + 0.5));
    }
    return out;
}
// 网格蒙太奇（全部 W x H 子图，2px 白缝）
static std::vector<unsigned char> montage(const std::vector<const std::vector<unsigned char>*>& tiles,
                                          int cols, int rows, int* mw, int* mh) {
    const int gap = 2;
    *mw = cols * W + (cols - 1) * gap; *mh = rows * H + (rows - 1) * gap;
    std::vector<unsigned char> m((size_t)(*mw) * (*mh), 255);
    for (size_t t = 0; t < tiles.size(); ++t) {
        int ox = (int)(t % cols) * (W + gap), oy = (int)(t / cols) * (H + gap);
        for (int y = 0; y < H; ++y)
            for (int x = 0; x < W; ++x)
                m[(size_t)(oy + y) * (*mw) + ox + x] = (*tiles[t])[(size_t)y * W + x];
    }
    return m;
}

// ---------------------------------------------------------------- 1. 条纹合成
// dir: 0=x 向条纹, 1=y 向条纹；flat=true 渲染平面镜参考；rho=漫反射占比（粗糙度）
static std::vector<std::vector<unsigned char>> renderPMD(int dir, bool flat, double rho, unsigned seed) {
    std::mt19937 rng(seed);
    std::normal_distribution<double> nd(0.0, NOISE_SIGMA);
    double sigTheta = rho * LOBE_K;                       // 微面元散射瓣宽 rad
    double attn = std::exp(-0.5 * std::pow((TWO_PI / P_SCR) * 2.0 * L_SCR * sigTheta, 2.0));
    double Beff = (1.0 - rho) * B_GOOD * attn;            // 有效条纹对比度
    std::vector<std::vector<unsigned char>> out(4, std::vector<unsigned char>((size_t)W * H));
    for (int k = 0; k < 4; ++k)
        for (int y = 0; y < H; ++y)
            for (int x = 0; x < W; ++x) {
                double xm = mmX(x), ym = mmY(y);
                double s = flat ? 0.0 : gtSlope(dir, xm, ym);
                double coord = (dir == 0 ? xm : ym) + 2.0 * L_SCR * s;   // 2 倍坡度偏转定律
                double g = A_BASE + Beff * std::cos(TWO_PI * coord / P_SCR + k * PI / 2.0) + nd(rng);
                out[k][(size_t)y * W + x] = (unsigned char)(g < 0 ? 0 : (g > 255 ? 255 : g + 0.5));
            }
    return out;
}

// ---------------------------------------------------------------- 2. 相位解码（ch32 机制复用）
static void decode4(const std::vector<std::vector<unsigned char>>& im,
                    std::vector<double>* phi, std::vector<double>* mod) {
    phi->assign((size_t)W * H, 0.0);
    if (mod) mod->assign((size_t)W * H, 0.0);
    for (size_t i = 0; i < (size_t)W * H; ++i) {
        double s = (double)im[3][i] - im[1][i];           // 2B*sin(phi)
        double c = (double)im[0][i] - im[2][i];           // 2B*cos(phi)
        (*phi)[i] = std::atan2(s, c);
        if (mod) (*mod)[i] = 0.5 * std::sqrt(s * s + c * c);
    }
}
// 空间解包裹（首列、再逐行积分包裹差分）——偏折相位场光滑（载波 0.08rad/px +
// 缺陷偏折 <1.3rad/px < π），单频空间展开即可，无需 ch32 的双频层级
static std::vector<double> unwrapSpatial(const std::vector<double>& w) {
    std::vector<double> u((size_t)W * H);
    u[0] = w[0];
    for (int y = 1; y < H; ++y)
        u[(size_t)y * W] = u[(size_t)(y - 1) * W] + wrapPi(w[(size_t)y * W] - w[(size_t)(y - 1) * W]);
    for (int y = 0; y < H; ++y)
        for (int x = 1; x < W; ++x) {
            size_t i = (size_t)y * W + x;
            u[i] = u[i - 1] + wrapPi(w[i] - w[i - 1]);
        }
    return u;
}
// 观测相位 − 参考相位 → 坡度图（rad，即 mm/mm）
static std::vector<double> phaseToSlope(const std::vector<double>& phiObs,
                                        const std::vector<double>& phiRef) {
    std::vector<double> uo = unwrapSpatial(phiObs), ur = unwrapSpatial(phiRef);
    std::vector<double> s((size_t)W * H);
    double d0 = uo[0] - ur[0];
    double corr = wrapPi(d0) - d0;       // 原点处真实偏折相位 <π，消全局 2πk 歧义
    for (size_t i = 0; i < s.size(); ++i)
        s[i] = (uo[i] - ur[i] + corr) * P_SCR / (TWO_PI * 2.0 * L_SCR);
    return s;
}

// ---------------------------------------------------------------- 3. 坡度积分 → 高度
// 两路径梯形积分取平均（与光度立体同型的简易积分器；表面光滑、噪声小，无需泊松解）
static std::vector<double> integrateSlopes(const std::vector<double>& sx, const std::vector<double>& sy) {
    std::vector<double> h1((size_t)W * H), h2((size_t)W * H);
    h1[0] = 0.0;                                            // 路径一：先首列(sy)再逐行(sx)
    for (int y = 1; y < H; ++y)
        h1[(size_t)y * W] = h1[(size_t)(y - 1) * W] + 0.5 * (sy[(size_t)y * W] + sy[(size_t)(y - 1) * W]) * PX;
    for (int y = 0; y < H; ++y)
        for (int x = 1; x < W; ++x) {
            size_t i = (size_t)y * W + x;
            h1[i] = h1[i - 1] + 0.5 * (sx[i] + sx[i - 1]) * PX;
        }
    h2[0] = 0.0;                                            // 路径二：先首行(sx)再逐列(sy)
    for (int x = 1; x < W; ++x)
        h2[x] = h2[x - 1] + 0.5 * (sx[x] + sx[x - 1]) * PX;
    for (int x = 0; x < W; ++x)
        for (int y = 1; y < H; ++y) {
            size_t i = (size_t)y * W + x;
            h2[i] = h2[i - W] + 0.5 * (sy[i] + sy[i - W]) * PX;
        }
    std::vector<double> h((size_t)W * H);
    for (size_t i = 0; i < h.size(); ++i) h[i] = 0.5 * (h1[i] + h2[i]);
    return h;
}

// ---------------------------------------------------------------- 统计
// 远离隆起/凹槽的平坦区（px 矩形 [14,70)x[14,70)，距隆起中心 >10mm）
static bool inFlat(int x, int y) { return x >= 14 && x < 70 && y >= 14 && y < 70; }
template <class F>
static void flatStats(F valErr, double* rms) {           // valErr(x,y) = 残差
    double s = 0; int n = 0;
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x)
            if (inFlat(x, y)) { double e = valErr(x, y); s += e * e; ++n; }
    *rms = std::sqrt(s / n);
}
// 圆盘均值（中心 mm 坐标，半径 mm）
static double discMean(const std::vector<double>& v, double cx, double cy, double r0, double r1) {
    double s = 0; int n = 0;
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
            double dx = mmX(x) - cx, dy = mmY(y) - cy, r = std::sqrt(dx * dx + dy * dy);
            if (r >= r0 && r < r1) { s += v[(size_t)y * W + x]; ++n; }
        }
    return s / n;
}
// 隆起高度指标：中心盘(r<1mm)均值 − 外环(6..8mm)基线
static double bumpMetric(const std::vector<double>& h) {
    return discMean(h, BUMP_X, BUMP_Y, 0.0, 1.0) - discMean(h, BUMP_X, BUMP_Y, 6.0, 8.0);
}
// 凹槽深度指标：槽底列与 ±(3..5)mm 旁侧基线之差，沿 |y|<10mm 平均
static double grooveMetric(const std::vector<double>& h) {
    int xg = (int)(GROOVE_X / PX) + W / 2;                  // 槽中心列
    double s = 0; int n = 0;
    for (int y = 0; y < H; ++y) {
        if (std::fabs(mmY(y)) >= 10.0) continue;
        double base = 0; int nb = 0;
        for (int dx = 15; dx <= 25; ++dx) {                 // ±3..5mm 基线
            base += h[(size_t)y * W + xg - dx] + h[(size_t)y * W + xg + dx]; nb += 2;
        }
        s += base / nb - h[(size_t)y * W + xg]; ++n;
    }
    return s / n;
}

// ---------------------------------------------------------------- SDK 探针
// CONVENTIONS 已记录 DecodePatterns 在本 SDK 构建中惰性（rc=0 但输出全 0x0）。
// PMD 是它的本职场景，用真实 X+Y 双向条纹组再探一次后固化手写路线。
static void probeSdk(const std::vector<std::vector<unsigned char>>& imX,
                     const std::vector<std::vector<unsigned char>>& imY) {
    SCIMV::SciSvPhaseMeasure pm;
    long rcInit = pm.InitPMD(H, W);
    std::vector<std::vector<unsigned char>> bx(imX), by(imY); // SciImage 需非 const
    SciImageArray ax, ay;
    for (int k = 0; k < 4; ++k) {
        SciImage ix(bx[k].data(), W, H, W, 1, SCI_IMAGE_8U); ax.Append(ix);
        SciImage iy(by[k].data(), W, H, W, 1, SCI_IMAGE_8U); ay.Append(iy);
    }
    SciROI roi;                                             // 接口注明 ROI 暂未用到
    SciRangeImage gray, spec, contrast, diff, phXR, phYR;
    SciImage phX8, phY8;                                    // 可选输出全传实体防 NULL 崩溃
    long rc = pm.DecodePatterns(ax, ay, roi, /*Stripetype=*/1, /*PhaseShiftStep=*/4,
                                /*Bits=*/0, /*Threshold=*/0.0f,
                                &gray, &spec, &contrast, &diff, &phX8, &phY8, &phXR, &phYR);
    std::printf("[SDK] InitPMD rc=%ld; DecodePatterns(X+Y 双向真实 PMD 条纹) rc=%ld, "
                "PhaseXRange %dx%d, PhaseYRange %dx%d, Specular %dx%d -> %s\n",
                rcInit, rc, phXR.Width(), phXR.Height(), phYR.Width(), phYR.Height(),
                spec.Width(), spec.Height(),
                (rc == 0 && phXR.Width() == W) ? "可用" : "惰性（与 CONVENTIONS 记录一致），改用手写解码");
}

int main() {
    // ---------- 1. 渲染：被测镜面 x/y 双向 + 平面镜参考 x/y 双向 ----------
    auto obsX = renderPMD(0, false, 0.0, 3501);
    auto obsY = renderPMD(1, false, 0.0, 3502);
    auto refX = renderPMD(0, true,  0.0, 3601);
    auto refY = renderPMD(1, true,  0.0, 3602);

    probeSdk(obsX, obsY);                                   // 一次性 SDK 探针

    {   // 蒙太奇：上排 x 向 4 步，下排 y 向 4 步
        std::vector<const std::vector<unsigned char>*> tiles =
            { &obsX[0], &obsX[1], &obsX[2], &obsX[3], &obsY[0], &obsY[1], &obsY[2], &obsY[3] };
        int mw, mh; auto m = montage(tiles, 4, 2, &mw, &mh);
        saveImg(m, mw, mh, "pmd_fringes");
    }

    // ---------- 2. 相位 → 坡度 ----------
    std::vector<double> phiOX, phiOY, phiRX, phiRY;
    decode4(obsX, &phiOX, NULL); decode4(obsY, &phiOY, NULL);
    decode4(refX, &phiRX, NULL); decode4(refY, &phiRY, NULL);
    std::vector<double> sx = phaseToSlope(phiOX, phiRX);
    std::vector<double> sy = phaseToSlope(phiOY, phiRY);
    const double SDISP = 0.015;                             // 坡度显示范围 ±15mrad
    saveImg(toGray(sx, -SDISP, SDISP), W, H, "slope_x");
    saveImg(toGray(sy, -SDISP, SDISP), W, H, "slope_y");

    // 坡度噪声（平坦区，扣除 GT 弯曲坡度）与隆起的双极坡度签名
    double slopeRms;
    flatStats([&](int x, int y) { return sx[(size_t)y * W + x] - gtSlope(0, mmX(x), mmY(y)); }, &slopeRms);
    double peakSlopeGT = BUMP_H * std::exp(-0.5) / BUMP_SG; // 高斯隆起最大坡度（x=±σ 处）
    double sMin = 1e30, sMax = -1e30;                       // 隆起邻域内实测坡度极值
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
            double dx = mmX(x) - BUMP_X, dy = mmY(y) - BUMP_Y;
            if (dx * dx + dy * dy < 36.0) {
                double v = sx[(size_t)y * W + x];
                if (v < sMin) sMin = v; if (v > sMax) sMax = v;
            }
        }
    std::printf("[SLOPE] 平坦区坡度噪声 RMS %.3e rad | 50μm 隆起双极签名: 实测坡度 %+.4f / %+.4f rad "
                "(GT 峰值 ±%.4f) -> 信噪比 %.0f:1\n",
                slopeRms, sMin, sMax, peakSlopeGT, peakSlopeGT / slopeRms);

    // ---------- 3. 坡度积分 → 高度 ----------
    std::vector<double> hRec = integrateSlopes(sx, sy);
    {   // 对齐积分常数（全图均值对齐 GT）
        double off = 0;
        for (int y = 0; y < H; ++y) for (int x = 0; x < W; ++x)
            off += gtHeight(mmX(x), mmY(y)) - hRec[(size_t)y * W + x];
        off /= (double)W * H;
        for (size_t i = 0; i < hRec.size(); ++i) hRec[i] += off;
    }
    saveImg(toGray(hRec, -0.015, 0.060), W, H, "height_pmd");
    std::vector<double> hGT((size_t)W * H);
    for (int y = 0; y < H; ++y) for (int x = 0; x < W; ++x)
        hGT[(size_t)y * W + x] = gtHeight(mmX(x), mmY(y));
    double bumpRec = bumpMetric(hRec) * 1000.0, bumpGT = bumpMetric(hGT) * 1000.0;     // μm
    double grvRec = grooveMetric(hRec) * 1000.0, grvGT = grooveMetric(hGT) * 1000.0;   // μm
    double hRms;
    flatStats([&](int x, int y) { return hRec[(size_t)y * W + x] - hGT[(size_t)y * W + x]; }, &hRms);
    std::printf("[HEIGHT] 隆起高 %.2f μm (GT %.2f, 标称 50) | 凹槽深 %.2f μm (GT %.2f, 标称 10) | "
                "平坦区高度 RMS 误差 %.3f μm（坡度积分对噪声做了平均）\n",
                bumpRec, bumpGT, grvRec, grvGT, hRms * 1000.0);

    // ---------- 4. 灵敏度：h_min ≈ σ_slope * w / 4，对照结构光 ----------
    // 理论 σ_slope = (σ_N/B) * P/(4πL)：四步 σ_φ=σ_N/(√2B)，减参考 ×√2 → σ_Δφ=σ_N/B
    double slopeRmsTheory = (NOISE_SIGMA / B_GOOD) * P_SCR / (2.0 * TWO_PI * L_SCR);
    std::printf("[SENS] σ_slope 理论 %.3e / 实测 %.3e rad\n", slopeRmsTheory, slopeRms);
    const double ws[] = { 1.0, 5.0, 20.0 };
    for (double w : ws)
        std::printf("[SENS] 宽 w=%4.0f mm 的缺陷最小可检高度 h_min ≈ σ_slope*w/4 = %.3f μm\n",
                    w, slopeRms * w / 4.0 * 1000.0);
    double hminBump = slopeRms * BUMP_FWHM / 4.0 * 1000.0;  // μm @ w=5mm
    double snrPMD = peakSlopeGT / slopeRms;                 // PMD: 坡度域信噪比
    double snrSL = BUMP_H / SL_NOISE;                       // 结构光: 高度域信噪比（ch32 噪底）
    std::printf("[SENS] 对比 ch32 结构光（直接高度噪底 %.1f μm）: 同一 50μm 隆起 "
                "PMD 坡度 SNR %.0f:1 vs 结构光高度 SNR %.1f:1（增益 %.0fx）；"
                "PMD h_min(w=5mm)=%.2f μm，亚微米级\n",
                SL_NOISE * 1000.0, snrPMD, snrSL, snrPMD / snrSL, hminBump);

    {   // 缺陷对比图：左 = PMD 坡度图（隆起/凹槽醒目），右 = 结构光在其噪底下看同一表面
        std::mt19937 rng(9901);
        std::normal_distribution<double> nd(0.0, SL_NOISE);
        std::vector<double> hSL((size_t)W * H);
        for (size_t i = 0; i < hSL.size(); ++i) hSL[i] = hGT[i] + nd(rng);
        auto left = toGray(sx, -SDISP, SDISP);
        auto right = toGray(hSL, -0.10, 0.15);              // ±3σ 显示范围
        std::vector<const std::vector<unsigned char>*> tiles = { &left, &right };
        int mw, mh; auto m = montage(tiles, 2, 1, &mw, &mh);
        saveImg(m, mw, mh, "pmd_vs_sl");
    }

    // ---------- 5. 为什么只适用于镜面：粗糙度 → 对比度坍塌 → 相位噪声爆炸 ----------
    const double rhos[] = { 0.0, 0.3, 0.7 };
    std::vector<std::vector<unsigned char>> roughTiles;
    std::printf("[ROUGH]   ρ    B_eff(理论)  B(实测)  相位RMS(rad)   坡度RMS(rad)   h_min@5mm(μm)\n");
    for (double rho : rhos) {
        auto im = renderPMD(0, false, rho, 4201 + (unsigned)(rho * 10));
        roughTiles.push_back(im[0]);
        std::vector<double> phi, mod;
        decode4(im, &phi, &mod);
        double sigTheta = rho * LOBE_K;
        double bTheory = (1.0 - rho) * B_GOOD *
                         std::exp(-0.5 * std::pow((TWO_PI / P_SCR) * 2.0 * L_SCR * sigTheta, 2.0));
        double bMeas = 0; int nb = 0;
        for (int y = 0; y < H; ++y) for (int x = 0; x < W; ++x)
            if (inFlat(x, y)) { bMeas += mod[(size_t)y * W + x]; ++nb; }
        bMeas /= nb;
        // 逐像素包裹残差（对解包裹失败免疫）：wrap(φ_obs − φ_ref − Δφ_GT)
        double phiRms;
        flatStats([&](int x, int y) {
            size_t i = (size_t)y * W + x;
            double dGT = TWO_PI / P_SCR * 2.0 * L_SCR * gtSlope(0, mmX(x), mmY(y));
            return wrapPi(phi[i] - phiRX[i] - dGT);
        }, &phiRms);
        double sRms = phiRms * P_SCR / (TWO_PI * 2.0 * L_SCR);
        std::printf("[ROUGH] %.1f      %6.1f     %6.1f      %.4f        %.3e       %.3f\n",
                    rho, bTheory, bMeas, phiRms, sRms, sRms * 5.0 / 4.0 * 1000.0);
    }
    {
        std::vector<const std::vector<unsigned char>*> tiles =
            { &roughTiles[0], &roughTiles[1], &roughTiles[2] };
        int mw, mh; auto m = montage(tiles, 3, 1, &mw, &mh);
        saveImg(m, mw, mh, "roughness_fringes");
    }

    std::printf("CH35 EXAMPLE OK (bump %.2f/%.2f um, groove %.2f/%.2f um, slope-noise %.2e rad, "
                "h_min(w=5mm) %.2f um vs SL floor %.1f um, SDK DecodePatterns: inert->manual)\n",
                bumpRec, bumpGT, grvRec, grvGT, slopeRms, hminBump, SL_NOISE * 1000.0);
    return 0;
}
