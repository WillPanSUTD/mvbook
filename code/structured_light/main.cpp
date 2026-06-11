// 第 32 章 结构光三维成像 —— 四步相移轮廓术 + 双频层级解包裹 + 相位-高度重建
//
// 流程：
//   1. 合成测量场景：高度场 h(x,y) = 平坦底面 + 抛物球冠(6mm) + 台阶(3mm)
//      模拟条纹投影：投影仪坐标 u = x + c*h（c 为三角测量常数，px/mm），
//      I_k = A + B*cos(2*pi*u/P + k*pi/2)，k=0..3，A=120 B=80 噪声 sigma=3
//   2. 包裹相位：phi = atan2(I3-I1, I0-I2)
//      —— 同时调用 SDK SciSvPhaseMeasure::DecodePatterns（四步纯相移解码）对照标定，
//         若约定可匹配则采用 SDK 输出（换算回本文约定）
//   3. 解包裹：另投一组低频条纹（P=128），低频相位空间展开后按 P_lo/P_hi=4 放大，
//      逐像素引导高频相位解包裹（双频层级法，工业标准做法）；
//      SDK 的 CalUnPhase（偏折术空间解包裹）仅做探测对照
//   4. 高度重建：h = (phi_abs*P/(2*pi) - x)/c；统计球冠/台阶高度与底面 RMS 噪底
//   5. 教学陷阱：B=15 低调制重跑（相位噪声放大）；含暗区+镜面高光饱和的"实拍"重跑
//      （调制度掩膜 + 饱和区相位误差定位）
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
static const double P_HI = 32.0;          // 高频条纹周期（px）——测量频率
static const double P_LO = 128.0;         // 低频条纹周期（px）——解包裹引导频率
static const double C_TRI = 4.0;          // 三角测量常数：1mm 高度 -> 投影坐标偏移 4px
static const double A_BASE = 120.0;       // 条纹直流分量
static const double B_GOOD = 80.0, B_LOW = 15.0; // 正常/低调制幅值
static const double NOISE_SIGMA = 3.0;    // 传感器高斯噪声
// 场景几何（高度单位 mm）
static const double DOME_CX = 110.0, DOME_CY = 120.0, DOME_R = 70.0, DOME_H = 6.0;
static const double STEP_X0 = 200.0, STEP_X1 = 290.0, STEP_Y0 = 60.0, STEP_Y1 = 180.0, STEP_H = 3.0;
// "实拍"陷阱：底面暗区（低反照率）+ 球冠上的镜面高光（增益后 255 饱和）
static const double DARK_X0 = 15.0, DARK_X1 = 85.0, DARK_Y0 = 195.0, DARK_Y1 = 232.0, DARK_ALBEDO = 0.18;
static const double SAT_CX = 110.0, SAT_CY = 110.0, SAT_R = 28.0, SAT_GAIN = 1.7;
static const double MOD_THRESH = 20.0;    // 调制度掩膜阈值（灰度级）

// ---------------------------------------------------------------- 基础工具
static double wrapPi(double a) { return a - TWO_PI * std::floor((a + PI) / TWO_PI); } // -> [-pi,pi)

static double gtHeight(double x, double y) {
    double h = 0.0;
    double dx = x - DOME_CX, dy = y - DOME_CY, r2 = dx * dx + dy * dy;
    if (r2 < DOME_R * DOME_R) h += DOME_H * (1.0 - r2 / (DOME_R * DOME_R)); // 抛物球冠
    if (x >= STEP_X0 && x < STEP_X1 && y >= STEP_Y0 && y < STEP_Y1) h += STEP_H;
    return h;
}

static bool inDark(double x, double y) { return x >= DARK_X0 && x < DARK_X1 && y >= DARK_Y0 && y < DARK_Y1; }
static bool inSat(double x, double y) {
    double dx = x - SAT_CX, dy = y - SAT_CY;
    return dx * dx + dy * dy < SAT_R * SAT_R;
}
// 远离特征（含 4px 裕量）与边框的平坦底面像素——用于 RMS 噪底统计
static bool isBase(int x, int y) {
    if (x < 6 || y < 6 || x >= W - 6 || y >= H - 6) return false;
    for (int dy = -4; dy <= 4; dy += 4)
        for (int dx = -4; dx <= 4; dx += 4)
            if (gtHeight(x + dx, y + dy) != 0.0) return false;
    return true;
}

static void saveImg(const std::vector<unsigned char>& buf, int w, int h, const char* name) {
    SciImage img(const_cast<unsigned char*>(buf.data()), w, h, w, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\structured_light\\%s.png", name);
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

// ---------------------------------------------------------------- 1. 条纹合成
// 返回 4 张相移图；realistic=true 时叠加暗区反照率与高光饱和
static std::vector<std::vector<unsigned char>> renderSet(double P, double Bmod, unsigned seed, bool realistic) {
    std::mt19937 rng(seed);
    std::normal_distribution<double> nd(0.0, NOISE_SIGMA);
    std::vector<std::vector<unsigned char>> out(4, std::vector<unsigned char>((size_t)W * H));
    for (int k = 0; k < 4; ++k)
        for (int y = 0; y < H; ++y)
            for (int x = 0; x < W; ++x) {
                double u = x + C_TRI * gtHeight(x, y);            // 高度调制投影坐标
                double g = A_BASE + Bmod * std::cos(TWO_PI * u / P + k * PI / 2.0);
                if (realistic) {
                    if (inDark(x, y)) g *= DARK_ALBEDO;           // 暗表面：A、B 同时压低
                    if (inSat(x, y))  g *= SAT_GAIN;              // 镜面高光：增益后将被 255 裁剪
                }
                g += nd(rng);
                out[k][(size_t)y * W + x] =
                    (unsigned char)(g < 0 ? 0 : (g > 255 ? 255 : g + 0.5)); // 饱和裁剪发生在这里
            }
    return out;
}

// ---------------------------------------------------------------- 2. 包裹相位
static void decode4Manual(const std::vector<std::vector<unsigned char>>& im,
                          std::vector<double>* phi, std::vector<double>* mod) {
    phi->assign((size_t)W * H, 0.0);
    if (mod) mod->assign((size_t)W * H, 0.0);
    for (size_t i = 0; i < (size_t)W * H; ++i) {
        double s = (double)im[3][i] - im[1][i];   // 2B*sin(phi)
        double c = (double)im[0][i] - im[2][i];   // 2B*cos(phi)
        (*phi)[i] = std::atan2(s, c);
        if (mod) (*mod)[i] = 0.5 * std::sqrt(s * s + c * c); // 调制度 ~ B
    }
}

static bool readRange(SciRangeImage& r, std::vector<double>* out) {
    if (r.Width() != W || r.Height() != H) return false;
    unsigned char* p = r.Data();
    if (!p) return false;
    int step = r.Step(), dt = (int)r.DataType();
    out->assign((size_t)W * H, 0.0);
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
            double v;
            switch (dt) {
            case SCI_DATA_FLOAT:  v = ((float*)(p + (size_t)y * step))[x]; break;
            case SCI_DATA_DOUBLE: v = ((double*)(p + (size_t)y * step))[x]; break;
            case SCI_DATA_USHORT: v = ((unsigned short*)(p + (size_t)y * step))[x]; break;
            case SCI_DATA_UCHAR:  v = p[(size_t)y * step + x]; break;
            default: return false;
            }
            (*out)[(size_t)y * W + x] = v;
        }
    return true;
}

// DecodePatterns 调用变体开关（探测后固化）：是否先 InitPMD / 传全图矩形 ROI / 复制 X 组充当 Y 组 / 32F 输入
static bool g_optInit = false, g_optRoi = false, g_optDupY = false, g_optF32 = false;

// SDK 四步相移解码：取 PhaseXRangeImage（32F 包裹相位）
static long sdkDecodeRaw(const std::vector<std::vector<unsigned char>>& imgs,
                         std::vector<double>* raw, std::vector<double>* unwrapProbe) {
    SCIMV::SciSvPhaseMeasure pm;
    if (g_optInit) {
        long rcInit = pm.InitPMD(H, W);
        if (rcInit != 0) std::printf("[SDK] InitPMD rc=%ld\n", rcInit);
    }
    std::vector<std::vector<unsigned char>> bufs(imgs); // SciImage 需要非 const 数据
    std::vector<std::vector<float>> fbufs(4);
    SciImageArray arrX, arrY;                           // Y 方向不投条纹，默认传空数组
    for (int k = 0; k < 4; ++k) {
        SciImage im;
        if (g_optF32) {
            fbufs[k].assign((size_t)W * H, 0.0f);
            for (size_t i = 0; i < fbufs[k].size(); ++i) fbufs[k][i] = (float)bufs[k][i];
            im = SciImage((unsigned char*)fbufs[k].data(), W * (int)sizeof(float), H, W, 1, SCI_IMAGE_32F);
        } else {
            im = SciImage(bufs[k].data(), W, H, W, 1, SCI_IMAGE_8U);
        }
        arrX.Append(im);
        if (g_optDupY) arrY.Append(im);
    }
    SciROI roi;                                         // 默认 UNDEF（接口注明暂未用到）
    if (g_optRoi) { SciPoint tl(0, 0), br(W, H); roi.GenRect1(tl, br); }
    SciRangeImage grayImg, specImg, contrastImg, diffImg, phaseXR, phaseYR;
    SciImage phaseX8, phaseY8;                          // 可选输出全部传实体，避免 NULL 崩溃
    long rc = pm.DecodePatterns(arrX, arrY, roi, /*Stripetype=*/1, /*PhaseShiftStep=*/4,
                                /*Bits=*/0, /*Threshold=*/0.0f,
                                &grayImg, &specImg, &contrastImg, &diffImg,
                                &phaseX8, &phaseY8, &phaseXR, &phaseYR);
    if (rc != 0) return rc;
    if (!readRange(phaseXR, raw)) {
        static bool diagPrinted = false;
        if (!diagPrinted) {
            diagPrinted = true;
            std::printf("[SDK] 诊断: PhaseXRange %dx%d step=%d dt=%d data=%p | PhaseX8 %dx%d ch=%d depth=%d | Gray %dx%d dt=%d\n",
                        phaseXR.Width(), phaseXR.Height(), phaseXR.Step(), (int)phaseXR.DataType(), (void*)phaseXR.Data(),
                        phaseX8.Width(), phaseX8.Height(), phaseX8.Channels(), (int)phaseX8.BitDepth(),
                        grayImg.Width(), grayImg.Height(), (int)grayImg.DataType());
        }
        // 退而读 SciImage 形式的相位图
        if (phaseX8.Width() == W && phaseX8.Height() == H && phaseX8.Channels() == 1 && phaseX8.ImageData()) {
            int step = phaseX8.Step();
            unsigned char* p = phaseX8.ImageData();
            raw->assign((size_t)W * H, 0.0);
            for (int y = 0; y < H; ++y)
                for (int x = 0; x < W; ++x) {
                    double v;
                    switch (phaseX8.BitDepth()) {
                    case SCI_IMAGE_8U:  v = p[(size_t)y * step + x]; break;
                    case SCI_IMAGE_16U: v = ((unsigned short*)(p + (size_t)y * step))[x]; break;
                    case SCI_IMAGE_32F: v = ((float*)(p + (size_t)y * step))[x]; break;
                    default: return -2;
                    }
                    (*raw)[(size_t)y * W + x] = v;
                }
        } else return -1;
    }
    if (unwrapProbe && phaseXR.Width() != W) { unwrapProbe->clear(); unwrapProbe = NULL; }
    if (unwrapProbe) {                                  // 顺带探测 CalUnPhase（偏折术空间解包裹）
        SciRangeImage emptyY, un;
        long rc2 = pm.CalUnPhase(phaseXR, emptyY, roi, /*BlockNum=*/1, &un);
        std::printf("[SDK] CalUnPhase rc=%ld", rc2);
        if (rc2 == 0 && readRange(un, unwrapProbe))
            std::printf(" (%dx%d dataType=%d)\n", un.Width(), un.Height(), (int)un.DataType());
        else { std::printf(" (无可读输出)\n"); unwrapProbe->clear(); }
    }
    return 0;
}

// SDK 包裹相位与手写 atan2 的约定标定：manual ~ sign*scale*sdk + off（圆均值求 off）
static bool g_sdkOk = false;
static double g_scale = 1.0, g_sign = 1.0, g_off = 0.0;

static void calibrateSdk(const std::vector<double>& raw, const std::vector<double>& manual) {
    double mn = 1e30, mx = -1e30;
    for (size_t i = 0; i < raw.size(); ++i) { if (raw[i] < mn) mn = raw[i]; if (raw[i] > mx) mx = raw[i]; }
    std::printf("[SDK] PhaseXRangeImage 值域 [%.4f, %.4f]\n", mn, mx);
    const double scales[] = { 1.0, TWO_PI / 255.0, TWO_PI / 256.0, PI / 180.0, TWO_PI / 65535.0 };
    double bestErr = 1e30, bestS = 1, bestScale = 1, bestOff = 0;
    for (double sc : scales)
        for (double sg : { 1.0, -1.0 }) {
            double ss = 0, cc = 0;
            for (int y = 6; y < H - 6; y += 2)
                for (int x = 6; x < W - 6; x += 2) {
                    double d = wrapPi(manual[(size_t)y * W + x] - sg * sc * raw[(size_t)y * W + x]);
                    ss += std::sin(d); cc += std::cos(d);
                }
            double off = std::atan2(ss, cc);
            double err = 0; int n = 0;
            for (int y = 6; y < H - 6; y += 2)
                for (int x = 6; x < W - 6; x += 2) {
                    err += std::fabs(wrapPi(manual[(size_t)y * W + x] - sg * sc * raw[(size_t)y * W + x] - off));
                    ++n;
                }
            err /= n;
            if (err < bestErr) { bestErr = err; bestS = sg; bestScale = sc; bestOff = off; }
        }
    std::printf("[SDK] 最优约定: manual = %+.0f*%.6f*sdk %+.4f rad, 平均圆残差 %.4f rad\n",
                bestS, bestScale, bestOff, bestErr);
    if (bestErr < 0.05) {
        g_sdkOk = true; g_sign = bestS; g_scale = bestScale; g_off = bestOff;
        std::printf("[SDK] 残差达标 -> 流水线包裹相位采用 SDK DecodePatterns 输出\n");
    } else {
        std::printf("[SDK] 残差过大 -> 流水线包裹相位改用手写 atan2 公式\n");
    }
}

// 流水线统一解码入口：SDK 标定通过则用 SDK（换算回本文约定），否则手写；调制度恒为手写
static void decode4(const std::vector<std::vector<unsigned char>>& im,
                    std::vector<double>* phi, std::vector<double>* mod) {
    if (g_sdkOk) {
        std::vector<double> raw;
        if (sdkDecodeRaw(im, &raw, NULL) == 0) {
            phi->assign((size_t)W * H, 0.0);
            for (size_t i = 0; i < raw.size(); ++i) (*phi)[i] = wrapPi(g_sign * g_scale * raw[i] + g_off);
            if (mod) { std::vector<double> tmp; decode4Manual(im, &tmp, mod); }
            return;
        }
        std::printf("[SDK] DecodePatterns 复用失败，回退手写\n");
    }
    decode4Manual(im, phi, mod);
}

// ---------------------------------------------------------------- 3. 解包裹
// 低频相位空间展开：先沿首列、再逐行积分包裹差分（低频场光滑，台阶相位跳变 0.59rad << pi）
static std::vector<double> unwrapSpatial(const std::vector<double>& w) {
    std::vector<double> u((size_t)W * H);
    u[0] = w[0]; // 图像原点位于平坦底面 h=0 -> 该处低频绝对相位本身 < 2*pi，积分结果即绝对相位
    for (int y = 1; y < H; ++y)
        u[(size_t)y * W] = u[(size_t)(y - 1) * W] + wrapPi(w[(size_t)y * W] - w[(size_t)(y - 1) * W]);
    for (int y = 0; y < H; ++y)
        for (int x = 1; x < W; ++x) {
            size_t i = (size_t)y * W + x;
            u[i] = u[i - 1] + wrapPi(w[i] - w[i - 1]);
        }
    return u;
}

// 双频层级解包裹：低频绝对相位 * (P_lo/P_hi) 预测高频绝对相位，逐像素取整定级次
static std::vector<double> unwrapHierarchical(const std::vector<double>& wHi, const std::vector<double>& uLo) {
    std::vector<double> abs((size_t)W * H);
    const double ratio = P_LO / P_HI;
    for (size_t i = 0; i < abs.size(); ++i)
        abs[i] = wHi[i] + TWO_PI * std::round((uLo[i] * ratio - wHi[i]) / TWO_PI);
    return abs;
}

// ---------------------------------------------------------------- 4. 高度重建
static std::vector<double> phaseToHeight(const std::vector<double>& phiAbs) {
    std::vector<double> h((size_t)W * H);
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
            size_t i = (size_t)y * W + x;
            h[i] = (phiAbs[i] * P_HI / TWO_PI - x) / C_TRI; // u = x + c*h 的逆
        }
    return h;
}

struct RunResult { std::vector<double> phiHi, modHi, phiAbs, height; };

static RunResult runPipeline(double Bmod, unsigned seed, bool realistic) {
    RunResult r;
    auto hi = renderSet(P_HI, Bmod, seed, realistic);
    auto lo = renderSet(P_LO, Bmod, seed + 1000, realistic);
    decode4(hi, &r.phiHi, &r.modHi);
    std::vector<double> phiLo;
    decode4(lo, &phiLo, NULL);
    std::vector<double> uLo = unwrapSpatial(phiLo);
    r.phiAbs = unwrapHierarchical(r.phiHi, uLo);
    r.height = phaseToHeight(r.phiAbs);
    return r;
}

// ---------------------------------------------------------------- 统计
static double meanRect(const std::vector<double>& v, int x0, int y0, int x1, int y1) {
    double s = 0; int n = 0;
    for (int y = y0; y < y1; ++y) for (int x = x0; x < x1; ++x) { s += v[(size_t)y * W + x]; ++n; }
    return s / n;
}
template <class Pred>
static double rmsErr(const std::vector<double>& h, Pred inRegion) {
    double s = 0; int n = 0;
    for (int y = 6; y < H - 6; ++y)
        for (int x = 6; x < W - 6; ++x)
            if (inRegion(x, y)) {
                double e = h[(size_t)y * W + x] - gtHeight(x, y);
                s += e * e; ++n;
            }
    return n ? std::sqrt(s / n) : 0.0;
}

int main() {
    // ---------- 实验一：正常调制（B=80）全流程 ----------
    auto hi1 = renderSet(P_HI, B_GOOD, 7001, false);
    std::vector<double> phiManual, modManual;
    decode4Manual(hi1, &phiManual, &modManual);

    // SDK 探测与标定（用实验一的高频条纹组）：默认调用输出为空，逐一尝试调用变体
    std::vector<double> sdkRaw, sdkUnwrap;
    long rc = -1;
    for (int v = 0; v < 16 && rc != 0; ++v) {
        g_optInit = (v & 1) != 0; g_optRoi = (v & 2) != 0; g_optDupY = (v & 4) != 0; g_optF32 = (v & 8) != 0;
        sdkRaw.clear(); sdkUnwrap.clear();
        rc = sdkDecodeRaw(hi1, &sdkRaw, &sdkUnwrap);
        std::printf("[SDK] DecodePatterns rc=%ld (InitPMD=%d 全图ROI=%d 复制Y组=%d 32F输入=%d)\n",
                    rc, (int)g_optInit, (int)g_optRoi, (int)g_optDupY, (int)g_optF32);
    }
    if (rc == 0) calibrateSdk(sdkRaw, phiManual);
    else std::printf("[SDK] DecodePatterns 所有调用变体均无输出 -> 全部手写\n");

    RunResult r1 = runPipeline(B_GOOD, 7001, false);

    // CalUnPhase 探测：与我们的双频绝对相位做线性拟合对照（仅报告，不进流水线）
    if (!sdkUnwrap.empty()) {
        double sxx = 0, sx = 0, sy = 0, sxy = 0; int n = 0;
        for (int y = 6; y < H - 6; y += 2)
            for (int x = 6; x < W - 6; x += 2) {
                double u = sdkUnwrap[(size_t)y * W + x], v = r1.phiAbs[(size_t)y * W + x];
                sxx += u * u; sx += u; sy += v; sxy += u * v; ++n;
            }
        double a = (n * sxy - sx * sy) / (n * sxx - sx * sx), b = (sy - a * sx) / n;
        double se = 0;
        for (int y = 6; y < H - 6; y += 2)
            for (int x = 6; x < W - 6; x += 2) {
                double d = r1.phiAbs[(size_t)y * W + x] - (a * sdkUnwrap[(size_t)y * W + x] + b);
                se += d * d;
            }
        std::printf("[SDK] CalUnPhase 与双频绝对相位线性拟合: 斜率=%.4f 截距=%.2f 残差RMS=%.3f rad\n",
                    a, b, std::sqrt(se / n));
    }

    // 实验一图：四步相移 2x2 蒙太奇 + 低频条纹 + 包裹/绝对相位 + 高度图
    {
        const int gap = 2, MW = 2 * W + gap, MH = 2 * H + gap;
        std::vector<unsigned char> m((size_t)MW * MH, 255);
        for (int k = 0; k < 4; ++k) {
            int ox = (k % 2) * (W + gap), oy = (k / 2) * (H + gap);
            for (int y = 0; y < H; ++y)
                for (int x = 0; x < W; ++x)
                    m[(size_t)(oy + y) * MW + ox + x] = hi1[k][(size_t)y * W + x];
        }
        saveImg(m, MW, MH, "fringes");
        auto lo1 = renderSet(P_LO, B_GOOD, 8001, false);
        saveImg(lo1[0], W, H, "fringe_lowfreq");
    }
    saveImg(toGray(r1.phiHi, -PI, PI), W, H, "phase_wrapped");
    {
        double mn = 1e30, mx = -1e30;
        for (double v : r1.phiAbs) { if (v < mn) mn = v; if (v > mx) mx = v; }
        saveImg(toGray(r1.phiAbs, mn, mx), W, H, "phase_unwrapped");
        std::printf("[RUN1] 绝对相位范围 [%.2f, %.2f] rad（约 %.1f 个 2*pi）\n", mn, mx, (mx - mn) / TWO_PI);
    }
    saveImg(toGray(r1.height, -0.5, 6.5), W, H, "height_map");

    // 实验一精度
    double domeRec = 0, domeGT = 0; int nd = 0;
    for (int y = (int)DOME_CY - 3; y <= (int)DOME_CY + 3; ++y)
        for (int x = (int)DOME_CX - 3; x <= (int)DOME_CX + 3; ++x) {
            double dx = x - DOME_CX, dy = y - DOME_CY;
            if (dx * dx + dy * dy <= 9.0) { domeRec += r1.height[(size_t)y * W + x]; domeGT += gtHeight(x, y); ++nd; }
        }
    domeRec /= nd; domeGT /= nd;
    double stepRec = meanRect(r1.height, 215, 75, 275, 165) - meanRect(r1.height, 215, 195, 275, 232);
    double rms1 = rmsErr(r1.height, [](int x, int y) { return isBase(x, y); });
    std::printf("[RUN1 B=80] 球冠顶高 %.3f mm (GT %.3f) | 台阶高 %.3f mm (GT %.3f) | 底面RMS噪底 %.4f mm\n",
                domeRec, domeGT, stepRec, STEP_H, rms1);

    // ---------- 实验二：低调制 B=15（暗/光泽表面） ----------
    RunResult r2 = runPipeline(B_LOW, 7001, false);
    double rms2 = rmsErr(r2.height, [](int x, int y) { return isBase(x, y); });
    std::printf("[RUN2 B=15] 底面RMS %.4f mm（B=80 的 %.1f 倍）—— 相位噪声 ~ sigma/B，调制度掉 5 倍误差放大 5 倍\n",
                rms2, rms2 / rms1);

    // ---------- 实验三：实拍陷阱（暗区 + 高光饱和） ----------
    RunResult r3 = runPipeline(B_GOOD, 7001, true);
    double rms3clean = rmsErr(r3.height, [](int x, int y) { return isBase(x, y) && !inDark(x, y) && !inSat(x, y); });
    double rms3dark = rmsErr(r3.height, [](int x, int y) { return isBase(x, y) && inDark(x, y); });
    double rms3sat = rmsErr(r3.height, [](int x, int y) {
        double dx = x - SAT_CX, dy = y - SAT_CY; return dx * dx + dy * dy < (SAT_R - 2) * (SAT_R - 2);
    });
    double dome3 = 0; int nd3 = 0;
    for (int y = (int)DOME_CY - 3; y <= (int)DOME_CY + 3; ++y)
        for (int x = (int)DOME_CX - 3; x <= (int)DOME_CX + 3; ++x) {
            double dx = x - DOME_CX, dy = y - DOME_CY;
            if (dx * dx + dy * dy <= 9.0) { dome3 += r3.height[(size_t)y * W + x]; ++nd3; }
        }
    dome3 /= nd3;
    std::printf("[RUN3 实拍] 干净底面RMS %.4f mm | 暗区RMS %.4f mm | 饱和高光区RMS %.4f mm | 球冠顶(位于饱和区) %.3f mm (GT %.3f)\n",
                rms3clean, rms3dark, rms3sat, dome3, domeGT);

    // 调制度掩膜：低调制(B<20)像素 —— 暗区被整片标记；
    // 注意：增益 1.7 的饱和高光区四步调制度仍 > 阈值，掩膜抓不住它（误差图才能暴露）——
    // 这正是"调制度掩膜不能替代防饱和曝光控制"的教学点
    {
        int darkN = 0, darkHit = 0, cleanN = 0, cleanHit = 0, satN = 0, satHit = 0;
        const int gap = 2, MW = 2 * W + gap;
        std::vector<unsigned char> m((size_t)MW * H, 255);
        for (int y = 0; y < H; ++y)
            for (int x = 0; x < W; ++x) {
                double md = r3.modHi[(size_t)y * W + x];
                double g = md * 2.5;
                m[(size_t)y * MW + x] = (unsigned char)(g > 255 ? 255 : g + 0.5);
                bool low = md < MOD_THRESH;
                m[(size_t)y * MW + W + gap + x] = low ? 255 : 0;
                if (x >= 6 && y >= 6 && x < W - 6 && y < H - 6) {
                    if (inDark(x, y)) { ++darkN; if (low) ++darkHit; }
                    else if (inSat(x, y)) { ++satN; if (low) ++satHit; }
                    else if (isBase(x, y)) { ++cleanN; if (low) ++cleanHit; }
                }
            }
        saveImg(m, MW, H, "modulation_mask");
        std::printf("[RUN3 掩膜] B<%.0f 标记率: 暗区 %.1f%% | 饱和区 %.1f%%（调制度未掉->掩膜漏检饱和误差）| 干净底面 %.2f%%\n",
                    MOD_THRESH, 100.0 * darkHit / darkN, 100.0 * satHit / satN, 100.0 * cleanHit / cleanN);
    }
    // 高度误差图：误差恰好集中在饱和高光与暗区
    {
        std::vector<double> err((size_t)W * H);
        for (int y = 0; y < H; ++y)
            for (int x = 0; x < W; ++x)
                err[(size_t)y * W + x] = std::fabs(r3.height[(size_t)y * W + x] - gtHeight(x, y));
        saveImg(toGray(err, 0.0, 0.6), W, H, "height_err_saturation");
    }

    std::printf("CH32 EXAMPLE OK (dome %.3f/%.3f mm, step %.3f/%.3f mm, baseRMS B80=%.4f B15=%.4f mm, "
                "satRMS=%.4f darkRMS=%.4f mm, SDK wrapped phase: %s)\n",
                domeRec, domeGT, stepRec, STEP_H, rms1, rms2, rms3sat, rms3dark,
                g_sdkOk ? "yes" : "manual");
    return 0;
}
