#pragma warning(disable : 4828)   // SDK 头文件为 GBK 编码，屏蔽 /utf-8 下的字符集警告
#include "SciData.h"
#include "SciSvFFT.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

static const int W = 512, H = 512;          // 2 的整数次幂，FFT 最高效
static const double PI = 3.14159265358979323846;
static const int STRIPE_PERIOD = 8;         // 竖条纹周期 8px → 预测频谱峰在 ±512/8 = ±64
static const int LP_RADIUS = 30;            // 理想低通/高通的截止半径（像素）

// ---------- 工具 ----------
static unsigned char clamp8(double v) {
    return (unsigned char)(v < 0 ? 0 : (v > 255 ? 255 : v + 0.5));
}

static void savePng(SciImage& img, const char* name) {
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\fourier\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

static void saveBuf(const std::vector<unsigned char>& buf, const char* name) {
    std::vector<unsigned char> copy = buf;
    SciImage img(copy.data(), W, H, W, 1, SCI_IMAGE_8U);
    savePng(img, name);
}

static double rmse(const std::vector<unsigned char>& a, const std::vector<unsigned char>& b) {
    double s = 0;
    for (size_t i = 0; i < a.size(); ++i) { double d = (double)a[i] - b[i]; s += d * d; }
    return std::sqrt(s / a.size());
}

// ---------- 合成场景：大块形状（低频）+ 周期 8px 细条纹（已知高频）+ "FFT" 文字 ----------
static std::vector<unsigned char> makeScene() {
    std::vector<unsigned char> img(W * H, 200);
    // 大暗矩形（低频成分）
    for (int r = 40; r < 200; ++r)
        for (int c = 40; c < 240; ++c) img[r * W + c] = 80;
    // 大圆（低频成分）
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c) {
            double dr = r - 120.0, dc = c - 370.0;
            if (dr * dr + dc * dc < 80.0 * 80.0) img[r * W + c] = 130;
        }
    // 竖条纹带：周期 8px → 频谱峰应出现在水平轴 ±64 处
    for (int r = 250; r < 390; ++r)
        for (int c = 32; c < 480; ++c)
            img[r * W + c] = clamp8(150 + 60 * std::sin(2.0 * PI * c / STRIPE_PERIOD));
    // 文字 "FFT"（5x7 点阵放大 8 倍，类文本细节）
    static const char* F[7] = { "11111","10000","10000","11110","10000","10000","10000" };
    static const char* T[7] = { "11111","00100","00100","00100","00100","00100","00100" };
    const char** glyphs[3] = { F, F, T };
    for (int g = 0; g < 3; ++g)
        for (int gr = 0; gr < 7; ++gr)
            for (int gc = 0; gc < 5; ++gc)
                if (glyphs[g][gr][gc] == '1')
                    for (int r = 0; r < 8; ++r)
                        for (int c = 0; c < 8; ++c)
                            img[(420 + gr * 8 + r) * W + (80 + g * 56 + gc * 8 + c)] = 30;
    return img;
}

// 叠加对角正弦干扰：沿 (1,1) 方向周期 8/sqrt(2)≈5.7px（约 6px），幅值 40
static std::vector<unsigned char> addPeriodicNoise(const std::vector<unsigned char>& src) {
    auto out = src;
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c)
            out[r * W + c] = clamp8(src[r * W + c] + 40.0 * std::sin(2.0 * PI * (r + c) / 8.0));
    return out;
}

// ---------- 频域工具（fftImg 为双通道 32F 交错存储，mode=0 直流在中心 (256,256)）----------
struct Peak { double mag; int r, c; };

// 排除中心 excludeR 半径内的低频后，找全谱最大幅值位置
static Peak findPeak(SciImage& fftImg, int excludeR) {
    float* d = (float*)fftImg.ImageData();
    int stride = fftImg.Step() / (int)sizeof(float);
    Peak best{ -1, 0, 0 };
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c) {
            int dr = r - H / 2, dc = c - W / 2;
            if (dr * dr + dc * dc <= excludeR * excludeR) continue;
            float re = d[r * stride + 2 * c], im = d[r * stride + 2 * c + 1];
            double m = std::sqrt((double)re * re + (double)im * im);
            if (m > best.mag) best = { m, r, c };
        }
    return best;
}

// 在 (pr,pc) 处挖半径 notchR 的圆形陷波（置零复数数据）
static void notch(SciImage& fftImg, int pr, int pc, int notchR) {
    float* d = (float*)fftImg.ImageData();
    int stride = fftImg.Step() / (int)sizeof(float);
    for (int r = pr - notchR; r <= pr + notchR; ++r)
        for (int c = pc - notchR; c <= pc + notchR; ++c) {
            if (r < 0 || r >= H || c < 0 || c >= W) continue;
            int dr = r - pr, dc = c - pc;
            if (dr * dr + dc * dc > notchR * notchR) continue;
            d[r * stride + 2 * c] = 0.0f;
            d[r * stride + 2 * c + 1] = 0.0f;
        }
}

// 对数幅值谱可视化：log(1+|F|) 后 min-max 归一化到 8U。
// （ApplyFFTGeneric 自带的 imageMagnitude 是线性归一化，直流分量独大，画面几乎全黑，不适合展示）
static void saveLogSpectrum(SciImage& fftImg, const char* name) {
    float* d = (float*)fftImg.ImageData();
    int stride = fftImg.Step() / (int)sizeof(float);
    std::vector<double> logMag(W * H);
    double mn = 1e300, mx = -1e300;
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c) {
            float re = d[r * stride + 2 * c], im = d[r * stride + 2 * c + 1];
            double v = std::log(1.0 + std::sqrt((double)re * re + (double)im * im));
            logMag[r * W + c] = v;
            if (v < mn) mn = v;
            if (v > mx) mx = v;
        }
    std::vector<unsigned char> out(W * H);
    for (int i = 0; i < W * H; ++i)
        out[i] = clamp8((logMag[i] - mn) / (mx - mn) * 255.0);
    saveBuf(out, name);
}

// 注意：ApplyIFFTGeneric 输出 8U 时 SDK 会做 min-max 归一化（灰度被拉伸），
// 因此一律取 32F 原始结果，自行截断到 [0,255]
static std::vector<unsigned char> bufFrom32F(SciImage& img32f) {
    std::vector<unsigned char> out(W * H);
    float* d = (float*)img32f.ImageData();
    int stride = img32f.Step() / (int)sizeof(float);
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c) out[r * W + c] = clamp8(d[r * stride + c]);
    return out;
}

int main() {
    SCIMV::SciSvFFT fft;
    long rc;

    // ===== 1. 合成场景 =====
    auto clean = makeScene();
    saveBuf(clean, "scene");

    // ===== 2. 正变换 + 对数幅值谱（mode=0：直流分量移到中心）=====
    std::vector<unsigned char> cleanCopy = clean;
    SciImage imgClean(cleanCopy.data(), W, H, W, 1, SCI_IMAGE_8U);
    SciImage fftClean;
    rc = fft.ApplyFFTGeneric(imgClean, 0, &fftClean, NULL);
    std::printf("ApplyFFTGeneric(clean) rc=%ld\n", rc); if (rc) std::exit(1);
    saveLogSpectrum(fftClean, "spectrum");

    // 条纹峰位置：理论 512/8 = 64 周期（中心 ±64 处，水平轴上）
    Peak p = findPeak(fftClean, 20);
    std::printf("stripe peak: predicted offset (du=+/-%d, dv=0), measured (du=%d, dv=%d), |F|=%.3e\n",
                W / STRIPE_PERIOD, p.c - W / 2, p.r - H / 2, p.mag);

    // 逆变换往返校验（应几乎无损）
    SciImage fftRT = fftClean.DeepCopy();
    SciImage imgRT;
    rc = fft.ApplyIFFTGeneric(fftRT, 0, &imgRT, false, SCI_IMAGE_32F);
    std::printf("ApplyIFFTGeneric(roundtrip) rc=%ld\n", rc); if (rc) std::exit(1);
    auto rt = bufFrom32F(imgRT);
    std::printf("roundtrip RMSE vs clean = %.4f\n", rmse(clean, rt));

    // 8U 往返对照：直接请求 8U 输出会被 SDK min-max 归一化，RMSE 显著偏大
    SciImage fftRT8 = fftClean.DeepCopy(), imgRT8;
    rc = fft.ApplyIFFTGeneric(fftRT8, 0, &imgRT8, false, SCI_IMAGE_8U);
    std::printf("ApplyIFFTGeneric(roundtrip 8U) rc=%ld\n", rc); if (rc) std::exit(1);
    {
        std::vector<unsigned char> rt8(W * H);
        unsigned char* p8 = imgRT8.ImageData(); int st8 = imgRT8.Step();
        for (int r = 0; r < H; ++r)
            for (int c = 0; c < W; ++c) rt8[r * W + c] = p8[r * st8 + c];
        std::printf("roundtrip(8U, min-max normalized) RMSE vs clean = %.4f\n", rmse(clean, rt8));
    }

    // ===== 3. 理想低通 / 高通（截止半径 30px → 归一化频率 30/256）=====
    float cutoff = (float)LP_RADIUS / (W / 2);
    SciImage lpFilter, hpFilter;
    rc = fft.GenerateLowpass(cutoff, 0, W, H, &lpFilter);
    std::printf("GenerateLowpass(%.4f) rc=%ld\n", cutoff, rc); if (rc) std::exit(1);
    rc = fft.GenerateHighpass(cutoff, 0, W, H, &hpFilter);
    std::printf("GenerateHighpass(%.4f) rc=%ld\n", cutoff, rc); if (rc) std::exit(1);

    // 校验滤波器实际截止半径（扫中心行 0/1 跳变位置）
    {
        float* d = (float*)lpFilter.ImageData();
        int stride = lpFilter.Step() / (int)sizeof(float);
        int lo = -1, hi = -1;
        for (int c = 1; c < W; ++c) {
            float a = d[(H / 2) * stride + c - 1], b = d[(H / 2) * stride + c];
            if (a < 0.5f && b >= 0.5f) lo = c;
            if (a >= 0.5f && b < 0.5f) hi = c - 1;
        }
        std::printf("lowpass measured radius = %.1f px (target %d)\n", (hi - lo) / 2.0, LP_RADIUS);
    }

    SciImage fftLP, fftHP, imgLP32, imgHP32;
    rc = fft.ApplyFFTConvolution(fftClean, lpFilter, &fftLP);
    std::printf("ApplyFFTConvolution(LP) rc=%ld\n", rc); if (rc) std::exit(1);
    rc = fft.ApplyIFFTGeneric(fftLP, 0, &imgLP32, true, SCI_IMAGE_32F);
    std::printf("ApplyIFFTGeneric(LP) rc=%ld\n", rc); if (rc) std::exit(1);
    auto lpBuf = bufFrom32F(imgLP32);
    saveBuf(lpBuf, "lowpass");   // 模糊 + 理想低通特有的吉布斯振铃（Gibbs ringing）

    rc = fft.ApplyFFTConvolution(fftClean, hpFilter, &fftHP);
    std::printf("ApplyFFTConvolution(HP) rc=%ld\n", rc); if (rc) std::exit(1);
    rc = fft.ApplyIFFTGeneric(fftHP, 0, &imgHP32, true, SCI_IMAGE_32F);
    std::printf("ApplyIFFTGeneric(HP) rc=%ld\n", rc); if (rc) std::exit(1);
    {   // 高通输出有正负，取绝对值线性拉伸便于显示（边缘成分）
        float* d = (float*)imgHP32.ImageData();
        int stride = imgHP32.Step() / (int)sizeof(float);
        double maxAbs = 0;
        for (int r = 0; r < H; ++r)
            for (int c = 0; c < W; ++c) {
                double v = std::fabs((double)d[r * stride + c]);
                if (v > maxAbs) maxAbs = v;
            }
        std::vector<unsigned char> hp(W * H);
        for (int r = 0; r < H; ++r)
            for (int c = 0; c < W; ++c)
                hp[r * W + c] = clamp8(std::fabs((double)d[r * stride + c]) / maxAbs * 255.0 * 2.0);
        saveBuf(hp, "highpass");
    }

    // ===== 4. 周期噪声去除（陷波）=====
    auto noisy = addPeriodicNoise(clean);
    saveBuf(noisy, "noisy_periodic");
    std::printf("RMSE noisy    vs clean = %.4f\n", rmse(noisy, clean));

    std::vector<unsigned char> noisyCopy = noisy;
    SciImage imgNoisy(noisyCopy.data(), W, H, W, 1, SCI_IMAGE_8U);
    SciImage fftNoisy;
    rc = fft.ApplyFFTGeneric(imgNoisy, 0, &fftNoisy, NULL);
    std::printf("ApplyFFTGeneric(noisy) rc=%ld\n", rc); if (rc) std::exit(1);
    saveLogSpectrum(fftNoisy, "spectrum_noisy");   // 两个亮点 = 正弦干扰的共轭峰对

    // 找干扰峰（应在中心 +(64,64)/-(64,64)），连同共轭峰一起陷波
    Peak np = findPeak(fftNoisy, 20);
    int mr = H - np.r, mc = W - np.c;     // 共轭峰：关于中心对称（含中心列偏置由 H-r 处理）
    std::printf("noise peak: predicted offset (+/-64,+/-64), measured (du=%d, dv=%d) and conjugate (du=%d, dv=%d)\n",
                np.c - W / 2, np.r - H / 2, mc - W / 2, mr - H / 2);
    notch(fftNoisy, np.r, np.c, 5);
    notch(fftNoisy, mr, mc, 5);

    SciImage imgDenoised32;
    rc = fft.ApplyIFFTGeneric(fftNoisy, 0, &imgDenoised32, false, SCI_IMAGE_32F);
    std::printf("ApplyIFFTGeneric(denoised) rc=%ld\n", rc); if (rc) std::exit(1);
    auto den = bufFrom32F(imgDenoised32);
    saveBuf(den, "denoised");
    std::printf("RMSE denoised vs clean = %.4f\n", rmse(den, clean));

    std::printf("CH11 EXAMPLE OK\n");
    return 0;
}
