// 第 11 章 傅里叶变换与频域滤波
// 实拍工业样本：晶圆芯片周期阵列（Steger, Ulrich & Wiedemann 2018 / MVTec HALCON 配套样例 wafer_dicing/wafer_dies.png）
#pragma warning(disable : 4828)
#include "SciData.h"
#include "SciSvFFT.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

static const int W = 512, H = 512;
static const double PI = 3.14159265358979323846;
static const int LP_RADIUS = 30;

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

// 叠加对角正弦干扰：沿 (1,1) 方向周期 8/sqrt(2)≈5.7px，幅值 45 -> 频谱峰严格在 (±64, ±64)
static std::vector<unsigned char> addPeriodicNoise(const std::vector<unsigned char>& src) {
    auto out = src;
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c)
            out[r * W + c] = clamp8(src[r * W + c] + 45.0 * std::sin(2.0 * PI * (r + c) / 8.0));
    return out;
}

struct Peak { double mag; int r, c; };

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

// 在给定区域内找最显著峰（避开主轴附近以定位对角干扰峰）
static Peak findDiagPeak(SciImage& fftImg, int minAbsU, int minAbsV) {
    float* d = (float*)fftImg.ImageData();
    int stride = fftImg.Step() / (int)sizeof(float);
    Peak best{ -1, 0, 0 };
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c) {
            int dr = std::abs(r - H / 2), dc = std::abs(c - W / 2);
            if (dr < minAbsV || dc < minAbsU) continue;
            float re = d[r * stride + 2 * c], im = d[r * stride + 2 * c + 1];
            double m = std::sqrt((double)re * re + (double)im * im);
            if (m > best.mag) best = { m, r, c };
        }
    return best;
}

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

    // ===== 1. 读取实拍晶圆芯片阵列 =====
    SciImage srcFile;
    if (!srcFile.ReadImage("sample\\halcon_wafer.png") || srcFile.ImageData() == nullptr) {
        std::printf("ReadImage sample\\halcon_wafer.png failed\n");
        return 1;
    }
    if (srcFile.Width() != W || srcFile.Height() != H) {
        std::printf("expected %dx%d, got %dx%d\n", W, H, srcFile.Width(), srcFile.Height());
        return 1;
    }
    std::vector<unsigned char> clean(W * H);
    const unsigned char* sp = srcFile.ImageData();
    int sst = srcFile.Step();
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c) clean[r * W + c] = sp[r * sst + c];
    saveBuf(clean, "scene");

    // ===== 2. 正变换 + 对数幅值谱 =====
    std::vector<unsigned char> cleanCopy = clean;
    SciImage imgClean(cleanCopy.data(), W, H, W, 1, SCI_IMAGE_8U);
    SciImage fftClean;
    rc = fft.ApplyFFTGeneric(imgClean, 0, &fftClean, NULL);
    std::printf("ApplyFFTGeneric(clean wafer) rc=%ld\n", rc); if (rc) std::exit(1);
    saveLogSpectrum(fftClean, "spectrum");

    Peak wp = findPeak(fftClean, 12);
    std::printf("wafer dominant lattice peak: (du=%d, dv=%d), |F|=%.3e\n",
                wp.c - W / 2, wp.r - H / 2, wp.mag);

    SciImage fftRT = fftClean.DeepCopy();
    SciImage imgRT;
    rc = fft.ApplyIFFTGeneric(fftRT, 0, &imgRT, false, SCI_IMAGE_32F);
    std::printf("ApplyIFFTGeneric(roundtrip 32F) rc=%ld\n", rc); if (rc) std::exit(1);
    auto rt = bufFrom32F(imgRT);
    std::printf("roundtrip(32F) RMSE vs clean = %.4f\n", rmse(clean, rt));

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

    // ===== 3. 理想低通 / 高通 =====
    float cutoff = (float)LP_RADIUS / (W / 2);
    SciImage lpFilter, hpFilter;
    rc = fft.GenerateLowpass(cutoff, 0, W, H, &lpFilter);
    if (rc) std::exit(1);
    rc = fft.GenerateHighpass(cutoff, 0, W, H, &hpFilter);
    if (rc) std::exit(1);

    SciImage fftLP, fftHP, imgLP32, imgHP32;
    rc = fft.ApplyFFTConvolution(fftClean, lpFilter, &fftLP); if (rc) std::exit(1);
    rc = fft.ApplyIFFTGeneric(fftLP, 0, &imgLP32, true, SCI_IMAGE_32F); if (rc) std::exit(1);
    saveBuf(bufFrom32F(imgLP32), "lowpass");

    rc = fft.ApplyFFTConvolution(fftClean, hpFilter, &fftHP); if (rc) std::exit(1);
    rc = fft.ApplyIFFTGeneric(fftHP, 0, &imgHP32, true, SCI_IMAGE_32F); if (rc) std::exit(1);
    {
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
                hp[r * W + c] = clamp8(std::fabs((double)d[r * stride + c]) / maxAbs * 255.0 * 2.5);
        saveBuf(hp, "highpass");
    }

    // ===== 4. 周期噪声去除（陷波）=====
    auto noisy = addPeriodicNoise(clean);
    saveBuf(noisy, "noisy_periodic");
    std::printf("RMSE noisy    vs clean = %.4f\n", rmse(noisy, clean));

    std::vector<unsigned char> noisyCopy = noisy;
    SciImage imgNoisy(noisyCopy.data(), W, H, W, 1, SCI_IMAGE_8U);
    SciImage fftNoisy;
    rc = fft.ApplyFFTGeneric(imgNoisy, 0, &fftNoisy, NULL); if (rc) std::exit(1);
    saveLogSpectrum(fftNoisy, "spectrum_noisy");

    Peak np = findDiagPeak(fftNoisy, 30, 30);
    int mr = H - np.r, mc = W - np.c;
    std::printf("noise peak: predicted offset (+/-64,+/-64), measured (du=%d, dv=%d) and conjugate (du=%d, dv=%d)\n",
                np.c - W / 2, np.r - H / 2, mc - W / 2, mr - H / 2);
    notch(fftNoisy, np.r, np.c, 5);
    notch(fftNoisy, mr, mc, 5);

    SciImage imgDenoised32;
    rc = fft.ApplyIFFTGeneric(fftNoisy, 0, &imgDenoised32, false, SCI_IMAGE_32F); if (rc) std::exit(1);
    auto den = bufFrom32F(imgDenoised32);
    saveBuf(den, "denoised");
    std::printf("RMSE denoised vs clean = %.4f\n", rmse(den, clean));

    std::printf("CH11 EXAMPLE OK\n");
    return 0;
}
