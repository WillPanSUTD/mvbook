#include "SciData.h"
#include "SciSvFilter.h"
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>

static const int W = 480, H = 360;

// 读取真实工业散料盘样图（480×360 8U 灰度，含螺丝螺纹、亮金属边缘与暗塑料件）
static std::vector<unsigned char> loadScene() {
    SciImage src;
    if (!src.ReadImage("sample\\tray_parts.png") || src.Width() != W || src.Height() != H) {
        std::printf("load sample\\tray_parts.png failed (%dx%d)\n", src.Width(), src.Height());
        std::exit(2);
    }
    std::vector<unsigned char> img(W * H);
    const unsigned char* p = src.ImageData();
    int step = src.Step();
    int ch = src.Channels();
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c)
            img[r * W + c] = p[r * step + c * ch];
    return img;
}

static std::vector<unsigned char> addGaussianNoise(const std::vector<unsigned char>& src, double sigma) {
    std::mt19937 rng(42);
    std::normal_distribution<double> n(0.0, sigma);
    auto out = src;
    for (auto& p : out) {
        int v = (int)(p + n(rng) + 0.5);
        p = (unsigned char)(v < 0 ? 0 : (v > 255 ? 255 : v));
    }
    return out;
}

static std::vector<unsigned char> addSaltPepper(const std::vector<unsigned char>& src, double ratio) {
    std::mt19937 rng(7);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    auto out = src;
    for (auto& p : out) {
        double x = u(rng);
        if (x < ratio / 2) p = 0;
        else if (x < ratio) p = 255;
    }
    return out;
}

static void save(const std::vector<unsigned char>& buf, const char* name) {
    std::vector<unsigned char> copy = buf;
    SciImage img(copy.data(), W, H, W, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\spatial_filtering\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

static void runFilter(SciImage& src, const char* tag) {
    SciROI roi;
    SciPoint tl(0, 0), br(W - 1, H - 1);   // GenRect1 接收非 const 引用，必须用具名变量
    roi.GenRect1(tl, br);
    SCIMV::SciSvFilter f;
    SciImage dst;
    char path[512];
    long rc;

    rc = f.Mean(src, roi, &dst, 5, 5);
    std::printf("Mean(%s) rc=%ld\n", tag, rc); if (rc) std::exit(1);
    std::snprintf(path, sizeof(path), "..\\..\\figures\\spatial_filtering\\%s_mean5.png", tag);
    if (!dst.SaveImage(path)) { std::printf("save %s failed\n", path); std::exit(2); }

    rc = f.Gaussian(src, roi, &dst, 5, 5, 1.2, 1.2);
    std::printf("Gauss(%s) rc=%ld\n", tag, rc); if (rc) std::exit(1);
    std::snprintf(path, sizeof(path), "..\\..\\figures\\spatial_filtering\\%s_gauss5.png", tag);
    if (!dst.SaveImage(path)) { std::printf("save %s failed\n", path); std::exit(2); }

    rc = f.Median(src, roi, &dst, 5, 5);
    std::printf("Median(%s) rc=%ld\n", tag, rc); if (rc) std::exit(1);
    std::snprintf(path, sizeof(path), "..\\..\\figures\\spatial_filtering\\%s_median5.png", tag);
    if (!dst.SaveImage(path)) { std::printf("save %s failed\n", path); std::exit(2); }

    // Bilateral(核直径9, 空间σ=3.0, 灰度σ=30.0)：灰度差超过≈3σ的邻居权重趋零，因而保边
    rc = f.Bilateral(src, roi, &dst, 9, 3.0, 30.0);
    std::printf("Bilateral(%s) rc=%ld\n", tag, rc); if (rc) std::exit(1);
    std::snprintf(path, sizeof(path), "..\\..\\figures\\spatial_filtering\\%s_bilateral.png", tag);
    if (!dst.SaveImage(path)) { std::printf("save %s failed\n", path); std::exit(2); }
}

int main() {
    auto clean = loadScene();
    auto gauss = addGaussianNoise(clean, 18.0);
    auto sp    = addSaltPepper(clean, 0.04);

    save(clean, "clean");
    save(gauss, "noisy_gauss");
    save(sp,    "noisy_sp");

    SciImage imgG(gauss.data(), W, H, W, 1, SCI_IMAGE_8U);
    SciImage imgS(sp.data(),    W, H, W, 1, SCI_IMAGE_8U);
    runFilter(imgG, "gnoise");
    runFilter(imgS, "spnoise");
    std::printf("CH06 EXAMPLE OK\n");
    return 0;
}
