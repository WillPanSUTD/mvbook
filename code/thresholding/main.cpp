#include "SciData.h"
#include "SciSvThreshold.h"
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <random>
#include <vector>

static const int W = 480, H = 360;

// 合成场景：暗方块阵列（灰度 60）置于亮背景（灰度 160）上，类似背光下的网点标定板。
// 同时返回真值掩膜（前景 255 / 背景 0），用于统计误分类像素。
struct Scene {
    std::vector<unsigned char> img;
    std::vector<unsigned char> gt;
};

static Scene makeUniformScene() {
    Scene s;
    s.img.assign(W * H, 160);
    s.gt.assign(W * H, 0);
    for (int j = 0; j < 6; ++j)
        for (int i = 0; i < 8; ++i) {
            int r0 = 30 + j * 60, c0 = 30 + i * 60;       // 20x20 方块，间距 60
            for (int r = r0; r < r0 + 20; ++r)
                for (int c = c0; c < c0 + 20; ++c) {
                    s.img[r * W + c] = 60;
                    s.gt[r * W + c] = 255;
                }
        }
    return s;
}

// 横向光照渐变：左端 ×0.6，右端 ×1.2（模拟侧向打光不均）
static Scene makeGradientScene(const Scene& base) {
    Scene s = base;
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c) {
            double g = 0.6 + 0.6 * c / (W - 1);
            int v = (int)(base.img[r * W + c] * g + 0.5);
            s.img[r * W + c] = (unsigned char)(v < 0 ? 0 : (v > 255 ? 255 : v));
        }
    return s;
}

static void addGaussianNoise(std::vector<unsigned char>& img, double sigma, unsigned seed) {
    std::mt19937 rng(seed);                               // 固定种子，保证可复现
    std::normal_distribution<double> n(0.0, sigma);
    for (auto& p : img) {
        int v = (int)(p + n(rng) + 0.5);
        p = (unsigned char)(v < 0 ? 0 : (v > 255 ? 255 : v));
    }
}

static void savePng(std::vector<unsigned char>& buf, int w, int h, const char* name) {
    SciImage img(buf.data(), w, h, w, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\thresholding\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

static void saveImg(SciImage& img, const char* name) {
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\thresholding\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

// 与真值掩膜逐像素比较，返回误分类像素数（二值图前景=非零）。
// missFg = 漏检（真值前景被判为背景），missBg = 误检（背景被判为前景）
static long long countMisclassified(SciImage& bin, const std::vector<unsigned char>& gt,
                                    long long* missFg = nullptr, long long* missBg = nullptr) {
    unsigned char* p = bin.ImageData();
    int step = bin.Step();
    long long fn = 0, fp = 0;
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c) {
            bool pred = p[r * step + c] > 0, truth = gt[r * W + c] > 0;
            if (truth && !pred) ++fn;
            if (!truth && pred) ++fp;
        }
    if (missFg) *missFg = fn;
    if (missBg) *missBg = fp;
    return fn + fp;
}

// 把 256 维直方图画成柱状图（白底黑柱，2px/灰度级），并用灰色竖线标出 Otsu 阈值
static void drawHistogram(const std::vector<unsigned char>& img, int otsuT, const char* name) {
    long long hist[256] = { 0 };
    for (auto p : img) ++hist[p];
    long long peak = 0;
    for (int i = 0; i < 256; ++i) if (hist[i] > peak) peak = hist[i];

    const int HW = 512, HH = 320, TOP = 16;               // 顶部留 16px 空白
    std::vector<unsigned char> canvas(HW * HH, 255);
    for (int i = 0; i < 256; ++i) {
        int barH = (int)((double)hist[i] / peak * (HH - TOP) + 0.5);
        for (int y = HH - barH; y < HH; ++y) {
            canvas[y * HW + 2 * i] = 0;
            canvas[y * HW + 2 * i + 1] = 0;
        }
    }
    if (otsuT >= 0 && otsuT < 256)                        // Otsu 阈值标记线
        for (int y = 0; y < HH; ++y)
            if (canvas[y * HW + 2 * otsuT] == 255) {
                canvas[y * HW + 2 * otsuT] = 128;
                canvas[y * HW + 2 * otsuT + 1] = 128;
            }
    savePng(canvas, HW, HH, name);
}

int main() {
    Scene uni = makeUniformScene();
    Scene grad = makeGradientScene(uni);
    addGaussianNoise(uni.img, 6.0, 42);
    addGaussianNoise(grad.img, 6.0, 42);

    savePng(uni.img, W, H, "scene_uniform");
    savePng(grad.img, W, H, "scene_gradient");

    SciImage imgU(uni.img.data(), W, H, W, 1, SCI_IMAGE_8U);
    SciImage imgG(grad.img.data(), W, H, W, 1, SCI_IMAGE_8U);
    SciROI roi;
    SciPoint tl(0, 0), br(W, H);   // GenRect1 接收非 const 引用；右下角为排他端点，
    roi.GenRect1(tl, br);          // 传 (W,H) 才能覆盖最后一行/列（否则保留原灰度）

    SCIMV::SciSvThreshold th;
    SciImage dst;
    long rc;
    const long long total = (long long)W * H;

    // ---- 1) 全局固定阈值 T=110：均匀场景成功，渐变场景失败 ----
    // 注意：ManualThreshold 的 lightOrDark 控制输出着色——0 时灰度带 [lower,upper] 内
    // 的像素在输出中为白（255）；与 AutoThreshold（目标=白）保持一致需传 0。
    const int T_FIXED = 110;
    long long fnFixedU = 0, fpFixedU = 0, fnFixedG = 0, fpFixedG = 0;
    rc = th.ManualThreshold(imgU, roi, 0, T_FIXED, SCI_THRESHOLD_TYPE_WHITE, 0, &dst);
    std::printf("ManualThreshold(uniform, T=%d) rc=%ld\n", T_FIXED, rc); if (rc) std::exit(1);
    long long badFixedU = countMisclassified(dst, uni.gt, &fnFixedU, &fpFixedU);
    saveImg(dst, "bin_global_uniform");

    rc = th.ManualThreshold(imgG, roi, 0, T_FIXED, SCI_THRESHOLD_TYPE_WHITE, 0, &dst);
    std::printf("ManualThreshold(gradient, T=%d) rc=%ld\n", T_FIXED, rc); if (rc) std::exit(1);
    long long badFixedG = countMisclassified(dst, grad.gt, &fnFixedG, &fpFixedG);
    saveImg(dst, "bin_global_gradient");

    // ---- 2) Otsu 自动阈值：两个场景上各自自动选 T ----
    int tOtsuU = -1, tOtsuG = -1;
    long long fnOtsuU = 0, fpOtsuU = 0, fnOtsuG = 0, fpOtsuG = 0;
    rc = th.AutoThreshold(imgU, roi, SCI_THRESHOLD_TYPE_BLACK, 1, 3, 5, 0, &tOtsuU, &dst);
    std::printf("AutoThreshold(uniform, Otsu) rc=%ld T=%d\n", rc, tOtsuU); if (rc) std::exit(1);
    long long badOtsuU = countMisclassified(dst, uni.gt, &fnOtsuU, &fpOtsuU);

    rc = th.AutoThreshold(imgG, roi, SCI_THRESHOLD_TYPE_BLACK, 1, 3, 5, 0, &tOtsuG, &dst);
    std::printf("AutoThreshold(gradient, Otsu) rc=%ld T=%d\n", rc, tOtsuG); if (rc) std::exit(1);
    long long badOtsuG = countMisclassified(dst, grad.gt, &fnOtsuG, &fpOtsuG);
    saveImg(dst, "bin_otsu_gradient");

    // 直方图（均匀场景）：双峰清晰，灰线为 Otsu 自动选出的阈值
    drawHistogram(uni.img, tOtsuU, "histogram");

    // ---- 3) 局部自适应阈值：核 81 须明显大于 20px 方块（局部均值含中心加权，
    //          核太小则方块内部"挖空"），偏置 belta=20 抑制噪声误检 ----
    int tAdapt = -1;
    long long fnAdaptG = 0, fpAdaptG = 0;
    rc = th.AutoThreshold(imgG, roi, SCI_THRESHOLD_TYPE_BLACK, 6, 81, 20, 0, &tAdapt, &dst);
    std::printf("AutoThreshold(gradient, LocalAdapt k=81 belta=20) rc=%ld\n", rc); if (rc) std::exit(1);
    long long badAdaptG = countMisclassified(dst, grad.gt, &fnAdaptG, &fpAdaptG);
    saveImg(dst, "bin_adaptive_gradient");

    // ---- 4) 真实图像：背光面板上的深色胶带网格（SDK 自带测试图），Otsu 即可分割 ----
    SciImage real;
    if (!real.ReadImage("G:\\SciVisionSDK\\testImage\\Threshold.bmp")) {
        std::printf("read Threshold.bmp failed\n"); std::exit(2);
    }
    saveImg(real, "real_input");
    SciROI roiR;
    SciPoint tlR(0, 0), brR(real.Width(), real.Height());
    roiR.GenRect1(tlR, brR);
    int tReal = -1;
    rc = th.AutoThreshold(real, roiR, SCI_THRESHOLD_TYPE_BLACK, 1, 3, 5, 0, &tReal, &dst);
    std::printf("AutoThreshold(real, Otsu) rc=%ld T=%d\n", rc, tReal); if (rc) std::exit(1);
    saveImg(dst, "real_binary");

    // ---- 汇总（miss=漏检前景，false=误检背景）----
    std::printf("\n==== summary (total px = %lld, foreground px = 19200) ====\n", total);
    std::printf("fixed T=%d   uniform : err = %lld (%.2f%%)  miss=%lld false=%lld\n", T_FIXED, badFixedU, 100.0 * badFixedU / total, fnFixedU, fpFixedU);
    std::printf("fixed T=%d   gradient: err = %lld (%.2f%%)  miss=%lld false=%lld\n", T_FIXED, badFixedG, 100.0 * badFixedG / total, fnFixedG, fpFixedG);
    std::printf("otsu  T=%d    uniform : err = %lld (%.2f%%)  miss=%lld false=%lld\n", tOtsuU, badOtsuU, 100.0 * badOtsuU / total, fnOtsuU, fpOtsuU);
    std::printf("otsu  T=%d   gradient: err = %lld (%.2f%%)  miss=%lld false=%lld\n", tOtsuG, badOtsuG, 100.0 * badOtsuG / total, fnOtsuG, fpOtsuG);
    std::printf("adaptive k=81 gradient: err = %lld (%.2f%%)  miss=%lld false=%lld\n", badAdaptG, 100.0 * badAdaptG / total, fnAdaptG, fpAdaptG);
    std::printf("real image otsu T=%d\n", tReal);
    std::printf("CH07 EXAMPLE OK\n");
    return 0;
}
