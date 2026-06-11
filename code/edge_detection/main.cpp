// 第 13 章 边缘检测：梯度算子（Sobel/Laplace）+ 手写 Canny 流水线 + 阈值敏感性
//
// SDK 使用：SobelAmplitude（梯度幅值）、Laplace（二阶导）、Gaussian（Canny 预平滑）。
// Canny 的 NMS 与双阈值滞后是本章核心内容，故手写实现。
#pragma warning(disable:4828)   // SDK 头文件为 GBK 编码，/utf-8 下抑制 C4828
#include "SciData.h"
#include "SciSvFilter.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>

static const int W = 480, H = 360;
static const double PI = 3.14159265358979323846;

// 合成场景：背景 80
//   强边缘（对比 100）：矩形 + 圆（灰度 180）
//   弱边缘（对比 20） ：矩形 + 圆（灰度 100）
//   纹理区：二维正弦纹理（幅度 ±5，周期 12px，梯度峰值≈19）——默认阈值下被拒，
//           低阈值 (8,24) 下连同噪声一起变成大量伪边缘
static std::vector<unsigned char> makeScene() {
    std::vector<unsigned char> img(W * H, 80);
    for (int r = 50; r < 170; ++r)                       // 强矩形
        for (int c = 60; c < 200; ++c) img[r * W + c] = 180;
    for (int r = 220; r < 320; ++r)                      // 弱矩形
        for (int c = 60; c < 200; ++c) img[r * W + c] = 100;
    for (int r = 0; r < H; ++r) {                        // 强圆 / 弱圆
        for (int c = 0; c < W; ++c) {
            double d1 = std::hypot(c - 360.0, r - 110.0);
            double d2 = std::hypot(c - 360.0, r - 270.0);
            if (d1 <= 55.0) img[r * W + c] = 180;
            else if (d2 <= 50.0) img[r * W + c] = 100;
        }
    }
    for (int r = 50; r < 330; ++r)                       // 纹理条带
        for (int c = 225; c < 290; ++c) {
            double v = 80.0 + 5.0 * std::sin(2 * PI * c / 12.0) * std::sin(2 * PI * r / 12.0);
            img[r * W + c] = (unsigned char)(v + 0.5);
        }
    return img;
}

static std::vector<unsigned char> addGaussianNoise(const std::vector<unsigned char>& src, double sigma) {
    std::mt19937 rng(42);                                // 固定种子，保证可复现
    std::normal_distribution<double> n(0.0, sigma);
    auto out = src;
    for (auto& p : out) {
        int v = (int)(p + n(rng) + 0.5);
        p = (unsigned char)(v < 0 ? 0 : (v > 255 ? 255 : v));
    }
    return out;
}

static void save8(const std::vector<unsigned char>& buf, const char* name) {
    std::vector<unsigned char> copy = buf;
    SciImage img(copy.data(), W, H, W, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\edge_detection\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

static void saveSdk(SciImage& img, const char* name) {
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\edge_detection\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

// 手写 3x3 Sobel：gx/gy 带符号（y 轴向下为正），边界置 0
static void sobel(const std::vector<unsigned char>& s, std::vector<float>& gx, std::vector<float>& gy) {
    gx.assign(W * H, 0.0f);
    gy.assign(W * H, 0.0f);
    for (int r = 1; r < H - 1; ++r) {
        for (int c = 1; c < W - 1; ++c) {
            int i = r * W + c;
            float x = (float)(-s[i - W - 1] + s[i - W + 1]
                              - 2 * s[i - 1] + 2 * s[i + 1]
                              - s[i + W - 1] + s[i + W + 1]);
            float y = (float)(-s[i - W - 1] - 2 * s[i - W] - s[i - W + 1]
                              + s[i + W - 1] + 2 * s[i + W] + s[i + W + 1]);
            gx[i] = x;
            gy[i] = y;
        }
    }
}

// 带符号分量的可视化：128 为零点，缩放 1/4（Sobel 对比 100 的阶跃响应约 ±400）
static std::vector<unsigned char> signedDisplay(const std::vector<float>& g) {
    std::vector<unsigned char> out(W * H);
    for (int i = 0; i < W * H; ++i) {
        int v = (int)(128.0f + g[i] / 4.0f + (g[i] >= 0 ? 0.5f : -0.5f));
        out[i] = (unsigned char)(v < 0 ? 0 : (v > 255 ? 255 : v));
    }
    return out;
}

static std::vector<unsigned char> clampDisplay(const std::vector<float>& m) {
    std::vector<unsigned char> out(W * H);
    for (int i = 0; i < W * H; ++i) {
        int v = (int)(m[i] + 0.5f);
        out[i] = (unsigned char)(v < 0 ? 0 : (v > 255 ? 255 : v));
    }
    return out;
}

// 非极大值抑制：梯度方向量化为 4 个扇区，沿梯度方向比较两个邻居；
// 平台并列时只保留一侧（>= 与 > 不对称），保证 1px 细边
static std::vector<float> nonMaxSuppress(const std::vector<float>& gx, const std::vector<float>& gy,
                                         const std::vector<float>& mag) {
    std::vector<float> out(W * H, 0.0f);
    for (int r = 1; r < H - 1; ++r) {
        for (int c = 1; c < W - 1; ++c) {
            int i = r * W + c;
            if (mag[i] <= 0.0f) continue;
            float deg = (float)(std::atan2(gy[i], gx[i]) * 180.0 / PI);
            if (deg < 0) deg += 180.0f;
            int sector = (int)((deg + 22.5f) / 45.0f) % 4;   // 0:水平 1:45° 2:垂直 3:135°
            int o1, o2;                                       // 沿梯度方向的两个邻居偏移
            switch (sector) {
                case 0:  o1 = 1;      o2 = -1;     break;     // 东-西
                case 1:  o1 = W + 1;  o2 = -W - 1; break;     // 东南-西北
                case 2:  o1 = W;      o2 = -W;     break;     // 南-北
                default: o1 = W - 1;  o2 = -W + 1; break;     // 西南-东北
            }
            if (mag[i] >= mag[i + o1] && mag[i] > mag[i + o2]) out[i] = mag[i];
        }
    }
    return out;
}

// 双阈值 + 滞后连接：>=high 的像素作种子，经 8 邻域生长进 >=low 的像素
static std::vector<unsigned char> hysteresis(const std::vector<float>& nms, float low, float high) {
    std::vector<unsigned char> out(W * H, 0);
    std::vector<int> stack;
    for (int i = 0; i < W * H; ++i)
        if (nms[i] >= high && !out[i]) { out[i] = 255; stack.push_back(i); }
    while (!stack.empty()) {
        int i = stack.back(); stack.pop_back();
        int r = i / W, c = i % W;
        for (int dr = -1; dr <= 1; ++dr) {
            for (int dc = -1; dc <= 1; ++dc) {
                int rr = r + dr, cc = c + dc;
                if (rr < 0 || rr >= H || cc < 0 || cc >= W) continue;
                int j = rr * W + cc;
                if (!out[j] && nms[j] >= low) { out[j] = 255; stack.push_back(j); }
            }
        }
    }
    return out;
}

static int countEdges(const std::vector<unsigned char>& bin) {
    int n = 0;
    for (auto p : bin) n += (p == 255);
    return n;
}

int main() {
    auto noisy = addGaussianNoise(makeScene(), 8.0);     // 高斯噪声 σ=8
    save8(noisy, "scene");

    SciImage img(noisy.data(), W, H, W, 1, SCI_IMAGE_8U);
    SciROI roi;
    SciPoint tl(0, 0), br(W, H);                          // GenRect1 右下角为排他端点：全图传 (W,H)
    roi.GenRect1(tl, br);
    SCIMV::SciSvFilter f;
    long rc;

    // --- 梯度算子（SDK）---
    SciImage amp;
    rc = f.SobelAmplitude(img, roi, &amp, SCIMV::SUM_SQRT, 3);   // sqrt(gx^2+gy^2)，3x3 高斯预平滑
    std::printf("SobelAmplitude rc=%ld\n", rc); if (rc) std::exit(1);
    saveSdk(amp, "sobel_amp");

    SciImage lap;
    rc = f.Laplace(img, roi, &lap, 3, 1, 0);              // 3x3 n_8 核，输出绝对值——阶跃两侧双响应 + 噪声放大
    std::printf("Laplace rc=%ld\n", rc); if (rc) std::exit(1);
    saveSdk(lap, "laplace");

    // --- 手写 Sobel X/Y 分量：带符号显示（偏移 128）---
    std::vector<float> gx, gy;
    sobel(noisy, gx, gy);
    save8(signedDisplay(gx), "sobel_x");
    save8(signedDisplay(gy), "sobel_y");

    // --- Canny 流水线（手写；预平滑用 SDK Gaussian）---
    SciImage smoothImg;
    rc = f.Gaussian(img, roi, &smoothImg, 3, 3, 0.8, 0.8);
    std::printf("Gaussian rc=%ld\n", rc); if (rc) std::exit(1);
    std::vector<unsigned char> smooth(W * H);
    {
        unsigned char* p = smoothImg.ImageData();
        int step = smoothImg.Step();
        for (int r = 0; r < H; ++r)
            for (int c = 0; c < W; ++c) smooth[r * W + c] = p[r * step + c];
    }

    // 已知 SDK 缺陷：SciSvFilter::Gaussian 输出图最右侧约 ceil(kernel/2)+1 列不可靠
    // （kernel=3 时最后 2 列为 0；kernel=5/7 时最后 3 列中有零列/未滤波列；行方向正常；
    //  传 (W,H) ROI 或 UNDEF ROI 均如此）——复制最后一个有效列修复，避免右缘假边
    for (int r = 0; r < H; ++r) {
        smooth[r * W + W - 2] = smooth[r * W + W - 3];
        smooth[r * W + W - 1] = smooth[r * W + W - 3];
    }

    sobel(smooth, gx, gy);
    std::vector<float> mag(W * H);
    for (int i = 0; i < W * H; ++i) mag[i] = std::sqrt(gx[i] * gx[i] + gy[i] * gy[i]);
    save8(clampDisplay(mag), "grad_mag");

    // 对照组：简单阈值化 Sobel（阈值 = Canny 默认高阈值 60）——粗且碎
    std::vector<unsigned char> sobelThresh(W * H, 0);
    for (int i = 0; i < W * H; ++i) sobelThresh[i] = (mag[i] >= 60.0f) ? 255 : 0;
    save8(sobelThresh, "sobel_thresh");

    auto nms = nonMaxSuppress(gx, gy, mag);
    save8(clampDisplay(nms), "nms");

    auto canny     = hysteresis(nms, 20.0f, 60.0f);       // 平衡：强弱边都在，噪声被拒
    auto cannyLow  = hysteresis(nms,  8.0f, 24.0f);       // 过低：噪声/纹理变成边缘
    auto cannyHigh = hysteresis(nms, 40.0f, 120.0f);      // 过高：弱边缘（对比 20）全部丢失
    save8(canny,     "canny");
    save8(cannyLow,  "canny_low");
    save8(cannyHigh, "canny_high");

    int nThresh = countEdges(sobelThresh);
    int nCanny  = countEdges(canny);
    int nLow    = countEdges(cannyLow);
    int nHigh   = countEdges(cannyHigh);
    std::printf("edge pixels: sobel_thresh=%d canny(20,60)=%d canny_low(8,24)=%d canny_high(40,120)=%d\n",
                nThresh, nCanny, nLow, nHigh);
    std::printf("CH13 EXAMPLE OK\n");
    return 0;
}
