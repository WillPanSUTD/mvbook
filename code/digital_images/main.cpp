#include "SciData.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

static const int W = 480, H = 360;

static void savePath(SciImage& img, const char* name) {
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\digital_images\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

static void saveGray(const std::vector<unsigned char>& buf, const char* name) {
    std::vector<unsigned char> copy = buf;
    SciImage img(copy.data(), W, H, W, 1, SCI_IMAGE_8U);
    savePath(img, name);
}

// 基准场景：平滑渐变背景 + 朗伯球（连续灰度，量化后显示条带）
//          + 阶跃边缘矩形 + 细线条组与 chirp 条纹（细结构，欠采样后混叠/像素化）
static std::vector<unsigned char> makeScene() {
    std::vector<unsigned char> img(W * H);
    // 背景：水平线性渐变 40 -> 160
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c)
            img[r * W + c] = (unsigned char)(40 + 120 * c / (W - 1));
    // 朗伯球：球心 (340,130)，半径 90，I = 70 + 180*sqrt(1-(d/R)^2)
    const int cx = 340, cy = 130, R = 90;
    for (int r = cy - R; r <= cy + R; ++r)
        for (int c = cx - R; c <= cx + R; ++c) {
            double d2 = (double)(r - cy) * (r - cy) + (double)(c - cx) * (c - cx);
            if (d2 <= (double)R * R) {
                double v = 70 + 180 * std::sqrt(1.0 - d2 / (R * R));
                img[r * W + c] = (unsigned char)(v > 255 ? 255 : v);
            }
        }
    // 阶跃边缘：暗矩形(20)内嵌亮矩形(235)
    for (int r = 60; r < 180; ++r)
        for (int c = 40; c < 180; ++c) img[r * W + c] = 20;
    for (int r = 90; r < 150; ++r)
        for (int c = 70; c < 150; ++c) img[r * W + c] = 235;
    // 细线条组（类似分辨率板）：宽 1/2/3 px 的竖直亮条
    int c0 = 40;
    for (int wbar = 1; wbar <= 3; ++wbar) {
        for (int k = 0; k < 6; ++k) {
            for (int r = 220; r < 280; ++r)
                for (int dc = 0; dc < wbar; ++dc) img[r * W + c0 + dc] = 245;
            c0 += 2 * wbar;
        }
        c0 += 10;
    }
    // chirp 条纹带：频率随 x 增大，欠采样时产生明显混叠
    for (int r = 300; r < 340; ++r)
        for (int c = 40; c < 440; ++c) {
            double x = (double)(c - 40);
            double v = 128 + 110 * std::sin(2.0 * 3.14159265358979 * x * x / 3200.0);
            img[r * W + c] = (unsigned char)(v < 0 ? 0 : (v > 255 ? 255 : v));
        }
    return img;
}

// 重新量化到 L 级灰度：量化级宽 step=256/L，显示时映射回 [0,255]
static std::vector<unsigned char> quantize(const std::vector<unsigned char>& src, int L) {
    auto out = src;
    double step = 256.0 / L;
    for (auto& p : out) {
        int q = (int)(p / step);          // 量化序号 0..L-1
        if (q > L - 1) q = L - 1;
        p = (unsigned char)(q * 255.0 / (L - 1) + 0.5);
    }
    return out;
}

// 空间欠采样：每 N 个像素取 1 个（无预滤波，保留混叠），再像素复制放大回原尺寸
static std::vector<unsigned char> subsample(const std::vector<unsigned char>& src, int N) {
    std::vector<unsigned char> out(W * H);
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c)
            out[r * W + c] = src[(r / N * N) * W + (c / N * N)];
    return out;
}

int main() {
    // ---- 实验 1：基准场景 ----
    auto scene = makeScene();
    saveGray(scene, "scene_8bit");

    // ---- 实验 2：灰度量化（位深）----
    const int levels[3] = {16, 4, 2};
    const char* qnames[3] = {"quant_16", "quant_4", "quant_2"};
    for (int i = 0; i < 3; ++i) {
        saveGray(quantize(scene, levels[i]), qnames[i]);
        std::printf("quantize L=%d  step=%.1f gray units (%.0f-bit)\n",
                    levels[i], 256.0 / levels[i], std::log2((double)levels[i]));
    }

    // ---- 实验 3：空间采样（分辨率）----
    saveGray(subsample(scene, 4), "sample_div4");   // 等效 120x90
    saveGray(subsample(scene, 8), "sample_div8");   // 等效 60x45
    std::printf("subsample /4 -> %dx%d, /8 -> %dx%d (pixel-replicated back to %dx%d)\n",
                W / 4, H / 4, W / 8, H / 8, W, H);

    // ---- 实验 4：彩色通道 ----
    // 通道探针（已验证）：交错字节序为 B,G,R —— 即 SciImage 三通道数据按 BGR 排列，
    // 与 OpenCV 默认一致。下方写入时 byte0=B, byte1=G, byte2=R。
    std::vector<unsigned char> cr(W * H, 0), cg(W * H, 0), cb(W * H);
    // 蓝色渐变背景（B: 垂直渐变 60 -> 220）
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c) cb[r * W + c] = (unsigned char)(60 + 160 * r / (H - 1));
    // 绿色矩形
    for (int r = 80; r < 280; ++r)
        for (int c = 200; c < 420; ++c) { cg[r * W + c] = 200; cb[r * W + c] = 0; }
    // 红色圆盘（与绿矩形相交处 R+G 同亮 -> 黄色）
    const int dx = 200, dy = 180, DR = 100;
    for (int r = dy - DR; r <= dy + DR; ++r)
        for (int c = dx - DR; c <= dx + DR; ++c)
            if ((r - dy) * (r - dy) + (c - dx) * (c - dx) <= DR * DR) {
                cr[r * W + c] = 220;
                if (cg[r * W + c] == 0) cb[r * W + c] = 0;   // 非重叠区为纯红
            }
    std::vector<unsigned char> inter(W * H * 3);
    for (int i = 0; i < W * H; ++i) {       // BGR 交错（SDK 实测顺序）
        inter[i * 3 + 0] = cb[i];
        inter[i * 3 + 1] = cg[i];
        inter[i * 3 + 2] = cr[i];
    }
    SciImage color(inter.data(), W * 3, H, W, 3, SCI_IMAGE_8U);
    savePath(color, "color_scene");
    saveGray(cr, "channel_r");
    saveGray(cg, "channel_g");
    saveGray(cb, "channel_b");

    std::printf("CH01 EXAMPLE OK  dims=%dx%d  quant levels={16,4,2}  channel order=BGR (interleaved)\n", W, H);
    return 0;
}
