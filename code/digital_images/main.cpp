// 第 1 章 数字图像：灰度量化、空间采样与彩色通道分解
// 实拍工业彩色样本：MVTec AD cable（Bergmann et al., CVPR 2019, CC BY-NC-SA 4.0）
#pragma warning(disable : 4828)
#include "SciData.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

static void savePath(SciImage& img, const char* name) {
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\digital_images\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

static void saveGray(const std::vector<unsigned char>& buf, int w, int h, const char* name) {
    std::vector<unsigned char> copy = buf;
    SciImage img(copy.data(), w, h, w, 1, SCI_IMAGE_8U);
    savePath(img, name);
}

static std::vector<unsigned char> quantize(const std::vector<unsigned char>& src, int L) {
    auto out = src;
    double step = 256.0 / L;
    for (auto& p : out) {
        int q = (int)(p / step);
        if (q > L - 1) q = L - 1;
        p = (unsigned char)(q * 255.0 / (L - 1) + 0.5);
    }
    return out;
}

static std::vector<unsigned char> subsample(const std::vector<unsigned char>& src, int w, int h, int N) {
    std::vector<unsigned char> out(w * h);
    for (int r = 0; r < h; ++r)
        for (int c = 0; c < w; ++c)
            out[r * w + c] = src[(r / N * N) * w + (c / N * N)];
    return out;
}

static void stats(const char* tag, const std::vector<unsigned char>& v) {
    double s = 0, s2 = 0;
    for (auto p : v) { s += p; s2 += (double)p * p; }
    double m = s / v.size();
    double sd = std::sqrt(s2 / v.size() - m * m);
    std::printf("  %-10s mean=%6.2f  std=%6.2f\n", tag, m, sd);
}

int main() {
    SciImage color;
    if (!color.ReadImage("sample\\mvtec_cable.png") || color.ImageData() == nullptr) {
        std::printf("ReadImage sample\\mvtec_cable.png failed\n");
        return 1;
    }
    const int W = color.Width(), H = color.Height(), ch = color.Channels(), step = color.Step();
    if (ch != 3) {
        std::printf("expected 3-channel RGB/BGR image, got ch=%d\n", ch);
        return 1;
    }

    // 通道探针（已验证）：SciImage 三通道数据按 BGR 交错排列（byte0=B, byte1=G, byte2=R）
    const unsigned char* p = color.ImageData();
    std::vector<unsigned char> cb(W * H), cg(W * H), cr(W * H), gray(W * H);
    for (int r = 0; r < H; ++r) {
        const unsigned char* row = p + r * step;
        for (int c = 0; c < W; ++c) {
            unsigned char b = row[c * 3 + 0];
            unsigned char g = row[c * 3 + 1];
            unsigned char rr = row[c * 3 + 2];
            cb[r * W + c] = b;
            cg[r * W + c] = g;
            cr[r * W + c] = rr;
            int y = (int)(0.299 * rr + 0.587 * g + 0.114 * b + 0.5);
            gray[r * W + c] = (unsigned char)(y > 255 ? 255 : y);
        }
    }

    // ---- 实验 1：实拍工业彩色图转 8-bit 灰度 ----
    saveGray(gray, W, H, "scene_8bit");

    // ---- 实验 2：灰度量化（位深）----
    const int levels[3] = {16, 4, 2};
    const char* qnames[3] = {"quant_16", "quant_4", "quant_2"};
    for (int i = 0; i < 3; ++i) {
        saveGray(quantize(gray, levels[i]), W, H, qnames[i]);
        std::printf("quantize L=%d  step=%.1f gray units (%.0f-bit)\n",
                    levels[i], 256.0 / levels[i], std::log2((double)levels[i]));
    }

    // ---- 实验 3：空间采样（分辨率）----
    saveGray(subsample(gray, W, H, 4), W, H, "sample_div4");
    saveGray(subsample(gray, W, H, 8), W, H, "sample_div8");
    std::printf("subsample /4 -> %dx%d, /8 -> %dx%d (pixel-replicated back to %dx%d)\n",
                W / 4, H / 4, W / 8, H / 8, W, H);

    // ---- 实验 4：彩色通道分解（BGR 交错 -> R / G / B 灰度图）----
    savePath(color, "color_scene");
    saveGray(cr, W, H, "channel_r");
    saveGray(cg, W, H, "channel_g");
    saveGray(cb, W, H, "channel_b");

    std::printf("channel stats (mvtec_cable %dx%d):\n", W, H);
    stats("gray", gray);
    stats("R", cr);
    stats("G", cg);
    stats("B", cb);

    std::printf("CH01 EXAMPLE OK  dims=%dx%d  quant levels={16,4,2}  channel order=BGR (interleaved)\n", W, H);
    return 0;
}
