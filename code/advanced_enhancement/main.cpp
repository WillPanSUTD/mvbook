// 第 12 章 高级增强：边缘增强（钝化掩模）与 HDR 多曝光融合
// 1) 锐利场景经高斯 σ=1.5 软化后，用钝化掩模 out = in + λ(in − gauss(in)) 恢复边缘锐度
//    （模糊项由 SciSvFilter::Gaussian 计算），并在 λ 过大时展示过冲（halo）伪影；
//    沿固定行提取灰度剖线绘成曲线图对比。
// 2) 合成超过 8 位动态范围的辐照度场景，生成 ×0.25 / ×1.0 / ×4.0 三档曝光，
//    按线性响应假设逐像素加权复原辐照度 Ê = Σ w(v_i)·v_i/t_i / Σ w(v_i)（三角权重），
//    再用 γ=1/2.2 全局色调映射回 8 位，量化暗部/亮部细节斑块的对比度（标准差）。
//
// 已知 SDK 缺陷（v3.1，实测于本例开发中，故本章未调用下列接口）：
// - SciSvEdgeEnhance::EnhanceEdges 各参数组合（type/offset/factor/brightness 全扫描）
//   均输出 0/255 二值边缘图，并非"原图+边缘增强"的锐化图像；
// - SciSvHDR::FusedPicture 灰度输入 rc=0 但把暗区整体压为 0（实测输出暗区均值≈0.1，细节全失），
//   3 通道输入直接触发 OpenCV cv::Mat 断言崩溃；
// - SciSvHDR::Compose 输出被裁剪为 449x340 的 3 通道图（输入 480x360 单通道）；
// - SciSvHDR::ToneMapping(method=1) 触发 OpenCV cv::scaleAdd 断言、进程终止（退出码 0xC0000409）。
#include "SciData.h"
#include "SciSvFilter.h"
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <random>
#include <vector>

static const int W = 480, H = 360;

static void savePng(SciImage& img, const char* name) {
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\advanced_enhancement\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", path); std::exit(2); }
}

static void saveBuf(std::vector<unsigned char>& buf, const char* name) {
    SciImage img(buf.data(), W, H, W, 1, SCI_IMAGE_8U);
    savePng(img, name);
}

// Bresenham 直线（画入 8 位灰度缓冲区）
static void drawLine(std::vector<unsigned char>& buf, int x0, int y0, int x1, int y1, unsigned char v) {
    int dx = std::abs(x1 - x0), sx = x0 < x1 ? 1 : -1;
    int dy = -std::abs(y1 - y0), sy = y0 < y1 ? 1 : -1;
    int err = dx + dy;
    for (;;) {
        if (x0 >= 0 && x0 < W && y0 >= 0 && y0 < H) buf[y0 * W + x0] = v;
        if (x0 == x1 && y0 == y1) break;
        int e2 = 2 * err;
        if (e2 >= dy) { err += dy; x0 += sx; }
        if (e2 <= dx) { err += dx; y0 += sy; }
    }
}

// ---------------- 第一部分：边缘增强（钝化掩模） ----------------

// 锐利场景：亮背景 + 暗矩形（阶跃边缘）+ 一条 2px 细亮线
static std::vector<unsigned char> makeSharpScene() {
    std::vector<unsigned char> img(W * H, 180);
    for (int r = 100; r < 260; ++r)
        for (int c = 120; c < 360; ++c) img[r * W + c] = 60;
    for (int r = 40; r < 42; ++r)
        for (int c = 20; c < 460; ++c) img[r * W + c] = 250;
    return img;
}

// 钝化掩模：out = in + λ(in − blur)，blur 已由 SDK 高斯滤波算好。
// 距图像边界 5px 内不处理（SDK 高斯的边界外推会产生虚假差值，导致黑/白边框伪影）
static std::vector<unsigned char> unsharpMask(SciImage& in, SciImage& blur, double lambda) {
    unsigned char* pi = in.ImageData();
    unsigned char* pb = blur.ImageData();
    int si = in.Step(), sb = blur.Step();
    const int B = 5;
    std::vector<unsigned char> out(W * H);
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c) {
            if (r < B || r >= H - B || c < B || c >= W - B) { out[r * W + c] = pi[r * si + c]; continue; }
            double v = pi[r * si + c] + lambda * (pi[r * si + c] - pb[r * sb + c]);
            out[r * W + c] = (unsigned char)(v < 0 ? 0 : (v > 255 ? 255 : (int)(v + 0.5)));
        }
    return out;
}

// 提取某行 [c0,c1] 的灰度剖线
static std::vector<int> getRow(const unsigned char* p, int step, int row, int c0, int c1) {
    std::vector<int> out;
    for (int c = c0; c <= c1; ++c) out.push_back(p[row * step + c]);
    return out;
}

// 剖线统计：最小/最大值与相对名义灰度（亮侧 180、暗侧 60）的过冲量
static void profileStats(const char* tag, const std::vector<int>& s) {
    int mn = 255, mx = 0;
    for (int v : s) { if (v < mn) mn = v; if (v > mx) mx = v; }
    std::printf("  %-10s min=%3d max=%3d  overshoot=+%d undershoot=-%d\n",
                tag, mn, mx, mx > 180 ? mx - 180 : 0, mn < 60 ? 60 - mn : 0);
}

// 三条剖线画成曲线图：浅灰=软化原图，中灰=适度增强，黑=过度增强
static void plotProfiles(const std::vector<int>& soft, const std::vector<int>& enh,
                         const std::vector<int>& over) {
    std::vector<unsigned char> plot(W * H, 255);
    const int PL = 50, PR = 460, PT = 30, PB = 320;
    drawLine(plot, PL, PB, PR, PB, 0);                 // x 轴（列号 90..150）
    drawLine(plot, PL, PB, PL, PT, 0);                 // y 轴（灰度值 0..255）
    for (int v = 0; v <= 250; v += 50) {               // y 刻度
        int y = PB - v * (PB - PT) / 255;
        drawLine(plot, PL - 5, y, PL, y, 0);
    }
    int n = (int)soft.size();
    for (int i = 0; i < n; i += 10) {                  // x 刻度：每 10 列
        int x = PL + i * (PR - PL) / (n - 1);
        drawLine(plot, x, PB, x, PB + 5, 0);
    }
    auto draw = [&](const std::vector<int>& s, unsigned char v) {
        int px = 0, py = 0;
        for (int i = 0; i < n; ++i) {
            int x = PL + i * (PR - PL) / (n - 1);
            int y = PB - s[i] * (PB - PT) / 255;
            if (i) { drawLine(plot, px, py, x, y, v); drawLine(plot, px, py - 1, x, y - 1, v); }
            px = x; py = y;
        }
    };
    draw(soft, 185); draw(enh, 110); draw(over, 0);
    // 图例（右上角三段短线，自上而下：软化原图 / λ=1.0 / λ=4.0）
    drawLine(plot, 360, 42, 400, 42, 185); drawLine(plot, 360, 41, 400, 41, 185);
    drawLine(plot, 360, 54, 400, 54, 110); drawLine(plot, 360, 53, 400, 53, 110);
    drawLine(plot, 360, 66, 400, 66, 0);   drawLine(plot, 360, 65, 400, 65, 0);
    saveBuf(plot, "edge_profile");
}

// ---------------- 第二部分：HDR 多曝光融合 ----------------

// 辐照度场景（float，超出 8 位范围）：中灰背景 + 高亮区（252/272 竖条）+ 暗区（14/24 竖条）
static std::vector<float> makeRadiance() {
    std::vector<float> img(W * H, 110.0f);
    for (int r = 50; r < 170; ++r)
        for (int c = 50; c < 230; ++c)
            img[r * W + c] = ((c - 50) / 10) % 2 ? 272.0f : 252.0f;
    for (int r = 190; r < 310; ++r)
        for (int c = 250; c < 430; ++c)
            img[r * W + c] = ((c - 250) / 10) % 2 ? 24.0f : 14.0f;
    return img;
}

// 模拟一档曝光：辐照度 × 增益 + 高斯读出噪声(σ=2)，裁剪到 [0,255]（固定种子，可复现）
static std::vector<unsigned char> expose(const std::vector<float>& rad, double gain, unsigned seed) {
    std::mt19937 rng(seed);
    std::normal_distribution<double> n(0.0, 2.0);
    std::vector<unsigned char> out(rad.size());
    for (size_t i = 0; i < rad.size(); ++i) {
        double v = rad[i] * gain + n(rng);
        out[i] = (unsigned char)(v < 0 ? 0 : (v > 255 ? 255 : (int)(v + 0.5)));
    }
    return out;
}

// HDR 复原 + 色调映射（手工实现，SDK HDR 接口不可用，见文件头注释）：
// 线性响应假设下 Ê(p) = Σ_i w(v_i)·v_i/t_i / Σ_i w(v_i)，
// w(v)=min(v,255−v)+ε 为三角权重（欠曝/过曝像素权重趋零，Debevec 风格）；
// 再按 out = 255·(Ê/Ê_max)^(1/2.2) 做全局 γ 色调映射回 8 位。
static std::vector<unsigned char> fuseHDR(const std::vector<unsigned char>* exps[3],
                                          const double t[3]) {
    std::vector<double> E(W * H);
    double Emax = 0;
    for (int i = 0; i < W * H; ++i) {
        double sw = 0, se = 0;
        for (int k = 0; k < 3; ++k) {
            double v = (double)(*exps[k])[i];
            double w = (v < 255.0 - v ? v : 255.0 - v) + 1e-3;   // 三角权重
            sw += w;
            se += w * v / t[k];
        }
        E[i] = se / sw;
        if (E[i] > Emax) Emax = E[i];
    }
    std::vector<unsigned char> out(W * H);
    for (int i = 0; i < W * H; ++i) {
        double m = 255.0 * std::pow(E[i] / Emax, 1.0 / 2.2);
        out[i] = (unsigned char)(m < 0 ? 0 : (m > 255 ? 255 : (int)(m + 0.5)));
    }
    std::printf("HDR fuse: recovered radiance max=%.1f (true scene max 272)\n", Emax);
    return out;
}

static void patchStats(const unsigned char* data, int step, int r0, int r1, int c0, int c1,
                       double* mean, double* stddev) {
    double s = 0, s2 = 0; long n = 0;
    for (int r = r0; r < r1; ++r)
        for (int c = c0; c < c1; ++c) {
            double v = data[r * step + c];
            s += v; s2 += v * v; ++n;
        }
    *mean = s / n;
    *stddev = std::sqrt(s2 / n - (*mean) * (*mean));
}

int main() {
    SciROI roi;
    SciPoint tl(0, 0), br(W - 1, H - 1);   // GenRect1 接收非 const 引用，必须用具名变量
    roi.GenRect1(tl, br);
    long rc;

    // ===== 1. 边缘增强（钝化掩模） =====
    auto sharp = makeSharpScene();
    SciImage imgSharp(sharp.data(), W, H, W, 1, SCI_IMAGE_8U);
    SCIMV::SciSvFilter flt;
    SciImage soft;
    rc = flt.Gaussian(imgSharp, roi, &soft, 9, 9, 1.5, 1.5);   // 模拟轻度失焦：σ=1.5
    std::printf("Gaussian soften rc=%ld\n", rc); if (rc) return 1;
    savePng(soft, "scene_soft");

    SciImage blur;                                              // 钝化掩模的模糊项（SDK 高斯）
    rc = flt.Gaussian(soft, roi, &blur, 9, 9, 1.5, 1.5);
    std::printf("Gaussian (unsharp blur term) rc=%ld\n", rc); if (rc) return 1;
    auto enh  = unsharpMask(soft, blur, 1.0);                   // 适度：λ=1.0
    auto over = unsharpMask(soft, blur, 4.0);                   // 过度：λ=4.0 → 明显 halo
    saveBuf(enh,  "edge_enhanced");
    saveBuf(over, "edge_overshoot");

    // 行剖线：row=180 横穿暗矩形左缘（c=120），窗口 [90,150]；名义灰度 亮侧180/暗侧60
    auto pSoft = getRow(soft.ImageData(), soft.Step(), 180, 90, 150);
    auto pEnh  = getRow(enh.data(),  W, 180, 90, 150);
    auto pOver = getRow(over.data(), W, 180, 90, 150);
    std::printf("edge profile row=180, cols 90..150 (edge at c=120):\n");
    profileStats("soft",      pSoft);
    profileStats("lambda1.0", pEnh);
    profileStats("lambda4.0", pOver);
    plotProfiles(pSoft, pEnh, pOver);

    // ===== 2. HDR 多曝光融合 =====
    auto rad  = makeRadiance();
    auto low  = expose(rad, 0.25, 11);
    auto mid  = expose(rad, 1.00, 22);
    auto high = expose(rad, 4.00, 33);
    saveBuf(low,  "exposure_low");
    saveBuf(mid,  "exposure_mid");
    saveBuf(high, "exposure_high");

    const std::vector<unsigned char>* exps[3] = { &low, &mid, &high };
    const double times[3] = { 0.25, 1.0, 4.0 };
    auto fused = fuseHDR(exps, times);
    saveBuf(fused, "hdr_fused");

    // 细节斑块对比度表（标准差衡量条纹细节的可见性）
    const int dR0 = 200, dR1 = 300, dC0 = 260, dC1 = 420;   // 暗区细节斑块
    const int bR0 = 60,  bR1 = 160, bC0 = 60,  bC1 = 220;   // 亮区细节斑块
    struct Item { const char* name; const unsigned char* p; };
    Item items[4] = {
        { "exposure_low (x0.25)", low.data()  },
        { "exposure_mid (x1.0) ", mid.data()  },
        { "exposure_high(x4.0) ", high.data() },
        { "hdr_fused           ", fused.data() },
    };
    std::printf("\npatch contrast (mean/std of stripe patches):\n");
    std::printf("  image                | dark patch mean/std | bright patch mean/std\n");
    std::printf("  ---------------------+---------------------+----------------------\n");
    for (auto& it : items) {
        double dm, ds, bm, bs;
        patchStats(it.p, W, dR0, dR1, dC0, dC1, &dm, &ds);
        patchStats(it.p, W, bR0, bR1, bC0, bC1, &bm, &bs);
        std::printf("  %s |   %6.1f / %6.2f   |   %6.1f / %6.2f\n", it.name, dm, ds, bm, bs);
    }

    std::printf("\nCH12 EXAMPLE OK\n");
    return 0;
}
