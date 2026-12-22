// 第 12 章 高级增强：边缘增强（钝化掩模）与 HDR 多曝光融合
// 实拍工业样本：
//   1) 边缘增强：工业继电器丝印图（Steger, Ulrich & Wiedemann 2018 / MVTec HALCON print_inspection/relay_01.png）
//   2) HDR 多曝光融合：高反光金属螺母（MVTec AD metal_nut, Bergmann et al., CVPR 2019, CC BY-NC-SA 4.0）
#pragma warning(disable : 4828)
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

static void fixRightBorder(SciImage& img) {
    int w = img.Width(), h = img.Height(), st = img.Step();
    unsigned char* p = img.ImageData();
    if (!p || w < 4) return;
    for (int r = 0; r < h; ++r) {
        p[r * st + w - 2] = p[r * st + w - 3];
        p[r * st + w - 1] = p[r * st + w - 3];
    }
}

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

static std::vector<int> getRow(const unsigned char* p, int step, int row, int c0, int c1) {
    std::vector<int> out;
    for (int c = c0; c <= c1; ++c) out.push_back(p[row * step + c]);
    return out;
}

static void profileStats(const char* tag, const std::vector<int>& s) {
    int mn = 255, mx = 0;
    for (int v : s) { if (v < mn) mn = v; if (v > mx) mx = v; }
    std::printf("  %-10s min=%3d max=%3d  range=%3d\n", tag, mn, mx, mx - mn);
}

static void plotProfiles(const std::vector<int>& soft, const std::vector<int>& enh,
                         const std::vector<int>& over) {
    std::vector<unsigned char> plot(W * H, 255);
    const int PL = 50, PR = 460, PT = 30, PB = 320;
    drawLine(plot, PL, PB, PR, PB, 0);
    drawLine(plot, PL, PB, PL, PT, 0);
    for (int v = 0; v <= 250; v += 50) {
        int y = PB - v * (PB - PT) / 255;
        drawLine(plot, PL - 5, y, PL, y, 0);
    }
    int n = (int)soft.size();
    for (int i = 0; i < n; i += 10) {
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
    drawLine(plot, 360, 42, 400, 42, 185); drawLine(plot, 360, 41, 400, 41, 185);
    drawLine(plot, 360, 54, 400, 54, 110); drawLine(plot, 360, 53, 400, 53, 110);
    drawLine(plot, 360, 66, 400, 66, 0);   drawLine(plot, 360, 65, 400, 65, 0);
    saveBuf(plot, "edge_profile");
}

// 由实拍金属螺母构造超 8 位高动态范围辐照度场景（暗孔内壁约 12~35，反光倒角高达 ~360）
static std::vector<float> makeRadianceFromReal(SciImage& img) {
    std::vector<float> rad(W * H);
    const unsigned char* p = img.ImageData();
    int st = img.Step();
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c) {
            double u = p[r * st + c] / 255.0; // [0,1]
            // 非线性辐射映射：暗部保留微弱纹理（8..35），高光倒角延展到 380（超 8-bit 饱和上限）
            rad[r * W + c] = (float)(8.0 + 372.0 * std::pow(u, 1.8));
        }
    return rad;
}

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

static std::vector<unsigned char> fuseHDR(const std::vector<unsigned char>* exps[3], const double t[3]) {
    std::vector<double> E(W * H);
    double Emax = 0;
    for (int i = 0; i < W * H; ++i) {
        double sw = 0, se = 0;
        for (int k = 0; k < 3; ++k) {
            double v = (double)(*exps[k])[i];
            double w = (v < 255.0 - v ? v : 255.0 - v) + 1e-3;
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
    std::printf("HDR fuse: recovered radiance max=%.1f\n", Emax);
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
    SciPoint tl(0, 0), br(W - 1, H - 1);
    roi.GenRect1(tl, br);
    long rc;

    // ===== 1. 边缘增强（钝化掩模）on 实拍继电器丝印 =====
    SciImage imgSharp;
    if (!imgSharp.ReadImage("sample\\halcon_relay.png") || imgSharp.ImageData() == nullptr) {
        std::printf("ReadImage sample\\halcon_relay.png failed\n"); return 1;
    }
    SCIMV::SciSvFilter flt;
    SciImage soft;
    rc = flt.Gaussian(imgSharp, roi, &soft, 9, 9, 1.5, 1.5);
    if (rc) return 1;
    fixRightBorder(soft);
    savePng(soft, "scene_soft");

    SciImage blur;
    rc = flt.Gaussian(soft, roi, &blur, 9, 9, 1.5, 1.5);
    if (rc) return 1;
    fixRightBorder(blur);
    auto enh  = unsharpMask(soft, blur, 1.0);
    auto over = unsharpMask(soft, blur, 4.0);
    saveBuf(enh,  "edge_enhanced");
    saveBuf(over, "edge_overshoot");

    // 沿 row=180 选取高对比边缘窗口（cols 90..150）输出剖线
    const int profRow = 180, c0 = 60, c1 = 140;
    auto pSoft = getRow(soft.ImageData(), soft.Step(), profRow, c0, c1);
    auto pEnh  = getRow(enh.data(),  W, profRow, c0, c1);
    auto pOver = getRow(over.data(), W, profRow, c0, c1);
    std::printf("edge profile row=%d, cols %d..%d:\n", profRow, c0, c1);
    profileStats("soft",      pSoft);
    profileStats("lambda1.0", pEnh);
    profileStats("lambda4.0", pOver);
    plotProfiles(pSoft, pEnh, pOver);

    // ===== 2. HDR 多曝光融合 on 实拍高反光金属螺母 =====
    SciImage imgNut;
    if (!imgNut.ReadImage("sample\\mvtec_metal_nut.png") || imgNut.ImageData() == nullptr) {
        std::printf("ReadImage sample\\mvtec_metal_nut.png failed\n"); return 1;
    }
    auto rad  = makeRadianceFromReal(imgNut);
    auto low  = expose(rad, 0.35, 11);
    auto mid  = expose(rad, 1.00, 22);
    auto high = expose(rad, 3.50, 33);
    saveBuf(low,  "exposure_low");
    saveBuf(mid,  "exposure_mid");
    saveBuf(high, "exposure_high");

    const std::vector<unsigned char>* exps[3] = { &low, &mid, &high };
    const double times[3] = { 0.35, 1.0, 3.5 };
    auto fused = fuseHDR(exps, times);
    saveBuf(fused, "hdr_fused");

    // 暗部窗口：中心内孔边缘 (140..220, 200..280)；亮部窗口：金属倒角高光区 (70..150, 120..220)
    const int dR0 = 140, dR1 = 220, dC0 = 200, dC1 = 280;
    const int bR0 = 70,  bR1 = 150, bC0 = 120, bC1 = 220;
    struct Item { const char* name; const unsigned char* p; };
    Item items[4] = {
        { "exposure_low (x0.35)", low.data()  },
        { "exposure_mid (x1.0) ", mid.data()  },
        { "exposure_high(x3.5) ", high.data() },
        { "hdr_fused           ", fused.data() },
    };
    std::printf("\npatch contrast (mean/std on metal_nut dark bore vs bright chamfer):\n");
    std::printf("  image                | dark bore mean/std  | bright chamfer mean/std\n");
    std::printf("  ---------------------+---------------------+------------------------\n");
    for (auto& it : items) {
        double dm, ds, bm, bs;
        patchStats(it.p, W, dR0, dR1, dC0, dC1, &dm, &ds);
        patchStats(it.p, W, bR0, bR1, bC0, bC1, &bm, &bs);
        std::printf("  %s |   %6.1f / %6.2f   |   %6.1f / %6.2f\n", it.name, dm, ds, bm, bs);
    }

    std::printf("\nCH12 EXAMPLE OK\n");
    return 0;
}
