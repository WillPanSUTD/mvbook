// 第 3 章 相机与镜头：离焦模糊与清晰度评价（自动对焦评价函数）
// 实拍工业样本：工业继电器丝印图（Steger, Ulrich & Wiedemann 2018 / MVTec HALCON 配套样例 print_inspection/relay_01.png）
// 用高斯模糊模拟逐级离焦，调用 SciSvFocus::GetFocusScore 计算各帧清晰度得分，验证得分随 σ 单调下降。
#pragma warning(disable : 4828)
#include "SciData.h"
#include "SciSvFilter.h"
#include "SciSvFocus.h"
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>

static void savePng(SciImage& img, const char* name) {
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\cameras_and_lenses\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", path); std::exit(2); }
}

// 修补 SciSvFilter::Gaussian 最右 2 列边界异常
static void fixRightBorder(SciImage& img) {
    int w = img.Width(), h = img.Height(), st = img.Step();
    unsigned char* p = img.ImageData();
    if (!p || w < 4) return;
    for (int r = 0; r < h; ++r) {
        p[r * st + w - 2] = p[r * st + w - 3];
        p[r * st + w - 1] = p[r * st + w - 3];
    }
}

static void drawLine(std::vector<unsigned char>& buf, int w, int h, int x0, int y0, int x1, int y1, unsigned char v) {
    int dx = std::abs(x1 - x0), sx = x0 < x1 ? 1 : -1;
    int dy = -std::abs(y1 - y0), sy = y0 < y1 ? 1 : -1;
    int err = dx + dy;
    for (;;) {
        if (x0 >= 0 && x0 < w && y0 >= 0 && y0 < h) buf[y0 * w + x0] = v;
        if (x0 == x1 && y0 == y1) break;
        int e2 = 2 * err;
        if (e2 >= dy) { err += dy; x0 += sx; }
        if (e2 <= dx) { err += dx; y0 += sy; }
    }
}

static void drawMarker(std::vector<unsigned char>& buf, int w, int h, int x, int y, unsigned char v) {
    for (int r = y - 2; r <= y + 2; ++r)
        for (int c = x - 2; c <= x + 2; ++c)
            if (r >= 0 && r < h && c >= 0 && c < w) buf[r * w + c] = v;
}

int main() {
    const int N = 7;
    const double sigmas[N] = { 0.0, 0.8, 1.6, 2.4, 3.2, 4.8, 6.4 };
    const int    ksize [N] = { 0,   5,   11,  15,  21,  29,  39  };

    SciImage src;
    if (!src.ReadImage("sample\\halcon_relay.png") || src.ImageData() == nullptr) {
        std::printf("ReadImage sample\\halcon_relay.png failed\n");
        return 1;
    }
    const int W = src.Width(), H = src.Height();
    savePng(src, "scene_sharp");

    SciROI roi;
    SciPoint tl(0, 0), br(W - 1, H - 1);
    roi.GenRect1(tl, br);

    SCIMV::SciSvFilter filter;
    SCIMV::SciSvFocus focus;
    double gradScore[N], varScore[N];
    long rc;

    for (int i = 0; i < N; ++i) {
        SciImage blurred;
        SciImage* frame = &src;
        if (i > 0) {
            rc = filter.Gaussian(src, roi, &blurred, ksize[i], ksize[i], sigmas[i], sigmas[i]);
            if (rc) { std::printf("Gaussian(sigma=%.1f) rc=%ld\n", sigmas[i], rc); return 1; }
            fixRightBorder(blurred);
            frame = &blurred;
        }
        rc = focus.GetFocusScore(*frame, roi, SCI_GRADIENT, &gradScore[i]);
        if (rc) { std::printf("GetFocusScore(GRADIENT, sigma=%.1f) rc=%ld\n", sigmas[i], rc); return 1; }
        rc = focus.GetFocusScore(*frame, roi, SCI_VARIANCE, &varScore[i]);
        if (rc) { std::printf("GetFocusScore(VARIANCE, sigma=%.1f) rc=%ld\n", sigmas[i], rc); return 1; }

        if (sigmas[i] == 2.4) savePng(*frame, "defocus_mid");
        if (sigmas[i] == 6.4) savePng(*frame, "defocus_heavy");
    }

    std::printf("sample: halcon_relay.png (%dx%d)\n", W, H);
    std::printf("\n sigma | gradient score | variance score | grad(norm) | var(norm)\n");
    std::printf("-------+----------------+----------------+------------+----------\n");
    for (int i = 0; i < N; ++i)
        std::printf("  %4.1f | %14.4f | %14.4f | %10.4f | %9.4f\n",
                    sigmas[i], gradScore[i], varScore[i],
                    gradScore[i] / gradScore[0], varScore[i] / varScore[0]);

    for (int i = 1; i < N; ++i) {
        if (gradScore[i] >= gradScore[i - 1]) { std::printf("gradient curve NOT monotonic at i=%d\n", i); return 3; }
        if (varScore[i]  >= varScore[i - 1])  { std::printf("variance curve NOT monotonic at i=%d\n", i); return 3; }
    }
    std::printf("both curves monotonically decreasing: OK\n");

    std::vector<unsigned char> plot(W * H, 255);
    const int PL = 50, PR = 460, PT = 40, PB = 320;
    drawLine(plot, W, H, PL, PB, PR, PB, 0);
    drawLine(plot, W, H, PL, PB, PL, PT, 0);
    for (int i = 0; i < N; ++i) {
        int x = PL + (int)(sigmas[i] / 6.4 * (PR - PL) + 0.5);
        drawLine(plot, W, H, x, PB, x, PB + 5, 0);
    }
    for (int k = 0; k <= 4; ++k) {
        int y = PB - k * (PB - PT) / 4;
        drawLine(plot, W, H, PL - 5, y, PL, y, 0);
    }
    for (int pass = 0; pass < 2; ++pass) {
        const double* s = pass == 0 ? varScore : gradScore;
        unsigned char v = pass == 0 ? 140 : 0;
        int px = 0, py = 0;
        for (int i = 0; i < N; ++i) {
            int x = PL + (int)(sigmas[i] / 6.4 * (PR - PL) + 0.5);
            int y = PB - (int)(s[i] / s[0] * (PB - PT) + 0.5);
            if (i > 0) drawLine(plot, W, H, px, py, x, y, v);
            drawMarker(plot, W, H, x, y, v);
            px = x; py = y;
        }
    }
    SciImage curveImg(plot.data(), W, H, W, 1, SCI_IMAGE_8U);
    savePng(curveImg, "focus_curve");

    std::printf("CH03 EXAMPLE OK\n");
    return 0;
}
