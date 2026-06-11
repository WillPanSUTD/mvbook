// 第 3 章 相机与镜头：离焦模糊与清晰度评价（自动对焦评价函数）
// 合成含精细结构的测试场景，用高斯模糊模拟逐级离焦，
// 调用 SciSvFocus::GetFocusScore 计算各帧清晰度得分，验证得分随 σ 单调下降。
#include "SciData.h"
#include "SciSvFilter.h"
#include "SciSvFocus.h"
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <random>
#include <vector>

static const int W = 480, H = 360;

// 合成清晰场景：条纹组（周期 2/4/6/8 px）+ 棋盘格 + 伪文字块 + 阶跃边缘 + 斜边 + 细亮线
static std::vector<unsigned char> makeScene() {
    std::vector<unsigned char> img(W * H, 150);
    auto set = [&](int r, int c, unsigned char v) {
        if (r >= 0 && r < H && c >= 0 && c < W) img[r * W + c] = v;
    };

    // 1) 四组竖条纹（类分辨率板）：周期 2,4,6,8 px，黑白交替
    const int periods[4] = { 2, 4, 6, 8 };
    for (int g = 0; g < 4; ++g) {
        int x0 = 30 + g * 110, p = periods[g];
        for (int r = 30; r < 110; ++r)
            for (int c = x0; c < x0 + 90; ++c)
                set(r, c, ((c - x0) / (p / 2 > 0 ? p / 2 : 1)) % 2 ? 230 : 30);
    }

    // 2) 4x4 px 棋盘格
    for (int r = 140; r < 220; ++r)
        for (int c = 30; c < 150; ++c)
            set(r, c, ((r / 4) + (c / 4)) % 2 ? 220 : 40);

    // 3) 伪文字块：固定种子撒布 2x3 小黑块，模拟文字纹理
    std::mt19937 rng(123);
    std::uniform_int_distribution<int> ur(140, 214), uc(180, 444);
    for (int i = 0; i < 300; ++i) {
        int r0 = ur(rng), c0 = uc(rng);
        for (int r = r0; r < r0 + 2; ++r)
            for (int c = c0; c < c0 + 3; ++c) set(r, c, 35);
    }

    // 4) 阶跃边缘：暗矩形
    for (int r = 240; r < 330; ++r)
        for (int c = 30; c < 220; ++c) set(r, c, 50);

    // 5) 斜边：45° 黑白边界
    for (int r = 240; r < 330; ++r)
        for (int c = 260; c < 450; ++c)
            set(r, c, (c - 260) > (r - 240) * 2 ? 235 : 45);

    // 6) 两条 1px 细亮线
    for (int c = 10; c < 470; ++c) set(124, c, 250);
    for (int r = 20; r < 340; ++r) set(r, 466, 250);
    return img;
}

static void savePng(SciImage& img, const char* name) {
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\cameras_and_lenses\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", path); std::exit(2); }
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

static void drawMarker(std::vector<unsigned char>& buf, int x, int y, unsigned char v) {
    for (int r = y - 2; r <= y + 2; ++r)
        for (int c = x - 2; c <= x + 2; ++c)
            if (r >= 0 && r < H && c >= 0 && c < W) buf[r * W + c] = v;
}

int main() {
    const int N = 7;
    const double sigmas[N] = { 0.0, 0.8, 1.6, 2.4, 3.2, 4.8, 6.4 };
    const int    ksize [N] = { 0,   5,   11,  15,  21,  29,  39  }; // ≈6σ 取奇数

    auto scene = makeScene();
    SciImage src(scene.data(), W, H, W, 1, SCI_IMAGE_8U);
    savePng(src, "scene_sharp");

    SciROI roi;
    SciPoint tl(0, 0), br(W - 1, H - 1);   // GenRect1 接收非 const 引用，必须用具名变量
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
            frame = &blurred;
        }
        // SCI_GRADIENT(3)：梯度法清晰度；SCI_VARIANCE(0)：灰度方差法
        rc = focus.GetFocusScore(*frame, roi, SCI_GRADIENT, &gradScore[i]);
        if (rc) { std::printf("GetFocusScore(GRADIENT, sigma=%.1f) rc=%ld\n", sigmas[i], rc); return 1; }
        rc = focus.GetFocusScore(*frame, roi, SCI_VARIANCE, &varScore[i]);
        if (rc) { std::printf("GetFocusScore(VARIANCE, sigma=%.1f) rc=%ld\n", sigmas[i], rc); return 1; }

        if (sigmas[i] == 2.4) savePng(*frame, "defocus_mid");
        if (sigmas[i] == 6.4) savePng(*frame, "defocus_heavy");
    }

    // 得分表
    std::printf("\n sigma | gradient score | variance score | grad(norm) | var(norm)\n");
    std::printf("-------+----------------+----------------+------------+----------\n");
    for (int i = 0; i < N; ++i)
        std::printf("  %4.1f | %14.4f | %14.4f | %10.4f | %9.4f\n",
                    sigmas[i], gradScore[i], varScore[i],
                    gradScore[i] / gradScore[0], varScore[i] / varScore[0]);

    // 成功判据：两条曲线均随 σ 严格单调下降（峰值在 σ=0）
    for (int i = 1; i < N; ++i) {
        if (gradScore[i] >= gradScore[i - 1]) { std::printf("gradient curve NOT monotonic at i=%d\n", i); return 3; }
        if (varScore[i]  >= varScore[i - 1])  { std::printf("variance curve NOT monotonic at i=%d\n", i); return 3; }
    }
    std::printf("both curves monotonically decreasing: OK\n");

    // 对焦响应曲线图：归一化得分 vs σ（黑=梯度法，灰=方差法）
    std::vector<unsigned char> plot(W * H, 255);
    const int PL = 50, PR = 460, PT = 40, PB = 320;     // 绘图区
    drawLine(plot, PL, PB, PR, PB, 0);                  // x 轴
    drawLine(plot, PL, PB, PL, PT, 0);                  // y 轴
    for (int i = 0; i < N; ++i) {                       // x 刻度（按 σ 等比定位）
        int x = PL + (int)(sigmas[i] / 6.4 * (PR - PL) + 0.5);
        drawLine(plot, x, PB, x, PB + 5, 0);
    }
    for (int k = 0; k <= 4; ++k) {                      // y 刻度：0, 0.25, ..., 1.0
        int y = PB - k * (PB - PT) / 4;
        drawLine(plot, PL - 5, y, PL, y, 0);
    }
    for (int pass = 0; pass < 2; ++pass) {
        const double* s = pass == 0 ? varScore : gradScore;
        unsigned char v = pass == 0 ? 140 : 0;
        int px = 0, py = 0;
        for (int i = 0; i < N; ++i) {
            int x = PL + (int)(sigmas[i] / 6.4 * (PR - PL) + 0.5);
            int y = PB - (int)(s[i] / s[0] * (PB - PT) + 0.5);
            if (i > 0) drawLine(plot, px, py, x, y, v);
            drawMarker(plot, x, y, v);
            px = x; py = y;
        }
    }
    SciImage curveImg(plot.data(), W, H, W, 1, SCI_IMAGE_8U);
    savePng(curveImg, "focus_curve");

    std::printf("CH03 EXAMPLE OK\n");
    return 0;
}
