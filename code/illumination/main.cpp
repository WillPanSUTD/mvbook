// 第 4 章 光源与照明：非均匀照明的危害与阴影补正
//
// 流程：
//   1) 合成理想均匀照明场景（背景 160，文字块/缺陷斑点/划痕 60）
//   2) 叠加渐晕增益场（径向衰减 × 横向梯度），模拟边角失光
//   3) 固定全局阈值 T=110 二值化：理想图正常、渐晕图边角大面积误判
//   4) SciSvShadingCorrection::CorrectShading（阴影补正）拉平背景后再阈值
//   5) 输出角部/中心灰度统计与误判像素数，量化矫正效果
#include "SciData.h"
#include "SciSvShadingCorrection.h"
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>

static const int W = 480, H = 360;
static const int BG = 160, FG = 60;   // 背景 / 暗目标灰度
static const int THRESH = 110;        // 固定全局阈值

static void fillRect(std::vector<unsigned char>& img, int x0, int y0, int x1, int y1, unsigned char v) {
    for (int y = y0; y <= y1; ++y)
        for (int x = x0; x <= x1; ++x)
            if (x >= 0 && x < W && y >= 0 && y < H) img[y * W + x] = v;
}

static void fillCircle(std::vector<unsigned char>& img, int cx, int cy, int r, unsigned char v) {
    for (int y = cy - r; y <= cy + r; ++y)
        for (int x = cx - r; x <= cx + r; ++x)
            if (x >= 0 && x < W && y >= 0 && y < H &&
                (x - cx) * (x - cx) + (y - cy) * (y - cy) <= r * r) img[y * W + x] = v;
}

// 2px 宽划痕（参数化步进，确定性）
static void drawLine(std::vector<unsigned char>& img, int x0, int y0, int x1, int y1, unsigned char v) {
    int steps = (int)std::ceil(std::hypot((double)(x1 - x0), (double)(y1 - y0))) * 2;
    for (int i = 0; i <= steps; ++i) {
        double t = (double)i / steps;
        int x = (int)std::lround(x0 + t * (x1 - x0));
        int y = (int)std::lround(y0 + t * (y1 - y0));
        fillRect(img, x, y, x + 1, y + 1, v);
    }
}

// 理想均匀照明场景：5 行仿文字块 + 3 个缺陷斑点 + 2 条划痕
static std::vector<unsigned char> makeIdealScene() {
    std::vector<unsigned char> img(W * H, (unsigned char)BG);
    static const int bands[5] = { 30, 80, 130, 230, 280 };
    for (int b = 0; b < 5; ++b) {
        int blk = 0;
        for (int x = 28; x + 18 <= 452; x += 28, ++blk) {
            if ((blk * 7 + b * 3) % 5 == 0) continue;   // 确定性跳块，模拟字符间隔
            fillRect(img, x, bands[b], x + 17, bands[b] + 11, (unsigned char)FG);
        }
    }
    fillCircle(img, 160, 180, 8, (unsigned char)FG);
    fillCircle(img, 60, 195, 6, (unsigned char)FG);
    fillCircle(img, 400, 320, 6, (unsigned char)FG);
    drawLine(img, 100, 200, 300, 260, (unsigned char)FG);
    drawLine(img, 380, 160, 440, 215, (unsigned char)FG);
    return img;
}

// 渐晕增益场：径向衰减（角部 -45%）× 横向梯度（0.9~1.1，模拟单侧光源偏置）
static std::vector<double> makeGainField() {
    std::vector<double> g(W * H);
    double cx = (W - 1) / 2.0, cy = (H - 1) / 2.0;
    double rmax = std::sqrt(cx * cx + cy * cy);
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
            double r = std::sqrt((x - cx) * (x - cx) + (y - cy) * (y - cy));
            double radial = 1.0 - 0.45 * (r / rmax) * (r / rmax);
            double lateral = 0.9 + 0.2 * x / (W - 1);
            g[y * W + x] = radial * lateral;
        }
    return g;
}

static std::vector<unsigned char> applyGain(const std::vector<unsigned char>& src, const std::vector<double>& gain) {
    std::vector<unsigned char> out(W * H);
    for (int i = 0; i < W * H; ++i) {
        int v = (int)std::lround(src[i] * gain[i]);
        out[i] = (unsigned char)(v < 0 ? 0 : (v > 255 ? 255 : v));
    }
    return out;
}

// 固定阈值二值化：暗于 T 的像素判为目标（255），其余为背景（0）
static std::vector<unsigned char> threshold(const std::vector<unsigned char>& src) {
    std::vector<unsigned char> out(W * H);
    for (int i = 0; i < W * H; ++i) out[i] = src[i] < THRESH ? 255 : 0;
    return out;
}

static long long diffCount(const std::vector<unsigned char>& a, const std::vector<unsigned char>& b) {
    long long n = 0;
    for (int i = 0; i < W * H; ++i) if (a[i] != b[i]) ++n;
    return n;
}

// 排除最外圈 1px 后的误判数（用于交叉验证边界行为：全图 ROI 下应与全图计数一致为 0）
static long long diffCountInterior(const std::vector<unsigned char>& a, const std::vector<unsigned char>& b) {
    long long n = 0;
    for (int y = 1; y < H - 1; ++y)
        for (int x = 1; x < W - 1; ++x)
            if (a[y * W + x] != b[y * W + x]) ++n;
    return n;
}

static double patchMean(const std::vector<unsigned char>& img, int x0, int y0, int w, int h) {
    double s = 0;
    for (int y = y0; y < y0 + h; ++y)
        for (int x = x0; x < x0 + w; ++x) s += img[y * W + x];
    return s / (w * h);
}

// 4 个角部 20x20 背景小块 + 中心 20x20 背景小块的平均灰度（位置均避开目标）
static void printPatchStats(const char* tag, const std::vector<unsigned char>& img) {
    std::printf("%-10s | TL=%6.1f TR=%6.1f BL=%6.1f BR=%6.1f | center=%6.1f\n", tag,
        patchMean(img, 4, 4, 20, 20), patchMean(img, 456, 4, 20, 20),
        patchMean(img, 4, 336, 20, 20), patchMean(img, 456, 336, 20, 20),
        patchMean(img, 230, 170, 20, 20));
}

static void save(const std::vector<unsigned char>& buf, const char* name) {
    std::vector<unsigned char> copy = buf;
    SciImage img(copy.data(), W, H, W, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\illumination\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

int main() {
    auto ideal = makeIdealScene();
    auto gain = makeGainField();
    auto vignetted = applyGain(ideal, gain);

    // 产线平场标定的参照物：对均匀白板（灰度 200）拍摄即得到纯增益场图像
    std::vector<unsigned char> blank(W * H, 200);
    auto flatRef = applyGain(blank, gain);

    save(ideal, "scene_ideal");
    save(vignetted, "scene_vignetted");
    save(flatRef, "flat_reference");

    auto thIdeal = threshold(ideal);
    auto thVig = threshold(vignetted);
    save(thIdeal, "thresh_ideal");
    save(thVig, "thresh_vignetted");

    // SDK 阴影补正：correctionMethod=2（阴影补正）自行估计背景并拉平，
    // 无需平场参照图；direction=0 同时处理 XY 两个方向的渐变。
    std::vector<unsigned char> buf = vignetted;
    SciImage src(buf.data(), W, H, W, 1, SCI_IMAGE_8U);
    SciROI roi;
    SciPoint tl(0, 0), br(W, H);   // GenRect1 的右下端点为排他语义，传 (W,H) 才覆盖整幅图
    roi.GenRect1(tl, br);          // GenRect1 接收非 const 引用，必须用具名变量
    SCIMV::SciSvShadingCorrection sc;
    SciImage dst;
    long rc = sc.CorrectShading(src, roi,
        2,      // lightOrDark=2：明暗都保留（只拉平背景）
        1.0,    // gain：增益 1 倍，不额外放大对比
        15,     // extractSize：抽取大小，略大于目标块尺寸（文字块宽 18px）
        2,      // correctionMethod=2：阴影补正
        0,      // filterValue：不排除干扰灰度
        0,      // direction=0：XY 两个方向
        5,      // filterkernelSize：背景估计滤波核
        &dst);
    std::printf("CorrectShading rc=%ld\n", rc);
    if (rc != 0 || dst.ImageData() == nullptr) std::exit(1);

    std::vector<unsigned char> corrected(W * H);
    unsigned char* p = dst.ImageData();
    int step = dst.Step();
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) corrected[y * W + x] = p[y * step + x];
    save(corrected, "scene_corrected");

    auto thCor = threshold(corrected);
    save(thCor, "thresh_corrected");

    std::printf("\n== 4 角与中心 20x20 背景块平均灰度 ==\n");
    printPatchStats("ideal", ideal);
    printPatchStats("vignetted", vignetted);
    printPatchStats("corrected", corrected);

    std::printf("\n== 固定阈值 T=%d 的误判像素数（相对 thresh_ideal，全图 %d 像素）==\n", THRESH, W * H);
    std::printf("%-18s 全图 %6lld | 去除1px边界 %6lld\n", "thresh_ideal",
        diffCount(thIdeal, thIdeal), diffCountInterior(thIdeal, thIdeal));
    std::printf("%-18s 全图 %6lld | 去除1px边界 %6lld\n", "thresh_vignetted",
        diffCount(thVig, thIdeal), diffCountInterior(thVig, thIdeal));
    std::printf("%-18s 全图 %6lld | 去除1px边界 %6lld\n", "thresh_corrected",
        diffCount(thCor, thIdeal), diffCountInterior(thCor, thIdeal));

    std::printf("\nCH04 EXAMPLE OK\n");
    return 0;
}
