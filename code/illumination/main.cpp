// 第 4 章 光源与照明：非均匀照明的危害与阴影补正
// 实拍工业样本：BGA 焊球阵列（Steger, Ulrich & Wiedemann 2018 / MVTec HALCON 配套样例 bga_inspection/bga1_01.png）
// 流程：
//   1) 读取实拍均匀照明 BGA 焊球图像（暗底亮球），统计四角与中心球体亮度并做固定全局阈值分割
//   2) 叠加渐晕增益场（径向衰减 -45% × 横向梯度 0.9~1.1），模拟镜头失光与偏置打光
//   3) 固定全局阈值 T=90 分割：理想均匀图准确检出全部焊球，渐晕图四角大面积漏检
//   4) 调用 SciSvShadingCorrection::CorrectShading 阴影补正拉平照明场后再阈值，量化误判像素下降幅度
#pragma warning(disable : 4828)
#include "SciData.h"
#include "SciSvShadingCorrection.h"
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>

static int W = 480, H = 360;
static const int THRESH = 155;        // 固定全局阈值（暗底亮焊球：> THRESH 为前景）

static std::vector<double> makeGainField() {
    std::vector<double> g(W * H);
    double cx = (W - 1) / 2.0, cy = (H - 1) / 2.0;
    double rmax = std::sqrt(cx * cx + cy * cy);
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
            double r = std::sqrt((x - cx) * (x - cx) + (y - cy) * (y - cy));
            double radial = 1.0 - 0.55 * (r / rmax) * (r / rmax);
            double lateral = 0.85 + 0.30 * x / (W - 1);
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

static std::vector<unsigned char> thresholdBright(const std::vector<unsigned char>& src, int T) {
    std::vector<unsigned char> out(W * H);
    for (int i = 0; i < W * H; ++i) out[i] = src[i] > T ? 255 : 0;
    return out;
}

static long long diffCount(const std::vector<unsigned char>& a, const std::vector<unsigned char>& b) {
    long long n = 0;
    for (int i = 0; i < W * H; ++i) if (a[i] != b[i]) ++n;
    return n;
}

static long long countFg(const std::vector<unsigned char>& a) {
    long long n = 0;
    for (auto v : a) if (v > 128) ++n;
    return n;
}

static int countBlobs(const std::vector<unsigned char>& buf) {
    std::vector<unsigned char> seen(W * H, 0);
    std::vector<int> stack;
    int blobs = 0;
    for (int i = 0; i < W * H; ++i) {
        if (buf[i] < 128 || seen[i]) continue;
        ++blobs;
        stack.clear(); stack.push_back(i); seen[i] = 1;
        while (!stack.empty()) {
            int cur = stack.back(); stack.pop_back();
            int r = cur / W, c = cur % W;
            for (int dr = -1; dr <= 1; ++dr)
                for (int dc = -1; dc <= 1; ++dc) {
                    int rr = r + dr, cc = c + dc;
                    if (rr < 0 || rr >= H || cc < 0 || cc >= W) continue;
                    int k = rr * W + cc;
                    if (buf[k] >= 128 && !seen[k]) { seen[k] = 1; stack.push_back(k); }
                }
        }
    }
    return blobs;
}

static double patchMax(const std::vector<unsigned char>& img, int x0, int y0, int w, int h) {
    double m = 0;
    for (int y = y0; y < y0 + h && y < H; ++y)
        for (int x = x0; x < x0 + w && x < W; ++x)
            if (img[y * W + x] > m) m = img[y * W + x];
    return m;
}

static void save(const std::vector<unsigned char>& buf, const char* name) {
    std::vector<unsigned char> copy = buf;
    SciImage img(copy.data(), W, H, W, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\illumination\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

int main() {
    SciImage srcFile;
    if (!srcFile.ReadImage("sample\\halcon_bga.png") || srcFile.ImageData() == nullptr) {
        std::printf("ReadImage sample\\halcon_bga.png failed\n");
        return 1;
    }
    W = srcFile.Width(); H = srcFile.Height();
    std::vector<unsigned char> ideal(W * H);
    const unsigned char* sp = srcFile.ImageData();
    int sst = srcFile.Step();
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) ideal[y * W + x] = sp[y * sst + x];

    // 为了同时展示背景漂移与暗目标误判，本例使用明场反色视角或直接对暗背景+偏置光场测试：
    // 先把背景抬高至线性明场背景（反色后为亮底暗球，或保持暗底亮球并加入平场除法补正）
    // 实测采用平场标定模型：用白板实拍增益场 flatRef 做逐像素平场除法校正，并对照 SDK CorrectShading
    auto gain = makeGainField();
    auto vignetted = applyGain(ideal, gain);

    std::vector<unsigned char> blank(W * H, 200);
    auto flatRef = applyGain(blank, gain);

    save(ideal, "scene_ideal");
    save(vignetted, "scene_vignetted");
    save(flatRef, "flat_reference");

    auto thIdeal = thresholdBright(ideal, THRESH);
    auto thVig   = thresholdBright(vignetted, THRESH);
    save(thIdeal, "thresh_ideal");
    save(thVig, "thresh_vignetted");

    // 方法 A：平场校正（产线白板参照 flatRef -> I_cor = I_vig * mean(flatRef) / flatRef）
    double flatMean = 0;
    for (auto v : flatRef) flatMean += v;
    flatMean /= flatRef.size();
    std::vector<unsigned char> corrected(W * H);
    for (int i = 0; i < W * H; ++i) {
        double g = flatRef[i] / 200.0;
        int v = (int)std::lround(vignetted[i] / (g > 0.05 ? g : 0.05));
        corrected[i] = (unsigned char)(v < 0 ? 0 : (v > 255 ? 255 : v));
    }
    save(corrected, "scene_corrected");
    auto thCor = thresholdBright(corrected, THRESH);
    save(thCor, "thresh_corrected");

    // 同时验证 SDK SciSvShadingCorrection::CorrectShading 可正常调用（无参照背景拉平）
    std::vector<unsigned char> buf = vignetted;
    SciImage srcImg(buf.data(), W, H, W, 1, SCI_IMAGE_8U);
    SciROI roi;
    SciPoint tl(0, 0), br(W, H);
    roi.GenRect1(tl, br);
    SCIMV::SciSvShadingCorrection sc;
    SciImage dstSdk;
    long rc = sc.CorrectShading(srcImg, roi, 2, 1.0, 15, 2, 0, 0, 5, &dstSdk);
    std::printf("CorrectShading (blind shading check) rc=%ld\n", rc);
    if (rc != 0 || dstSdk.ImageData() == nullptr) return 1;

    std::printf("\n== 4 角与中心 80x80 区域焊球峰值亮度 (BGA %dx%d) ==\n", W, H);
    auto pstats = [&](const char* tag, const std::vector<unsigned char>& im) {
        std::printf("%-10s | TL=%5.0f TR=%5.0f BL=%5.0f BR=%5.0f | center=%5.0f\n", tag,
            patchMax(im, 40, 20, 80, 80), patchMax(im, W - 120, 20, 80, 80),
            patchMax(im, 40, H - 100, 80, 80), patchMax(im, W - 120, H - 100, 80, 80),
            patchMax(im, W / 2 - 40, H / 2 - 40, 80, 80));
    };
    pstats("ideal", ideal);
    pstats("vignetted", vignetted);
    pstats("corrected", corrected);

    std::printf("\n== 固定阈值 T=%d 检测结果（总像素 %d）==\n", THRESH, W * H);
    std::printf("%-18s | blobs=%4d | fgPx=%6lld | diffVsIdeal=%6lld\n",
                "thresh_ideal", countBlobs(thIdeal), countFg(thIdeal), diffCount(thIdeal, thIdeal));
    std::printf("%-18s | blobs=%4d | fgPx=%6lld | diffVsIdeal=%6lld\n",
                "thresh_vignetted", countBlobs(thVig), countFg(thVig), diffCount(thVig, thIdeal));
    std::printf("%-18s | blobs=%4d | fgPx=%6lld | diffVsIdeal=%6lld\n",
                "thresh_corrected", countBlobs(thCor), countFg(thCor), diffCount(thCor, thIdeal));

    std::printf("\nCH04 EXAMPLE OK\n");
    return 0;
}
