#include "SciData.h"
#include "SciSvBrightness.h"
#include "SciSvHistEqualize.h"
#include "SciSvHistogram.h"
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <random>
#include <vector>

static const int W = 480, H = 360;
static const double PI = 3.14159265358979323846;

// 真实低对比工业件（金属凹陷盖件）的灰度区间：实测自然占据 [3, 92]
static const int GMIN = 3, GMAX = 92;

// 平坦暗背景测量区（用于对比线性拉伸与均衡化对平坦区噪声的放大）
static const int FP_C0 = 10,  FP_R0 = 10,  FP_C1 = 110, FP_R1 = 70;
// 暗调/亮调测量区（用于伽马校正前后均值对比）
static const int SH_C0 = 135, SH_R0 = 105, SH_C1 = 165, SH_R1 = 135;   // 偏暗金属边沿区
static const int HL_C0 = 320, HL_R0 = 160, HL_C1 = 385, HL_R1 = 230;   // 亮金属曲面区

static unsigned char clamp8(double v) {
    return (unsigned char)(v < 0 ? 0 : (v > 255 ? 255 : v + 0.5));
}

// 读取真实低对比工业样图（480×360 8U 灰度，自然低照度采集，灰度落在 [3, 92]）
static std::vector<unsigned char> loadScene() {
    SciImage src;
    if (!src.ReadImage("sample\\metal_dent_lowcontrast.png") || src.Width() != W || src.Height() != H) {
        std::printf("load sample\\metal_dent_lowcontrast.png failed (%dx%d)\n", src.Width(), src.Height());
        std::exit(2);
    }
    std::vector<unsigned char> img(W * H);
    const unsigned char* p = src.ImageData();
    int step = src.Step();
    int ch = src.Channels();
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c)
            img[r * W + c] = p[r * step + c * ch];
    return img;
}

static void save(const std::vector<unsigned char>& buf, const char* name) {
    std::vector<unsigned char> copy = buf;
    SciImage img(copy.data(), W, H, W, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\gray_transforms_histograms\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

static void saveSci(SciImage& img, const char* name) {
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\gray_transforms_histograms\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

// SciVar 数值读取：直方图 bin 计数按文档为 int，但稳妥起见两种类型都尝试
static long varToCount(const SciVar& v) {
    long x = v.L();
    if (x == 0) {
        double d = v.D();
        if (d != 0) x = (long)(d + 0.5);
    }
    return x;
}

// 用 SDK 直方图统计 API 取全图统计量 + 256 bin 计数
struct Stats {
    double avg, std;            // avg 来自 SDK；std 为手工像素标准差（见下方说明）
    int mn, mx, med;
    std::vector<long> hist;
};
static Stats calcStats(SciImage& img, const char* tag) {
    // 注意：GenRect1 全图 ROI 在 CaculateHist 中按半开区间处理（少计最后一行/列），
    // 文档约定"ROI 为空时即为整张图像"，故此处用默认构造的 UNDEF ROI 统计全图
    SciROI roiUndef;
    SCIMV::SciSvHistogram histOp;
    SciVarArray histData, histRange;
    Stats s; s.avg = s.std = 0; s.mn = s.mx = s.med = 0;
    double stdSDK = 0;
    int normV = 0, total = 0;
    // type=4：自定义 bin 数；nBins=256 即每个灰度阶一个 bin
    long rc = histOp.CaculateHist(img, roiUndef, 0, 255, 4, 256, &histData, &histRange,
                                  &s.avg, &stdSDK, &s.mn, &s.mx, &s.med, &normV, &total);
    std::printf("CaculateHist(%s) rc=%ld bins=%d\n", tag, rc, histData.Length());
    if (rc != 0 || histData.Length() != 256) std::exit(1);
    long sum = 0;
    s.hist.resize(256);
    for (int i = 0; i < 256; ++i) { s.hist[i] = varToCount(histData[i]); sum += s.hist[i]; }
    if (sum != (long)W * H || total != W * H) {
        std::printf("histogram sum %ld / pixelTotal %d != %d\n", sum, total, W * H);
        std::exit(1);
    }
    // SDK 的 stdValue 是"直方图数据（bin 计数）"的标准差而非像素灰度标准差
    //（实测原图返回 158.27，超出 8U 像素标准差上限 127.5），灰度标准差由直方图自算
    double m = 0, m2 = 0;
    for (int i = 0; i < 256; ++i) { m += (double)i * s.hist[i]; m2 += (double)i * i * s.hist[i]; }
    m /= sum; m2 /= sum;
    s.std = std::sqrt(m2 - m * m);
    std::printf("  [%-9s] mean=%.2f std=%.2f min=%d max=%d median=%d (SDK stdValue=%.2f: bin 计数的标准差)\n",
                tag, s.avg, s.std, s.mn, s.mx, s.med, stdSDK);
    return s;
}

// 把 256 bin 直方图画成柱状图（白底黑柱，带坐标轴与刻度），与前章曲线绘制同一思路
static void drawHistImage(const std::vector<long>& hist, const char* name) {
    const int PL = 48, PR = 432, PB = 330, PT = 20;   // 绘图区，384px 宽 = 每 bin 1.5px
    std::vector<unsigned char> plot(W * H, 255);
    long maxCnt = 1;
    for (long v : hist) if (v > maxCnt) maxCnt = v;
    for (int b = 0; b < 256; ++b) {
        if (hist[b] <= 0) continue;
        int x0 = PL + b * (PR - PL) / 256;
        int x1 = PL + (b + 1) * (PR - PL) / 256;
        if (x1 <= x0) x1 = x0 + 1;
        int hbar = (int)((double)hist[b] / maxCnt * (PB - PT));
        if (hbar < 1) hbar = 1;                       // 非零 bin 至少 1px，便于看清占据区间
        for (int x = x0; x < x1; ++x)
            for (int y = PB - hbar; y < PB; ++y) plot[y * W + x] = 40;
    }
    for (int x = PL; x <= PR; ++x) plot[PB * W + x] = 0;            // x 轴
    for (int y = PT; y <= PB; ++y) plot[y * W + PL] = 0;            // y 轴
    int ticks[5] = { 0, 64, 128, 192, 255 };
    for (int t = 0; t < 5; ++t) {
        int x = PL + ticks[t] * (PR - PL) / 256;
        for (int y = PB; y <= PB + 6; ++y) plot[y * W + x] = 0;     // 灰度刻度
    }
    save(plot, name);
}

// 矩形区域均值/标准差（data 可来自本地缓冲或 SDK 输出图像）
static void patchStats(const unsigned char* data, int step,
                       int c0, int r0, int c1, int r1, double* mean, double* sd) {
    double s = 0, s2 = 0; int n = 0;
    for (int r = r0; r <= r1; ++r)
        for (int c = c0; c <= c1; ++c) { double v = data[r * step + c]; s += v; s2 += v * v; ++n; }
    *mean = s / n;
    *sd = std::sqrt(s2 / n - (*mean) * (*mean));
}

int main() {
    // 默认构造的 SciROI 为 UNDEF（空），SDK 约定即整张图像。
    // 注意不要用 GenRect1((0,0),(W-1,H-1))：实测该矩形按半开区间处理，最后一行/列不被处理
    SciROI roi;

    // ---------- 1. 低对比场景 + 处理前直方图 ----------
    auto sceneBuf = loadScene();
    save(sceneBuf, "scene_lowcontrast");
    SciImage scene(sceneBuf.data(), W, H, W, 1, SCI_IMAGE_8U);
    Stats stOrig = calcStats(scene, "original");
    if (stOrig.mn != GMIN || stOrig.mx != GMAX) {
        std::printf("scene gray range [%d,%d] != expected [%d,%d]\n",
                    stOrig.mn, stOrig.mx, GMIN, GMAX);
        return 1;
    }
    drawHistImage(stOrig.hist, "hist_before");

    // ---------- 2. 线性拉伸 [90,150] -> [0,255]（SDK LineStretchHist） ----------
    SCIMV::SciSvHistEqualize eq;
    SciImage stretched;
    // lineStretchMethod=1 截断式线性拉伸；截断百分比取 0 即按 [minGray,maxGray]=[90,150] 拉伸到 [0,255]
    //（method=0 实测对本图不做任何变换，疑似 SDK 缺陷，故采用 method=1）
    long rc = eq.LineStretchHist(scene, roi, 1, 0.0, 0.0, GMIN, GMAX, &stretched);
    std::printf("LineStretchHist rc=%ld\n", rc); if (rc) return 1;
    stretched = stretched.DeepCopy();   // 避免后续同实例调用复写内部缓冲
    saveSci(stretched, "stretched");
    Stats stStretch = calcStats(stretched, "stretched");
    drawHistImage(stStretch.hist, "hist_stretched");
    // 与手工 LUT 对照：s = (r-90)*255/60，验证 SDK 拉伸即查找表点运算
    {
        const unsigned char* d = stretched.ImageData();
        int step = stretched.Step();
        int maxDiff = 0, mr = 0, mc = 0;
        long nDiff = 0;
        for (int r = 0; r < H; ++r)
            for (int c = 0; c < W; ++c) {
                int expect = clamp8((sceneBuf[r * W + c] - GMIN) * 255.0 / (GMAX - GMIN));
                int diff = std::abs((int)d[r * step + c] - expect);
                if (diff > 1) ++nDiff;
                if (diff > maxDiff) { maxDiff = diff; mr = r; mc = c; }
            }
        std::printf("LineStretchHist vs manual LUT: max abs diff = %d at (r=%d,c=%d) in=%d sdk=%d expect=%d; pixels with diff>1: %ld\n",
                    maxDiff, mr, mc, sceneBuf[mr * W + mc], d[mr * step + mc],
                    clamp8((sceneBuf[mr * W + mc] - GMIN) * 255.0 / (GMAX - GMIN)), nDiff);
    }

    // ---------- 3. 伽马校正（SDK AdjustGamma，作用于拉伸后的全色调图） ----------
    SCIMV::SciSvBrightness bright;
    // 先用 0..255 灰度斜坡探测 SDK 的伽马方向约定
    {
        std::vector<unsigned char> rampBuf(256 * 16);
        for (int r = 0; r < 16; ++r)
            for (int c = 0; c < 256; ++c) rampBuf[r * 256 + c] = (unsigned char)c;
        SciImage ramp(rampBuf.data(), 256, 16, 256, 1, SCI_IMAGE_8U);
        SciROI rampRoi;                       // UNDEF ROI = 整张图
        SciImage rampOut;
        rc = bright.AdjustGamma(ramp, rampRoi, 0.5f, &rampOut);
        std::printf("AdjustGamma(ramp,0.5) rc=%ld\n", rc); if (rc) return 1;
        const unsigned char* d = rampOut.ImageData();
        std::printf("gamma=0.5 mapping probe: 64->%d 128->%d 192->%d "
                    "(>input 表示 s=255*(r/255)^gamma 约定)\n",
                    d[8 * rampOut.Step() + 64], d[8 * rampOut.Step() + 128],
                    d[8 * rampOut.Step() + 192]);
    }
    SciImage gamma05, gamma20;
    rc = bright.AdjustGamma(stretched, roi, 0.5f, &gamma05);
    std::printf("AdjustGamma(0.5) rc=%ld\n", rc); if (rc) return 1;
    gamma05 = gamma05.DeepCopy();       // 独立拷贝，防止第二次 AdjustGamma 覆写缓冲
    rc = bright.AdjustGamma(stretched, roi, 2.0f, &gamma20);
    std::printf("AdjustGamma(2.0) rc=%ld\n", rc); if (rc) return 1;
    gamma20 = gamma20.DeepCopy();
    saveSci(gamma05, "gamma05");
    saveSci(gamma20, "gamma20");
    {
        double m, s;
        patchStats(stretched.ImageData(), stretched.Step(), SH_C0, SH_R0, SH_C1, SH_R1, &m, &s);
        std::printf("shadow patch mean: stretched=%.1f", m);
        patchStats(gamma05.ImageData(), gamma05.Step(), SH_C0, SH_R0, SH_C1, SH_R1, &m, &s);
        std::printf(" gamma0.5=%.1f", m);
        patchStats(gamma20.ImageData(), gamma20.Step(), SH_C0, SH_R0, SH_C1, SH_R1, &m, &s);
        std::printf(" gamma2.0=%.1f\n", m);
        patchStats(stretched.ImageData(), stretched.Step(), HL_C0, HL_R0, HL_C1, HL_R1, &m, &s);
        std::printf("highlight patch mean: stretched=%.1f", m);
        patchStats(gamma05.ImageData(), gamma05.Step(), HL_C0, HL_R0, HL_C1, HL_R1, &m, &s);
        std::printf(" gamma0.5=%.1f", m);
        patchStats(gamma20.ImageData(), gamma20.Step(), HL_C0, HL_R0, HL_C1, HL_R1, &m, &s);
        std::printf(" gamma2.0=%.1f\n", m);
    }

    // ---------- 4. 直方图均衡化（SDK EqualizeHist，直接作用于低对比原图） ----------
    SciImage equalized;
    // rangeValue=255 全范围均衡；minStrength=0/maxStrength=255 即默认（不做梯度保护）
    rc = eq.EqualizeHist(scene, roi, 255, 0, 255, &equalized);
    std::printf("EqualizeHist rc=%ld\n", rc); if (rc) return 1;
    saveSci(equalized, "equalized");
    Stats stEq = calcStats(equalized, "equalized");
    drawHistImage(stEq.hist, "hist_equalized");

    // 教学要点：均衡化会放大平坦区噪声。对比平坦板补丁三种状态下的标准差
    {
        double m0, s0, m1, s1, m2, s2;
        patchStats(sceneBuf.data(), W, FP_C0, FP_R0, FP_C1, FP_R1, &m0, &s0);
        patchStats(stretched.ImageData(), stretched.Step(), FP_C0, FP_R0, FP_C1, FP_R1, &m1, &s1);
        patchStats(equalized.ImageData(), equalized.Step(), FP_C0, FP_R0, FP_C1, FP_R1, &m2, &s2);
        std::printf("flat patch (plate %d..%d x %d..%d):\n", FP_C0, FP_C1, FP_R0, FP_R1);
        std::printf("  original : mean=%.1f std=%.2f\n", m0, s0);
        std::printf("  stretched: mean=%.1f std=%.2f (linear gain %.2fx)\n", m1, s1, s1 / s0);
        std::printf("  equalized: mean=%.1f std=%.2f (gain %.2fx) <- 均衡化对平坦区噪声的过度放大\n",
                    m2, s2, s2 / s0);
    }

    std::printf("CH09 EXAMPLE OK\n");
    return 0;
}
