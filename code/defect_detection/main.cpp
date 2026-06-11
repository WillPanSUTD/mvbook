#pragma warning(disable:4828) // SDK 头文件为 GBK 编码
#include "SciData.h"
#include "SciSVVariationModel.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>

static const int W = 320, H = 240;          // "印刷标签"图幅
static const double BG = 200.0, INK = 60.0; // 底色 200 / 墨色 60

// ---- 母版图案（连续定义）：两行文字块 + 横条 + 长线 + 徽标圆环 ----
// eraseSegment=true 时长线中段 10px 漏印（缺陷 c 的真值）
static bool printAt(double x, double y, bool eraseSegment) {
    for (int k = 0; k < 6; ++k) {                       // 第一行"文字"块（带镂空/缺口，模拟字形）
        double x0 = 30.0 + 40.0 * k;
        if (x >= x0 && x < x0 + 24.0 && y >= 40.0 && y < 70.0) {
            if (k % 2 == 0 && x >= x0 + 6.0 && x < x0 + 18.0 && y >= 48.0 && y < 62.0) return false;
            if (k % 3 == 1 && y >= 52.0 && y < 58.0 && x < x0 + 16.0) return false;
            return true;
        }
    }
    for (int k = 0; k < 8; ++k) {                       // 第二行小字块
        double x0 = 30.0 + 26.0 * k;
        if (x >= x0 && x < x0 + 14.0 && y >= 82.0 && y < 96.0) {
            if (k % 2 == 1 && x >= x0 + 4.0 && x < x0 + 10.0 && y >= 86.0 && y < 92.0) return false;
            return true;
        }
    }
    if (y >= 112.0 && y < 120.0 && x >= 30.0 && x < 210.0) return true;   // 粗条
    if (y >= 132.0 && y < 136.0 && x >= 30.0 && x < 190.0) return true;   // 细条
    if (y >= 200.0 && y < 206.0 && x >= 30.0 && x < 290.0) {              // 长线（漏印实验对象）
        if (eraseSegment && x >= 150.0 && x < 160.0) return false;
        return true;
    }
    double dx = x - 258.0, dy = y - 162.0, r2 = dx * dx + dy * dy;
    if (r2 >= 18.0 * 18.0 && r2 < 30.0 * 30.0) return true;               // 徽标圆环
    if (r2 < 8.0 * 8.0) return true;                                      // 徽标中心点
    return false;
}

// 3x3 超采样渲染母版（边缘抗锯齿 -> 亚像素平移有意义）
static std::vector<float> renderMaster(bool eraseSegment) {
    std::vector<float> m((size_t)W * H);
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
            double cov = 0.0;
            for (int sy = 0; sy < 3; ++sy)
                for (int sx = 0; sx < 3; ++sx)
                    if (printAt(x + (sx + 0.5) / 3.0, y + (sy + 0.5) / 3.0, eraseSegment)) cov += 1.0;
            m[(size_t)y * W + x] = (float)(BG + (INK - BG) * cov / 9.0);
        }
    return m;
}

static double bilinearAt(const std::vector<float>& m, double x, double y) {
    if (x < 0.0) x = 0.0;
    if (y < 0.0) y = 0.0;
    if (x > W - 1.001) x = W - 1.001;
    if (y > H - 1.001) y = H - 1.001;
    int x0 = (int)x, y0 = (int)y;
    double fx = x - x0, fy = y - y0;
    double a = m[(size_t)y0 * W + x0], b = m[(size_t)y0 * W + x0 + 1];
    double c = m[(size_t)(y0 + 1) * W + x0], d = m[(size_t)(y0 + 1) * W + x0 + 1];
    return a * (1 - fx) * (1 - fy) + b * fx * (1 - fy) + c * (1 - fx) * fy + d * fx * fy;
}

// 印后再"破坏"的矩形缺陷（油墨污点 / 划痕 / 浅污点）
struct PaintRect { int x0, y0, x1, y1; double gray; };

// 工艺波动样本：亚像素平移 ±0.5px（双线性）+ 灰度增益 0.95-1.05 + 高斯噪声 σ=3
// fixedParams 非空时使用给定的 {sx, sy, gain}（训练集分层覆盖工艺窗口用）
static std::vector<unsigned char> makeSample(const std::vector<float>& master, unsigned seed,
                                             const PaintRect* paints = nullptr, int nPaint = 0,
                                             bool report = false, const double* fixedParams = nullptr) {
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> sh(-0.5, 0.5), ga(0.95, 1.05);
    double sx, sy, gain;
    if (fixedParams) { sx = fixedParams[0]; sy = fixedParams[1]; gain = fixedParams[2]; }
    else { sx = sh(rng); sy = sh(rng); gain = ga(rng); }
    if (report) std::printf("  sample seed=%u: shift=(%+.2f,%+.2f) gain=%.3f\n", seed, sx, sy, gain);
    std::normal_distribution<double> noise(0.0, 3.0);
    std::vector<double> f((size_t)W * H);
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x)
            f[(size_t)y * W + x] = bilinearAt(master, x + sx, y + sy) * gain;
    for (int k = 0; k < nPaint; ++k)
        for (int y = paints[k].y0; y < paints[k].y1; ++y)
            for (int x = paints[k].x0; x < paints[k].x1; ++x)
                f[(size_t)y * W + x] = paints[k].gray;
    std::vector<unsigned char> out((size_t)W * H);
    for (size_t i = 0; i < f.size(); ++i) {
        int v = (int)(f[i] + noise(rng) + 0.5);
        out[i] = (unsigned char)(v < 0 ? 0 : (v > 255 ? 255 : v));
    }
    return out;
}

static void saveImg(const std::vector<unsigned char>& buf, int w, int h, const char* name) {
    SciImage img(const_cast<unsigned char*>(buf.data()), w, h, w, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\defect_detection\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

// 把任意位深的 SciImage 拷为 float 缓冲（用于查看模型图）
static bool sciToFloat(SciImage img, std::vector<float>* out, int* w, int* h) {
    *w = img.Width(); *h = img.Height();
    if (*w <= 0 || *h <= 0 || img.Channels() != 1) return false;
    int step = img.Step();
    unsigned char* p = img.ImageData();
    if (!p) return false;
    out->assign((size_t)(*w) * (*h), 0.0f);
    for (int y = 0; y < *h; ++y)
        for (int x = 0; x < *w; ++x) {
            float v = 0.0f;
            switch (img.BitDepth()) {
            case SCI_IMAGE_8U:  v = (float)p[(size_t)y * step + x]; break;
            case SCI_IMAGE_16U: v = (float)((unsigned short*)(p + (size_t)y * step))[x]; break;
            case SCI_IMAGE_32F: v = ((float*)(p + (size_t)y * step))[x]; break;
            default: return false;
            }
            (*out)[(size_t)y * (size_t)(*w) + x] = v;
        }
    return true;
}

static void drawCross(std::vector<unsigned char>& buf, double x, double y, unsigned char val) {
    int cx = (int)(x + 0.5), cy = (int)(y + 0.5);
    for (int d = -6; d <= 6; ++d) {
        if (cx + d >= 0 && cx + d < W && cy >= 0 && cy < H) buf[(size_t)cy * W + cx + d] = val;
        if (cy + d >= 0 && cy + d < H && cx >= 0 && cx < W) buf[(size_t)(cy + d) * W + cx] = val;
    }
}

static void drawBox(std::vector<unsigned char>& buf, int x0, int y0, int x1, int y1, unsigned char val) {
    if (x0 < 0) x0 = 0;
    if (y0 < 0) y0 = 0;
    if (x1 > W - 1) x1 = W - 1;
    if (y1 > H - 1) y1 = H - 1;
    for (int x = x0; x <= x1; ++x) { buf[(size_t)y0 * W + x] = val; buf[(size_t)y1 * W + x] = val; }
    for (int y = y0; y <= y1; ++y) { buf[(size_t)y * W + x0] = val; buf[(size_t)y * W + x1] = val; }
}

// 缺陷像素叠加显示：暗处标白、亮处标黑；withBox=true 时加缺陷区外接框（黑白双线）
static std::vector<unsigned char> overlayDefects(const std::vector<unsigned char>& base,
                                                 const std::vector<unsigned char>& mask,
                                                 bool withBox) {
    std::vector<unsigned char> out = base;
    int x0 = W, y0 = H, x1 = -1, y1 = -1;
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x)
            if (mask[(size_t)y * W + x]) {
                out[(size_t)y * W + x] = base[(size_t)y * W + x] < 128 ? 255 : 0;
                if (x < x0) x0 = x;
                if (x > x1) x1 = x;
                if (y < y0) y0 = y;
                if (y > y1) y1 = y;
            }
    if (withBox && x1 >= 0) {
        drawBox(out, x0 - 4, y0 - 4, x1 + 4, y1 + 4, 255);
        drawBox(out, x0 - 5, y0 - 5, x1 + 5, y1 + 5, 0);
    }
    return out;
}

// ---- 手写变量模型：逐像素 mean/σ，容差带 = max(absT, varT·σ)（与 SDK 同一数学，32F 精度）----
// 用于阈值扫描：SDK TrainModel 的 8U 上下限图量化存在竞态（同输入多次运行 tight 档
// 计数 448/893/1485 漂移）；紧阈值贴着噪声尾部，±1 灰度的量化抖动会翻转大量临界像素
struct ManualModel { std::vector<float> mean, sd; };

static ManualModel trainManual(const std::vector<std::vector<unsigned char>>& bufs) {
    ManualModel m;
    m.mean.assign((size_t)W * H, 0.0f);
    m.sd.assign((size_t)W * H, 0.0f);
    int n = (int)bufs.size();
    for (size_t i = 0; i < m.mean.size(); ++i) {
        double s = 0.0, s2 = 0.0;
        for (int k = 0; k < n; ++k) { double v = bufs[k][i]; s += v; s2 += v * v; }
        double mu = s / n, var = s2 / n - mu * mu;
        m.mean[i] = (float)mu;
        m.sd[i] = (float)std::sqrt(var > 0.0 ? var : 0.0);
    }
    return m;
}

// 比较 + 4 连通域统计，剔除 <minSize 像素的小连通域（近似 SDK 的 minLength 轮廓过滤）
static int compareManual(const ManualModel& m, const std::vector<unsigned char>& t,
                         float absT, float varT, std::vector<unsigned char>* maskOut,
                         int minSize = 4) {
    std::vector<unsigned char> raw((size_t)W * H, 0);
    for (size_t i = 0; i < raw.size(); ++i) {
        float band = varT * m.sd[i];
        if (band < absT) band = absT;
        if (std::fabs((float)t[i] - m.mean[i]) > band) raw[i] = 1;
    }
    std::vector<unsigned char> mask((size_t)W * H, 0);
    std::vector<int> stack;
    int total = 0;
    for (int i0 = 0; i0 < W * H; ++i0) {
        if (raw[i0] != 1) continue;
        stack.assign(1, i0);
        raw[i0] = 2;
        std::vector<int> comp;
        while (!stack.empty()) {
            int i = stack.back();
            stack.pop_back();
            comp.push_back(i);
            int x = i % W, y = i / W;
            const int nb[4][2] = { {1,0},{-1,0},{0,1},{0,-1} };
            for (int k = 0; k < 4; ++k) {
                int nx = x + nb[k][0], ny = y + nb[k][1];
                if (nx < 0 || nx >= W || ny < 0 || ny >= H) continue;
                int j = ny * W + nx;
                if (raw[j] == 1) { raw[j] = 2; stack.push_back(j); }
            }
        }
        if ((int)comp.size() >= minSize) {
            total += (int)comp.size();
            for (size_t k = 0; k < comp.size(); ++k) mask[comp[k]] = 255;
        }
    }
    if (maskOut) *maskOut = mask;
    return total;
}

// ---- SDK 变量模型封装 ----
static long trainVM(SCIMV::SciSvVariationModel& vm, std::vector<std::vector<unsigned char>>& bufs,
                    float absT, float varT, SciImageArray* model) {
    SciImageArray imgs;
    SciROIArray maskArr;
    for (size_t i = 0; i < bufs.size(); ++i) {
        SciImage im(bufs[i].data(), W, H, W, 1, SCI_IMAGE_8U);
        imgs.Append(im);
        SciROI r;                            // UNDEF：不屏蔽
        maskArr.Append(r);
    }
    SciROI mask;
    long rc = vm.TrainModel(imgs, maskArr, mask, absT, varT, model);
    if (rc != 0) {                           // 退路：全图矩形 mask
        SciROIArray maskArr2;
        for (size_t i = 0; i < bufs.size(); ++i) {
            SciROI r;
            SciPoint tl(0, 0), br(W, H);
            r.GenRect1(tl, br);
            maskArr2.Append(r);
        }
        SciROI mask2;
        SciPoint tl(0, 0), br(W, H);
        mask2.GenRect1(tl, br);
        long rc2 = vm.TrainModel(imgs, maskArr2, mask2, absT, varT, model);
        std::printf("  (UNDEF mask rc=%ld, rect mask rc=%ld)\n", rc, rc2);
        rc = rc2;
    }
    return rc;
}

struct CompareOut {
    long rc = -1;
    int pixelCount = 0;          // 缺陷像素数（结果图非零像素）
    int regionCount = 0;         // 缺陷连通区域数
    std::vector<unsigned char> mask;
    SciPointArray centers;
    SciVarArray lengths;
};

static CompareOut compareVM(SCIMV::SciSvVariationModel& vm, std::vector<unsigned char>& buf,
                            SciImageArray& model, bool verbose) {
    CompareOut co;
    SciImage timg(buf.data(), W, H, W, 1, SCI_IMAGE_8U);
    SciImage result;
    SciContourArray ctrs;
    SciROI roi;                              // UNDEF：整图
    // 实测：minLength 必须 >=1（传 0 报 120001014，与手册标称 [0,100000] 不符）；
    // 四个输出参数都必须传实体（传 NULL 崩溃 0xC0000005）；UNDEF ROI 表示整图，可用。
    // minLength=4：用 SDK 自带的轮廓长度过滤剔除孤立噪声像素（手册 8.9 流程第 4 步）
    co.rc = vm.CompareModel(timg, model, roi, 4, 100000, &result, &ctrs, &co.lengths, &co.centers);
    if (co.rc != 0) {
        SciROI roi2;
        SciPoint tl(0, 0), br(W, H);
        roi2.GenRect1(tl, br);
        long rc2 = vm.CompareModel(timg, model, roi2, 4, 100000, &result, &ctrs, &co.lengths, &co.centers);
        if (verbose) std::printf("  (UNDEF ROI rc=%ld, rect ROI rc=%ld)\n", co.rc, rc2);
        co.rc = rc2;
    }
    if (co.rc != 0) return co;
    co.regionCount = ctrs.Length();
    int rw = 0, rh = 0;
    std::vector<float> rf;
    if (sciToFloat(result, &rf, &rw, &rh) && rw == W && rh == H) {
        co.mask.assign((size_t)W * H, 0);
        float mn = 1e30f, mx = -1e30f;
        for (size_t i = 0; i < rf.size(); ++i) {
            if (rf[i] < mn) mn = rf[i];
            if (rf[i] > mx) mx = rf[i];
            if (rf[i] > 0.0f) { co.mask[i] = 255; ++co.pixelCount; }
        }
        if (verbose)
            std::printf("  result image: %dx%d depth=%d min=%.1f max=%.1f nonzero=%d regions=%d\n",
                        rw, rh, (int)result.BitDepth(), mn, mx, co.pixelCount, co.regionCount);
    } else {
        std::printf("  result image unexpected: %dx%d depth=%d ch=%d\n",
                    result.Width(), result.Height(), (int)result.BitDepth(), result.Channels());
    }
    return co;
}

int main() {
    setvbuf(stdout, NULL, _IONBF, 0);   // SDK 崩溃时不丢日志
    // ---- 1. 母版与训练样本 ----
    std::vector<float> master = renderMaster(false);
    std::vector<float> masterErased = renderMaster(true);
    std::vector<unsigned char> masterQ((size_t)W * H);
    for (size_t i = 0; i < masterQ.size(); ++i) masterQ[i] = (unsigned char)(master[i] + 0.5f);
    saveImg(masterQ, W, H, "vm_master");

    // 训练集分层覆盖工艺窗口：8 张样本的平移取 ±0.45px 的 8 方位、增益均匀铺满 0.95-1.05
    // （金样本应覆盖工艺波动范围——8 张纯随机抽样会聚团，边缘容差带覆盖不住测试样本）
    static const double TRAIN_SHIFT[8][2] = {
        { -0.45, -0.45 }, { +0.45, -0.45 }, { -0.45, +0.45 }, { +0.45, +0.45 },
        { -0.45,  0.00 }, { +0.45,  0.00 }, {  0.00, -0.45 }, {  0.00, +0.45 },
    };
    std::printf("---- training samples (stratified over process window) ----\n");
    std::vector<std::vector<unsigned char>> trainBufs;
    for (unsigned s = 0; s < 8; ++s) {
        double p[3] = { TRAIN_SHIFT[s][0], TRAIN_SHIFT[s][1], 0.95 + 0.10 * s / 7.0 };
        trainBufs.push_back(makeSample(master, 100 + s, nullptr, 0, true, p));
    }
    saveImg(trainBufs[0], W, H, "vm_train_sample");

    // ---- 2. 训练 SDK 变量模型（normal 档 abs=15 var=3）----
    // SDK 语义（实测）：容差带 = max(absThreshold, varThreshold·σ̂)，σ̂ 为逐像素样本标准差；
    // 模型数组 = [0]上限图(8U), [1]下限图(8U), [2]保留(全零), [3]均值图(32F)
    SCIMV::SciSvVariationModel vmN;
    SciImageArray modelN;
    long rc = trainVM(vmN, trainBufs, /*absT*/ 15.0f, /*varT*/ 3.0f, &modelN);
    std::printf("TrainModel(normal abs=15 var=3) rc=%ld model images=%d\n", rc, modelN.Length());
    if (rc != 0) { std::printf("train failed\n"); return 1; }
    for (int i = 0; i < modelN.Length(); ++i) {
        SciImage mi = modelN[i];
        int mw = 0, mh = 0;
        std::vector<float> mf;
        double avg = 0.0;
        float mn = 1e30f, mx = -1e30f;
        if (sciToFloat(mi, &mf, &mw, &mh)) {
            for (size_t k = 0; k < mf.size(); ++k) {
                avg += mf[k];
                if (mf[k] < mn) mn = mf[k];
                if (mf[k] > mx) mx = mf[k];
            }
            avg /= (double)mf.size();
        }
        std::printf("  model[%d]: %dx%d depth=%d ch=%d  mean=%.1f min=%.1f max=%.1f  at(bg 10,10)=%.1f (ink 33,44)=%.1f (edge 30,55)=%.1f\n",
                    i, mi.Width(), mi.Height(), (int)mi.BitDepth(), mi.Channels(),
                    avg, mn, mx,
                    mf.empty() ? -1.0 : mf[(size_t)10 * W + 10],
                    mf.empty() ? -1.0 : mf[(size_t)44 * W + 33],
                    mf.empty() ? -1.0 : mf[(size_t)55 * W + 30]);
    }
    // ---- 3. 渲染均值图与变差图 ----
    // 均值图 = model[3]（32F）；变差图用 (上限-下限)/2 = max(abs, var·σ̂) 还原
    // 变差图在边缘处亮：亚像素平移让边缘像素天然波动大——变量模型的核心洞察
    double bgBandSdk = 0.0, edgeBandSdk = 0.0;
    if (modelN.Length() >= 4) {
        int mw = 0, mh = 0;
        std::vector<float> meanF, upF, loF;
        if (sciToFloat(modelN[3], &meanF, &mw, &mh) && mw == W && mh == H) {
            std::vector<unsigned char> m8((size_t)W * H);
            for (size_t i = 0; i < m8.size(); ++i) {
                float v = meanF[i];
                m8[i] = (unsigned char)(v < 0 ? 0 : (v > 255 ? 255 : v + 0.5f));
            }
            saveImg(m8, W, H, "vm_mean");
        }
        if (sciToFloat(modelN[0], &upF, &mw, &mh) && sciToFloat(modelN[1], &loF, &mw, &mh)) {
            std::vector<float> tol((size_t)W * H);
            float mx = 0.0f;
            for (size_t i = 0; i < tol.size(); ++i) {
                tol[i] = 0.5f * (upF[i] - loF[i]);
                if (tol[i] > mx) mx = tol[i];
            }
            bgBandSdk = tol[(size_t)10 * W + 10];
            edgeBandSdk = tol[(size_t)55 * W + 30];
            std::printf("tolerance band (normal): bg(10,10)=%.1f edge(30,55)=%.1f max=%.1f -> edges vary most\n",
                        bgBandSdk, edgeBandSdk, mx);
            std::vector<unsigned char> v8((size_t)W * H);
            for (size_t i = 0; i < v8.size(); ++i)
                v8[i] = (unsigned char)(mx > 0 ? tol[i] / mx * 255.0f + 0.5f : 0);
            saveImg(v8, W, H, "vm_variation");
        }
    }

    // ---- 4. 测试样本：良品 + 四种缺陷 ----
    // (a) 油墨污点 6x6（平坦底色区，墨色 60）
    PaintRect blot = { 60, 170, 66, 176, INK };
    // (b) 划痕 3px 宽（亮 235，纵向穿过文字块与横条的边缘）
    PaintRect scratch = { 118, 30, 121, 150, 235.0 };
    // (d) 浅污点 6x6（灰 175，深度仅 25——阈值实验对象）
    PaintRect shallow = { 200, 170, 206, 176, 175.0 };

    std::printf("---- test samples (same process variation as training) ----\n");
    std::vector<unsigned char> good = makeSample(master, 108, nullptr, 0, true);
    std::vector<unsigned char> defBlot = makeSample(master, 109, &blot, 1, true);
    std::vector<unsigned char> defScratch = makeSample(master, 110, &scratch, 1, true);
    std::vector<unsigned char> defMissing = makeSample(masterErased, 111, nullptr, 0, true);  // (c) 漏印 10px
    std::vector<unsigned char> defShallow = makeSample(master, 112, &shallow, 1, true);

    // ---- 5. normal 模型下的检测 ----
    const char* names[5] = { "good", "blot", "scratch", "missing", "shallow" };
    std::vector<unsigned char>* tests[5] = { &good, &defBlot, &defScratch, &defMissing, &defShallow };
    CompareOut outN[5];
    std::printf("---- CompareModel (normal abs=15 var=3) ----\n");
    for (int i = 0; i < 5; ++i) {
        outN[i] = compareVM(vmN, *tests[i], modelN, true);
        if (outN[i].rc != 0) { std::printf("compare %s failed rc=%ld\n", names[i], outN[i].rc); return 1; }
        std::printf("%-8s: defect pixels=%5d regions=%d", names[i], outN[i].pixelCount, outN[i].regionCount);
        // 按轮廓长度排序，报告最大的 3 个缺陷区域（即真正的缺陷）
        std::vector<int> order(outN[i].centers.Length());
        for (size_t k = 0; k < order.size(); ++k) order[k] = (int)k;
        for (size_t a = 0; a + 1 < order.size(); ++a)        // 选择排序（区域数小）
            for (size_t b = a + 1; b < order.size(); ++b)
                if (outN[i].lengths[order[b]].D() > outN[i].lengths[order[a]].D()) {
                    int t = order[a]; order[a] = order[b]; order[b] = t;
                }
        for (size_t k = 0; k < order.size() && k < 3; ++k)
            std::printf("  #%d center=(%.1f,%.1f) len=%.0f", (int)k,
                        outN[i].centers[order[k]].x, outN[i].centers[order[k]].y,
                        outN[i].lengths[order[k]].D());
        std::printf("\n");
    }
    saveImg(overlayDefects(defBlot, outN[1].mask, true), W, H, "vm_defect_blot");
    saveImg(overlayDefects(defScratch, outN[2].mask, true), W, H, "vm_defect_scratch");
    saveImg(overlayDefects(defMissing, outN[3].mask, true), W, H, "vm_defect_missing");

    // ---- 6. 阈值教学点：tight / normal / loose 扫描（手写模型，确定性）----
    // SDK 的 tight 档因 8U 量化竞态不可复现（见 trainManual 注释），扫描用手写模型；
    // normal 档与 SDK 输出并列交叉验证
    ManualModel mm = trainManual(trainBufs);
    std::printf("manual sigma: bg(10,10)=%.2f edge(30,55)=%.2f  (SDK normal band/3: bg=%.2f edge=%.2f)\n",
                mm.sd[(size_t)10 * W + 10], mm.sd[(size_t)55 * W + 30], bgBandSdk / 3.0, edgeBandSdk / 3.0);
    std::printf("---- threshold sweep (manual model): defect pixel counts ----\n");
    std::printf("%-8s %8s %8s %8s %12s\n", "sample", "tight", "normal", "loose", "normal(SDK)");
    int cntT[5], cntM[5], cntL[5];
    std::vector<unsigned char> maskT[5], maskL[5];
    for (int i = 0; i < 5; ++i) {
        cntT[i] = compareManual(mm, *tests[i], 12.0f, 1.0f, &maskT[i]);
        cntM[i] = compareManual(mm, *tests[i], 15.0f, 3.0f, nullptr);
        cntL[i] = compareManual(mm, *tests[i], 30.0f, 5.0f, &maskL[i]);
        std::printf("%-8s %8d %8d %8d %12d\n", names[i], cntT[i], cntM[i], cntL[i], outN[i].pixelCount);
    }
    // 浅污点：tight 抓到 + 边缘/底色误报；loose 漏检 —— 拼图对比
    std::vector<unsigned char> panelT = overlayDefects(defShallow, maskT[4], false);
    std::vector<unsigned char> panelL = overlayDefects(defShallow, maskL[4], false);
    drawCross(panelL, 203.0, 173.0, 0);      // loose 漏检处画十字指示真值位置
    const int GAP = 4, CW = 2 * W + GAP;
    std::vector<unsigned char> comp((size_t)CW * H, 255);
    for (int y = 0; y < H; ++y) {
        for (int x = 0; x < W; ++x) {
            comp[(size_t)y * CW + x] = panelT[(size_t)y * W + x];
            comp[(size_t)y * CW + W + GAP + x] = panelL[(size_t)y * W + x];
        }
    }
    {
        SciImage img(comp.data(), CW, H, CW, 1, SCI_IMAGE_8U);
        if (!img.SaveImage("..\\..\\figures\\defect_detection\\vm_threshold.png")) {
            std::printf("save vm_threshold failed\n");
            return 2;
        }
    }

    std::printf("CH26 EXAMPLE OK (SDK normal: good=%d blot=%d scratch=%d missing=%d shallow=%d | manual sweep shallow tight=%d normal=%d loose=%d, good tight=%d)\n",
                outN[0].pixelCount, outN[1].pixelCount, outN[2].pixelCount, outN[3].pixelCount,
                outN[4].pixelCount, cntT[4], cntM[4], cntL[4], cntT[0]);
    return 0;
}
