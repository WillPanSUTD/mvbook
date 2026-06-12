#pragma warning(disable:4828) // SDK 头文件为 GBK 编码
#include "SciData.h"
#include "SciSVVariationModel.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <algorithm>

// ============================================================================
// 第 26 章 缺陷检测：真实工业样图（Smart3「划痕检测示例方案」）
// 样图 sample\001..005.jpg：2448x2048 8U 灰度，纤维滤片圆盘，暗背景。
//   001 异物（亮纤维卷曲 + 暗影），002 大块暗污染（近背景灰度的孔洞），
//   003/004 边缘缺口（轮廓缺陷），005 表面最干净（仅细划痕）——作金样本参考。
// 全盘均带真实划痕（这是「划痕检测」样图集），无绝对良品。
//
// 实测要点（写入约定 docs/CONVENTIONS.md 的补充）：
//  - SciSvVariationModel::CompareModel 的 maxLength 必须 <=100000：传 1000000 报
//    120001015（与手册标称区间不符）；minLength>=1、四个输出非 NULL（见既有约定）。
//  - 跨盘配准的多样本变量模型在纤维表面上不可用：纹理不可逐像素重复，模型对
//    每张盘（含金样本）都报 ~700-1500 个纹理误检区域。改用「单图自参照」变量模型：
//    逐像素带 = 该盘自身平滑背景 μ ± max(a,kσ)，σ 取金样本残差的鲁棒尺度；
//    再喂入 SDK CompareModel 引擎做轮廓提取 + 长度过滤（合成 4 图模型即可驱动）。
// ============================================================================

static const int S = 1700;                 // 配准画幅边长（圆盘居中裁入）
static const double NORM_MEAN = 150.0;      // 强度归一化目标盘面均值

struct Disk {
    std::vector<float> img;                 // 居中 + 强度归一化的 SxS 灰度
    std::vector<unsigned char> mask;        // 盘面掩膜（亮于 Otsu 阈，排除暗孔/背景）
    double cx, cy, radius, mean, thr;
};

static bool loadGrey(const char* path, std::vector<float>* out, int* w, int* h) {
    SciImage img;
    if (!img.ReadImage(path)) return false;
    *w = img.Width(); *h = img.Height();
    int step = img.Step(), ch = img.Channels();
    unsigned char* p = img.ImageData();
    if (!p || *w <= 0 || *h <= 0) return false;
    out->assign((size_t)(*w) * (*h), 0.0f);
    for (int y = 0; y < *h; ++y)
        for (int x = 0; x < *w; ++x)
            (*out)[(size_t)y * (*w) + x] = (ch == 1) ? (float)p[(size_t)y * step + x]
                                                     : (float)p[(size_t)y * step + x * ch];
    return true;
}

// Otsu 分割盘面，求重心/半径/均值，按重心居中裁入 SxS 并把盘面均值归一到 150
static bool loadDisk(const char* name, Disk* d) {
    char path[256]; std::snprintf(path, sizeof(path), "sample\\%s.jpg", name);
    std::vector<float> g; int W, H;
    if (!loadGrey(path, &g, &W, &H)) return false;
    long hist[256] = { 0 };
    for (float v : g) hist[(int)v]++;
    double total = (double)g.size(), sum = 0;
    for (int i = 0; i < 256; i++) sum += (double)i * hist[i];
    double sumB = 0, wB = 0, maxVar = -1; int thr = 0;
    for (int t = 0; t < 256; t++) {
        wB += hist[t]; if (wB == 0) continue;
        double wF = total - wB; if (wF == 0) break;
        sumB += (double)t * hist[t];
        double mB = sumB / wB, mF = (sum - sumB) / wF, v = wB * wF * (mB - mF) * (mB - mF);
        if (v > maxVar) { maxVar = v; thr = t; }
    }
    double cx = 0, cy = 0, meanDisk = 0; long cnt = 0;
    for (int y = 0; y < H; y++) for (int x = 0; x < W; x++)
        if (g[(size_t)y * W + x] > thr) { cx += x; cy += y; meanDisk += g[(size_t)y * W + x]; cnt++; }
    if (cnt == 0) return false;
    cx /= cnt; cy /= cnt; meanDisk /= cnt;
    d->cx = cx; d->cy = cy; d->mean = meanDisk; d->thr = thr;
    d->radius = std::sqrt(cnt / 3.14159265);
    double gain = NORM_MEAN / meanDisk;
    d->img.assign((size_t)S * S, 0.0f);
    d->mask.assign((size_t)S * S, 0);
    int ox = (int)(cx - S / 2), oy = (int)(cy - S / 2);
    for (int Y = 0; Y < S; Y++) for (int X = 0; X < S; X++) {
        int sx = ox + X, sy = oy + Y;
        if (sx >= 0 && sx < W && sy >= 0 && sy < H) {
            float raw = g[(size_t)sy * W + sx];
            d->img[(size_t)Y * S + X] = raw * (float)gain;
            if (raw > thr) d->mask[(size_t)Y * S + X] = 1;   // 暗污染孔洞 -> mask=0
        }
    }
    std::printf("  %s: center=(%.0f,%.0f) radius=%.0f meanDisk=%.1f thr=%.0f gain=%.3f\n",
                name, cx, cy, d->radius, meanDisk, d->thr, gain);
    return true;
}

// 盘面掩膜下的大窗盒均值背景（积分图）：暗孔被排除 -> 背景在孔处取周围亮值，
// 残差在孔处强烈为负 = 把污染孔洞作为缺陷暴露出来。
static std::vector<float> background(const Disk& d, int hw) {
    std::vector<double> ii((size_t)(S + 1) * (S + 1), 0.0), im((size_t)(S + 1) * (S + 1), 0.0);
    for (int y = 0; y < S; y++) for (int x = 0; x < S; x++) {
        double v = d.mask[(size_t)y * S + x] ? d.img[(size_t)y * S + x] : 0.0;
        double m = d.mask[(size_t)y * S + x] ? 1.0 : 0.0;
        size_t o = (size_t)(y + 1) * (S + 1) + (x + 1);
        ii[o] = v + ii[(size_t)y * (S + 1) + (x + 1)] + ii[(size_t)(y + 1) * (S + 1) + x] - ii[(size_t)y * (S + 1) + x];
        im[o] = m + im[(size_t)y * (S + 1) + (x + 1)] + im[(size_t)(y + 1) * (S + 1) + x] - im[(size_t)y * (S + 1) + x];
    }
    std::vector<float> B((size_t)S * S, (float)NORM_MEAN);
    for (int y = 0; y < S; y++) for (int x = 0; x < S; x++) {
        int x0 = std::max(0, x - hw), y0 = std::max(0, y - hw), x1 = std::min(S, x + hw + 1), y1 = std::min(S, y + hw + 1);
        double sv = ii[(size_t)y1 * (S + 1) + x1] - ii[(size_t)y0 * (S + 1) + x1] - ii[(size_t)y1 * (S + 1) + x0] + ii[(size_t)y0 * (S + 1) + x0];
        double sm = im[(size_t)y1 * (S + 1) + x1] - im[(size_t)y0 * (S + 1) + x1] - im[(size_t)y1 * (S + 1) + x0] + im[(size_t)y0 * (S + 1) + x0];
        if (sm > 0) B[(size_t)y * S + x] = (float)(sv / sm);
    }
    return B;
}

// 残差鲁棒尺度 σ = 1.4826·MAD，在 interiorR 圆内统计（对划痕/污染离群点稳健）
static double robustSigma(const std::vector<float>& R, double interiorR) {
    std::vector<float> a;
    for (int y = 0; y < S; y++) for (int x = 0; x < S; x++) {
        double dx = x - S / 2, dy = y - S / 2;
        if (dx * dx + dy * dy <= interiorR * interiorR) a.push_back(std::fabs(R[(size_t)y * S + x]));
    }
    std::nth_element(a.begin(), a.begin() + a.size() / 2, a.end());
    return 1.4826 * a[a.size() / 2];
}

// 带外像素 -> 4 连通域 -> 剔除 < minSize；分极性统计，返回掩膜与最大区域信息
struct DetStat { int regions = 0; long area = 0; long biggest = 0; double bx = 0, by = 0, contrast = 0; };

static DetStat detect(const std::vector<float>& R, double interiorR, float band, int polarity,
                      int minSize, std::vector<unsigned char>* maskOut) {
    DetStat st;
    std::vector<unsigned char> seen((size_t)S * S, 0);
    for (int y = 0; y < S; y++) for (int x = 0; x < S; x++) {
        double dx = x - S / 2, dy = y - S / 2;
        if (dx * dx + dy * dy > interiorR * interiorR) continue;
        float r = R[(size_t)y * S + x];
        if (polarity < 0 && r < -band) seen[(size_t)y * S + x] = 1;
        if (polarity > 0 && r >  band) seen[(size_t)y * S + x] = 1;
        if (polarity == 0 && std::fabs(r) > band) seen[(size_t)y * S + x] = 1;
    }
    if (maskOut) maskOut->assign((size_t)S * S, 0);
    std::vector<int> stack;
    for (int i0 = 0; i0 < S * S; i0++) {
        if (seen[i0] != 1) continue;
        stack.assign(1, i0); seen[i0] = 2;
        std::vector<int> comp;
        while (!stack.empty()) {
            int idx = stack.back(); stack.pop_back(); comp.push_back(idx);
            int xx = idx % S, yy = idx / S;
            const int nb[4][2] = { {1,0},{-1,0},{0,1},{0,-1} };
            for (int q = 0; q < 4; q++) {
                int nx = xx + nb[q][0], ny = yy + nb[q][1];
                if (nx < 0 || nx >= S || ny < 0 || ny >= S) continue;
                int j = ny * S + nx;
                if (seen[j] == 1) { seen[j] = 2; stack.push_back(j); }
            }
        }
        if ((int)comp.size() >= minSize) {
            st.area += (long)comp.size(); st.regions++;
            if ((long)comp.size() > st.biggest) {
                st.biggest = (long)comp.size();
                double sx = 0, sy = 0, sc = 0;
                for (int idx : comp) { sx += idx % S; sy += idx / S; sc += R[idx]; }
                st.bx = sx / comp.size(); st.by = sy / comp.size(); st.contrast = sc / comp.size();
            }
            if (maskOut) for (int idx : comp) (*maskOut)[idx] = 255;
        }
    }
    return st;
}

// ---- 8U 缓冲构造 ----
static std::vector<unsigned char> toU8(const std::vector<float>& f) {
    std::vector<unsigned char> o(f.size());
    for (size_t i = 0; i < f.size(); i++) { int v = (int)(f[i] + 0.5f); o[i] = (unsigned char)(v < 0 ? 0 : v > 255 ? 255 : v); }
    return o;
}

// ---- 盒平均降采样后保存 PNG（全幅 1700 太大，保存 factor 倍降采样图）----
static void saveDown(const std::vector<unsigned char>& buf, int W, int H, int factor, const char* name) {
    int w = W / factor, h = H / factor;
    std::vector<unsigned char> o((size_t)w * h);
    for (int y = 0; y < h; y++) for (int x = 0; x < w; x++) {
        long s = 0;
        for (int dy = 0; dy < factor; dy++) for (int dx = 0; dx < factor; dx++)
            s += buf[(size_t)(y * factor + dy) * W + (x * factor + dx)];
        o[(size_t)y * w + x] = (unsigned char)(s / (factor * factor));
    }
    SciImage img(o.data(), w, h, w, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\defect_detection\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

static void drawBox(std::vector<unsigned char>& b, int x0, int y0, int x1, int y1, unsigned char v) {
    x0 = std::max(0, x0); y0 = std::max(0, y0); x1 = std::min(S - 1, x1); y1 = std::min(S - 1, y1);
    for (int t = 0; t < 4; t++) for (int x = x0; x <= x1; x++) {
        if (y0 + t < S) b[(size_t)(y0 + t) * S + x] = v;
        if (y1 - t >= 0) b[(size_t)(y1 - t) * S + x] = v;
    }
    for (int t = 0; t < 4; t++) for (int y = y0; y <= y1; y++) {
        if (x0 + t < S) b[(size_t)y * S + x0 + t] = v;
        if (x1 - t >= 0) b[(size_t)y * S + x1 - t] = v;
    }
}

// 缺陷叠加：暗缺陷标白、亮缺陷标黑；可加最大区域外接框
static std::vector<unsigned char> overlay(const std::vector<unsigned char>& base,
                                          const std::vector<unsigned char>& darkMask,
                                          const std::vector<unsigned char>& brightMask,
                                          const DetStat* boxStat) {
    std::vector<unsigned char> o = base;
    for (size_t i = 0; i < o.size(); i++) {
        if (darkMask.size() && darkMask[i]) o[i] = 255;
        else if (brightMask.size() && brightMask[i]) o[i] = 0;
    }
    if (boxStat && boxStat->biggest > 0) {
        int r = (int)std::sqrt((double)boxStat->biggest) + 18;
        drawBox(o, (int)boxStat->bx - r, (int)boxStat->by - r, (int)boxStat->bx + r, (int)boxStat->by + r, 255);
        drawBox(o, (int)boxStat->bx - r - 4, (int)boxStat->by - r - 4, (int)boxStat->bx + r + 4, (int)boxStat->by + r + 4, 0);
    }
    return o;
}

// ---- SDK 多样本配准变量模型（演示其在纤维表面失效）----
static void runRegisteredSdk(Disk disks[5], const char* names[5], double interiorR) {
    SCIMV::SciSvVariationModel vm;
    SciImageArray imgs; SciROIArray maskArr;
    int tr[3] = { 2, 3, 4 };                 // 003/004/005：内部洁净，作良品参考
    SciPoint ctr(S / 2, S / 2);
    std::vector<std::vector<unsigned char>> tbuf(3);
    for (int t = 0; t < 3; t++) {
        tbuf[t] = toU8(disks[tr[t]].img);
        SciImage im(tbuf[t].data(), S, S, S, 1, SCI_IMAGE_8U); imgs.Append(im);
        SciROI r; r.GenCircle(ctr, interiorR); maskArr.Append(r);
    }
    SciROI trainMask; trainMask.GenCircle(ctr, interiorR);
    SciImageArray model;
    long rc = vm.TrainModel(imgs, maskArr, trainMask, 12.0f, 3.0f, &model);
    std::printf("[A] registered SDK VariationModel  TrainModel(003,004,005; a=12 k=3) rc=%ld nmodel=%d\n", rc, model.Length());
    if (rc != 0) { std::printf("    train failed\n"); return; }
    std::vector<std::vector<unsigned char>> qbuf(5);
    for (int i = 0; i < 5; i++) {
        qbuf[i] = toU8(disks[i].img);
        SciImage timg(qbuf[i].data(), S, S, S, 1, SCI_IMAGE_8U);
        SciImage result; SciContourArray ctrs; SciVarArray lens; SciPointArray cents;
        SciROI roi;                          // UNDEF（整图）：CompareModel 不接受圆形 ROI
        long rc2 = vm.CompareModel(timg, model, roi, 20, 100000, &result, &ctrs, &lens, &cents);
        std::printf("    cmp %s rc=%ld  defect regions=%d   <- 每张盘（含金样本 005）都被纹理刷屏\n",
                    names[i], rc2, ctrs.Length());
    }
}

int main() {
    setvbuf(stdout, NULL, _IONBF, 0);
    const char* names[5] = { "001", "002", "003", "004", "005" };

    std::printf("---- load real filter-disk samples (Smart3 scratch-inspection set) ----\n");
    Disk disks[5];
    for (int i = 0; i < 5; i++) if (!loadDisk(names[i], &disks[i])) { std::printf("load %s failed\n", names[i]); return 1; }
    double Rmin = 1e9; for (int i = 0; i < 5; i++) Rmin = std::min(Rmin, disks[i].radius);
    double interiorR = Rmin - 130.0;         // 排除亮边晕环
    std::printf("interiorR=%.0f (Rmin=%.0f - 130)\n", interiorR, Rmin);

    // ---- A. 配准多样本 SDK 变量模型：演示其在不可重复纹理上失效 ----
    runRegisteredSdk(disks, names, interiorR);

    // ---- B. 自参照变量模型：逐盘 μ=平滑背景、σ 取金样本 005 残差鲁棒尺度 ----
    const int HW = 150;                       // 背景大窗半径
    std::vector<std::vector<float>> R(5), B(5);
    for (int i = 0; i < 5; i++) {
        B[i] = background(disks[i], HW);
        R[i].assign((size_t)S * S, 0.0f);
        for (size_t k = 0; k < R[i].size(); k++) R[i][k] = disks[i].img[k] - B[i][k];
    }
    double sigGolden = robustSigma(R[4], interiorR);   // 005 = 最干净盘 -> 正常纹理噪声尺度
    std::printf("\n[B] self-reference variation band: golden(005) robust sigma=%.2f (a-floor=10)\n", sigGolden);

    // 用 SDK CompareModel 引擎跑自参照模型（合成 4 图模型）做交叉验证
    SCIMV::SciSvVariationModel vmSelf;
    float kSdk = 5.0f, bandSdk = std::max(10.0f, (float)(kSdk * sigGolden));
    std::printf("    SDK CompareModel(synthesized self-ref model, band=%.1f):\n", bandSdk);
    for (int i = 0; i < 5; i++) {
        std::vector<unsigned char> up((size_t)S * S), lo((size_t)S * S), rs((size_t)S * S, 0);
        std::vector<float> mn = B[i];
        for (size_t p = 0; p < up.size(); p++) {
            float u = B[i][p] + bandSdk, l = B[i][p] - bandSdk;
            up[p] = (unsigned char)(u < 0 ? 0 : u > 255 ? 255 : u + 0.5f);
            lo[p] = (unsigned char)(l < 0 ? 0 : l > 255 ? 255 : l + 0.5f);
        }
        SciImageArray model;
        SciImage iu(up.data(), S, S, S, 1, SCI_IMAGE_8U), il(lo.data(), S, S, S, 1, SCI_IMAGE_8U);
        SciImage ir(rs.data(), S, S, S, 1, SCI_IMAGE_8U), im((unsigned char*)mn.data(), S * 4, S, S, 1, SCI_IMAGE_32F);
        model.Append(iu); model.Append(il); model.Append(ir); model.Append(im);
        std::vector<unsigned char> t8 = toU8(disks[i].img);
        SciImage timg(t8.data(), S, S, S, 1, SCI_IMAGE_8U);
        SciImage result; SciContourArray ctrs; SciVarArray lens; SciPointArray cents;
        SciROI roi;
        long rc = vmSelf.CompareModel(timg, model, roi, 30, 100000, &result, &ctrs, &lens, &cents);
        long nz = 0; int rw = result.Width(), rh = result.Height(), step = result.Step();
        unsigned char* p = result.ImageData();
        if (p) for (int y = 0; y < rh; y++) for (int x = 0; x < rw; x++) {
            double dx = x - S / 2, dy = y - S / 2;
            if (dx * dx + dy * dy <= interiorR * interiorR && p[(size_t)y * step + x]) nz++;
        }
        // 手写带交叉验证（同一 band、同一 minSize=30）
        DetStat both = detect(R[i], interiorR, bandSdk, 0, 30, nullptr);
        std::printf("      %s rc=%ld  SDK nonzero=%5ld regions=%3d  |  manual band area=%5ld regions=%d\n",
                    names[i], rc, nz, ctrs.Length(), both.area, both.regions);
    }

    // ---- C. 阈值扫描（手写确定性带，3 档 k；a 地板 10）----
    std::printf("\n[C] threshold sweep (deterministic self-ref band, a=10, minSize=30)\n");
    const float KS[3] = { 3.0f, 5.0f, 8.0f };
    std::printf("%-6s | %-26s | %-26s | %-26s\n", "disk", "tight k=3", "normal k=5", "loose k=8");
    std::printf("%-6s | %-26s | %-26s | %-26s\n", "", "dark(area/big/contr)+brt", "dark+brt", "dark+brt");
    DetStat darkS[5][3], briteS[5][3];
    std::vector<unsigned char> dMask[5][3], bMask[5][3];
    for (int i = 0; i < 5; i++) {
        std::printf("%-6s", names[i]);
        for (int s = 0; s < 3; s++) {
            float band = std::max(10.0f, KS[s] * (float)sigGolden);
            darkS[i][s]  = detect(R[i], interiorR, band, -1, 30, &dMask[i][s]);
            briteS[i][s] = detect(R[i], interiorR, band, +1, 30, &bMask[i][s]);
            std::printf(" | dk %5ld/%5ld/%4.0f br %5ld", darkS[i][s].area, darkS[i][s].biggest,
                        darkS[i][s].contrast, briteS[i][s].area);
        }
        std::printf("\n");
    }

    // ---- D. 图：复用既有文件名 ----
    int F = 2;                                // 降采样因子 -> 850x850 PNG
    std::vector<unsigned char> base002 = toU8(disks[1].img);
    std::vector<unsigned char> base005 = toU8(disks[4].img);
    std::vector<unsigned char> base001 = toU8(disks[0].img);

    // 引导图 = 真实缺陷盘 002（大块暗污染）
    saveDown(base002, S, S, F, "vm_master");
    // 良品参考盘 005
    saveDown(base005, S, S, F, "vm_train_sample");
    // 自参照「正常」背景 μ（002 平滑背景：污染孔被填亮 -> 干净盘面）
    saveDown(toU8(B[1]), S, S, F, "vm_mean");
    // 变差/残差图（002 的 |R|，污染 + 划痕作为偏离亮起）
    {
        std::vector<unsigned char> v((size_t)S * S, 0);
        float mx = 0; for (float r : R[1]) mx = std::max(mx, std::fabs(r));
        for (size_t i = 0; i < v.size(); i++) v[i] = (unsigned char)(std::min(255.0f, std::fabs(R[1][i]) / mx * 255.0f));
        saveDown(v, S, S, F, "vm_variation");
    }
    // 检出叠加：normal 档 k=5
    saveDown(overlay(base002, dMask[1][1], bMask[1][1], &darkS[1][1]), S, S, F, "vm_defect_blot");      // 002 污染
    saveDown(overlay(base005, dMask[4][1], bMask[4][1], nullptr),      S, S, F, "vm_defect_scratch");   // 005 划痕
    saveDown(overlay(base001, dMask[0][1], bMask[0][1], &briteS[0][1]),S, S, F, "vm_defect_missing");   // 001 异物

    // 阈值两难：005（最干净盘）紧档 vs 松档，划痕检测灵敏度 vs 误检
    {
        std::vector<unsigned char> tight = overlay(base005, dMask[4][0], bMask[4][0], nullptr);
        std::vector<unsigned char> loose = overlay(base005, dMask[4][2], bMask[4][2], nullptr);
        int w = S / F, h = S / F, GAP = 8, CW = 2 * w + GAP;
        // 先各自降采样
        auto down = [&](const std::vector<unsigned char>& buf) {
            std::vector<unsigned char> o((size_t)w * h);
            for (int y = 0; y < h; y++) for (int x = 0; x < w; x++) {
                long s = 0; for (int dy = 0; dy < F; dy++) for (int dx = 0; dx < F; dx++) s += buf[(size_t)(y * F + dy) * S + (x * F + dx)];
                o[(size_t)y * w + x] = (unsigned char)(s / (F * F));
            } return o; };
        std::vector<unsigned char> dt = down(tight), dl = down(loose);
        std::vector<unsigned char> comp((size_t)CW * h, 255);
        for (int y = 0; y < h; y++) for (int x = 0; x < w; x++) {
            comp[(size_t)y * CW + x] = dt[(size_t)y * w + x];
            comp[(size_t)y * CW + w + GAP + x] = dl[(size_t)y * w + x];
        }
        SciImage img(comp.data(), CW, h, CW, 1, SCI_IMAGE_8U);
        if (!img.SaveImage("..\\..\\figures\\defect_detection\\vm_threshold.png")) { std::printf("save vm_threshold failed\n"); return 2; }
    }

    std::printf("\nCH26 EXAMPLE OK (002 contamination dark area k3/k5/k8 = %ld/%ld/%ld biggest k5=%ld contrast=%.0f | "
                "005 golden dark k5=%ld bright k3/k8=%ld/%ld | 001 foreign bright k8 contrast=%.0f)\n",
                darkS[1][0].area, darkS[1][1].area, darkS[1][2].area, darkS[1][1].biggest, darkS[1][1].contrast,
                darkS[4][1].area, briteS[4][0].area, briteS[4][2].area, briteS[0][2].contrast);
    return 0;
}
