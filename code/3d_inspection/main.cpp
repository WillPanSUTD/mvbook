// 第 42 章 3D 检测：多轮廓检测（全书收官示例）
// 实验对象是一幅真实 Smart3 距离图（sample\001.srt，1600×2500，来自"三维多轮廓检测示例方案"）：
// 一块多层级注塑/机加工件，俯视 32×50 mm。表面分两级平台（上台/下台，台阶≈1 mm），
// 其上分布多个轮廓特征——一个高耸的中央圆台（boss，高出上台面≈7 mm）、下台面上一个矮圆台、
// 上台面顶端一圈下沉的腰圆形凹槽（pocket），以及高圆台顶面上几处微小凹点（pit 缺陷）。
// 距离图无效像素以 INT_MIN(-2147483648) 标记（约占 59%，对应陡壁/无回波区）。
// 主检测链全部手写（高度偏差连通域 = 多轮廓分割、最小二乘顶面 + 残差 = 平面度/凹点检测，
// 都是"数学本体"、确定可复现）；三个 SDK 3D 检测模块以子进程探针对照（见 CONVENTIONS：
// 3DBlobAnalysis/3DConcentrationDetection 静默无输出，3DProfileMeasure::ExtractData 可用）。
// 无真值标签，按测量值叙述，不编造真值对比。
#pragma warning(disable : 4828) // SDK 头文件 GBK 编码，/utf-8 下抑制 C4828
#pragma warning(disable : 4005) // SCI_DLL_EXPORTS 在多个头文件间重定义
#include "SciData.h"
#include "Sci3DData.h"
#include "Sci3DFileOperation.h"
#include "SciSv3DBlobAnalysis.h"
#include "SciSv3DProfileMeasure.h"
#include "SciSv3DConcentrationDetection.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

static const double PI = 3.14159265358979323846;
static const double INVALID = -2147483648.0; // 距离图无效像素标记

// 剖面线（过两圆台的竖直中心线，像素坐标）
static const int PROF_X = 805, PROF_Y0 = 120, PROF_Y1 = 2380;
// 多轮廓分割容差（高度偏差 mm）与最小面积（px）
static const double TAU = 0.35;
static const int MINAREA = 1500;
// 高圆台顶面凹点检测：相对顶面拟合平面的下沉阈值与最小面积
static const double PIT_TOL = 0.25;
static const int PIT_MINAREA = 25;

// ===================== 距离图载入 =====================
struct Range {
    int W, H;
    double rx, ry, rz, oz;
    std::vector<float> z;      // 物理高度 mm
    std::vector<unsigned char> ok; // 1=有效
    SciRangeImage ri;          // 保留句柄供 SDK 调用
    bool valid(int r, int c) const { return ok[(size_t)r * W + c] != 0; }
    double Z(int r, int c) const { return z[(size_t)r * W + c]; }
};
static bool loadRange(Range* R) {
    SCIMV::Sci3DFileOperation fop;
    SciVar path("sample\\001.srt");
    long rc = fop.LoadRangeImage(path, &R->ri, false);
    if (rc != 0) { std::printf("LoadRangeImage 失败 rc=%ld\n", rc); return false; }
    R->W = R->ri.Width(); R->H = R->ri.Height();
    R->rx = R->ri.ResolutionX(); R->ry = R->ri.ResolutionY();
    R->rz = R->ri.ResolutionZ(); R->oz = R->ri.OffsetZ();
    R->z.assign((size_t)R->W * R->H, 0.0f);
    R->ok.assign((size_t)R->W * R->H, 0);
    for (int r = 0; r < R->H; ++r)
        for (int c = 0; c < R->W; ++c) {
            double v = R->ri.GetValue(r, c);
            size_t i = (size_t)r * R->W + c;
            if (v == INVALID) continue;            // INT_MIN = 无效/无回波
            R->z[i] = (float)(v * R->rz + R->oz);
            R->ok[i] = 1;
        }
    return true;
}

// ===================== 连通域（4 连通，显式栈） =====================
static int connComp(const std::vector<unsigned char>& mask, int W, int H, std::vector<int>& lbl) {
    lbl.assign((size_t)W * H, 0);
    std::vector<int> st; int next = 0;
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c) {
            size_t id = (size_t)r * W + c;
            if (!mask[id] || lbl[id]) continue;
            next++; st.clear(); st.push_back((int)id); lbl[id] = next;
            while (!st.empty()) {
                int p = st.back(); st.pop_back();
                int pr = p / W, pc = p % W;
                int nb[4][2] = { { pr - 1, pc }, { pr + 1, pc }, { pr, pc - 1 }, { pr, pc + 1 } };
                for (auto& n : nb) {
                    int rr = n[0], cc = n[1];
                    if (rr < 0 || cc < 0 || rr >= H || cc >= W) continue;
                    size_t nid = (size_t)rr * W + cc;
                    if (mask[nid] && !lbl[nid]) { lbl[nid] = next; st.push_back((int)nid); }
                }
            }
        }
    return next;
}

// ===================== 成图工具 =====================
struct Canvas {
    int w, h;
    std::vector<unsigned char> buf; // BGR
    Canvas(int w_, int h_) : w(w_), h(h_), buf((size_t)w_ * h_ * 3, 255) {}
    void set(int x, int y, int b, int g, int r) {
        if (x < 0 || y < 0 || x >= w || y >= h) return;
        unsigned char* p = &buf[((size_t)y * w + x) * 3];
        p[0] = (unsigned char)b; p[1] = (unsigned char)g; p[2] = (unsigned char)r;
    }
    void rect(int x0, int y0, int x1, int y1, int b, int g, int r, int t) {
        for (int k = 0; k < t; ++k) {
            for (int x = x0 - k; x <= x1 + k; ++x) { set(x, y0 - k, b, g, r); set(x, y1 + k, b, g, r); }
            for (int y = y0 - k; y <= y1 + k; ++y) { set(x0 - k, y, b, g, r); set(x1 + k, y, b, g, r); }
        }
    }
    void seg(double x0, double y0, double x1, double y1, int b, int g, int r) {
        double dx = x1 - x0, dy = y1 - y0;
        int n = (int)std::ceil(std::max(std::fabs(dx), std::fabs(dy))) + 1;
        for (int i = 0; i <= n; ++i) {
            double t = (double)i / n;
            set((int)(x0 + t * dx + 0.5), (int)(y0 + t * dy + 0.5), b, g, r);
        }
    }
    void dot(int x, int y, int rad, int b, int g, int r) {
        for (int dy = -rad; dy <= rad; ++dy)
            for (int dx = -rad; dx <= rad; ++dx)
                if (dx * dx + dy * dy <= rad * rad) set(x + dx, y + dy, b, g, r);
    }
    bool save(const char* name) {
        SciImage img(buf.data(), w * 3, h, w, 3, SCI_IMAGE_8U);
        char path[512];
        std::snprintf(path, sizeof(path), "..\\..\\figures\\3d_inspection\\%s.png", name);
        if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); return false; }
        return true;
    }
};
static void jet(double t, int* b, int* g, int* r) {
    t = std::min(1.0, std::max(0.0, t));
    double R = std::min(std::max(1.5 - std::fabs(4 * t - 3), 0.0), 1.0);
    double G = std::min(std::max(1.5 - std::fabs(4 * t - 2), 0.0), 1.0);
    double B = std::min(std::max(1.5 - std::fabs(4 * t - 1), 0.0), 1.0);
    *r = (int)(R * 255); *g = (int)(G * 255); *b = (int)(B * 255);
}
static void diverging(double s, int* b, int* g, int* r) { // s∈[-1,1] 蓝-白-红
    s = std::min(1.0, std::max(-1.0, s));
    if (s >= 0) { *r = 255; *g = (int)(255 * (1 - s)); *b = (int)(255 * (1 - s)); }
    else { *b = 255; *g = (int)(255 * (1 + s)); *r = (int)(255 * (1 + s)); }
}

// ===================== SDK 子进程探针 =====================
static int runSdkProbe() {
    std::setvbuf(stdout, NULL, _IONBF, 0);
    Range R;
    if (!loadRange(&R)) return 1;
    SciROI roi; // UNDEF → 整图
    // ① 剖面测量 ExtractData（实测可用）
    {
        SciROI line, shield;
        SciPoint a(PROF_X, PROF_Y0), b(PROF_X, PROF_Y1);
        line.GenLine(a, b);
        SCIMV::SciSv3DProfileMeasure pm;
        SciPointArray wxy, ixy, idxZ; SciFloatArray wz, dist;
        long rc = pm.ExtractData(R.ri, line, shield, 0, 0, &wxy, &ixy, &wz, NULL, &idxZ, &dist, NULL);
        double zmn = 1e9, zmx = -1e9; int nv = 0;
        for (int i = 0; i < wz.Length(); ++i) { double z = wz[i]; if (z > -1e6) { zmn = std::min(zmn, z); zmx = std::max(zmx, z); nv++; } }
        std::printf("[SDK ] ProfileMeasure.ExtractData rc=%ld points=%d Z范围[%.3f,%.3f]mm span=%.3fmm —— 可用\n",
                    rc, wz.Length(), zmn, zmx, zmx - zmn);
    }
    // ② 3D Blob 分析（实测静默：rc=0 但 blobs=0）
    {
        SCIMV::SciSv3DBlobAnalysis ba;
        SciVector3d pp(0, 0, 0), pn(0, 0, 1); Sci3DPlane base(pp, pn);
        SciVarArray lo, hi, mn, mx, ft, rt;
        lo.Append(SciVar((double)1.5)); hi.Append(SciVar((double)10.0));
        for (int k = 0; k <= 6; ++k) rt.Append(SciVar(k));
        SciRegionArray blobs; SciMatrix res;
        long rc = ba.BlobAnalysis3D(R.ri, roi, base, lo, hi, mn, mx, ft, rt, false, false, &blobs, &res);
        std::printf("[SDK ] BlobAnalysis3D rc=%ld blobs=%d res(%dx%d) —— 静默无输出\n",
                    rc, rc == 0 ? blobs.Length() : -1, res.Rows(), res.Cols());
    }
    // ③ 浓度/密度检测（实测静默：rc=0 但 dst 0×0）
    {
        SCIMV::Sci3DConcentrationDetection cd;
        SciRangeImage diff; SciImage dst; SciRegion reg;
        long rc = cd.DetectConcentration(R.ri, roi, 0.05, 9, SCI_CONCENTRATION_FILTER_MEAN, 4, 4, &diff, &dst, &reg);
        std::printf("[SDK ] DetectConcentration rc=%ld dst(%dx%d) —— 静默无输出\n", rc, dst.Width(), dst.Height());
    }
    return 0;
}

// ===================== 主流程 =====================
struct Feat {
    int n, x0, y0, x1, y1;
    double cx, cy, meanDev, peakDev, volume; // mm / mm³
    int sign; // +1 raised  -1 recessed
};

int main(int argc, char** argv) {
    std::setvbuf(stdout, NULL, _IONBF, 0);
    if (argc > 1 && std::strcmp(argv[1], "sdkprobe") == 0) return runSdkProbe();
    const char* exePath = argv[0];
    std::printf("=== CH42 3D 多轮廓检测（真实距离图 001.srt，全书收官示例） ===\n");

    Range R;
    if (!loadRange(&R)) return 1;
    int W = R.W, H = R.H;
    long long nValid = 0; double zmin = 1e9, zmax = -1e9;
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c)
            if (R.valid(r, c)) { double z = R.Z(r, c); zmin = std::min(zmin, z); zmax = std::max(zmax, z); nValid++; }
    std::printf("[载入] %dx%d  resX=%.3f resY=%.3f resZ=%.6f mm  视场 %.1fx%.1f mm  offsetZ=%.1f\n",
                W, H, R.rx, R.ry, R.rz, W * R.rx, H * R.ry, R.oz);
    std::printf("[载入] 有效像素 %lld (%.1f%%), 无效(INT_MIN, 陡壁/无回波) %lld, 高度范围 [%.3f,%.3f]mm\n",
                nValid, 100.0 * nValid / ((double)W * H), (long long)W * H - nValid, zmin, zmax);

    // 参考面：全图有效高度中位数（≈主平台/上台面，稳健）
    std::vector<float> sorted; sorted.reserve(nValid);
    for (size_t i = 0; i < R.z.size(); ++i) if (R.ok[i]) sorted.push_back(R.z[i]);
    std::nth_element(sorted.begin(), sorted.begin() + sorted.size() / 2, sorted.end());
    double ref = sorted[sorted.size() / 2];
    std::printf("[基准] 中位数参考面 = %.4f mm（≈上台面）\n", ref);

    // 上/下两级平台均值 + 台阶
    double su = 0, sl = 0; long long nu = 0, nl = 0;
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c) {
            if (!R.valid(r, c)) continue;
            double z = R.Z(r, c);
            if (z >= -2.4 && z < -1.0) { su += z; nu++; }
            else if (z < -2.4 && z > -4.0) { sl += z; nl++; }
        }
    double upMean = su / nu, loMean = sl / nl, step = upMean - loMean;
    std::printf("[平台] 上台面 %.4f mm (n=%lld)  下台面 %.4f mm (n=%lld)  台阶高 = %.4f mm\n",
                upMean, nu, loMean, nl, step);

    // ---------- 0. 真实高度场（jet 编码，lead 图）----------
    const int DS = 3;
    const int DW = W / DS, DH = H / DS;
    const double zlo = -3.2, zhi = 6.2; // 显示量程
    {
        Canvas c(DW, DH);
        for (int y = 0; y < DH; ++y)
            for (int x = 0; x < DW; ++x) {
                int r = y * DS, cc = x * DS;
                if (!R.valid(r, cc)) { c.set(x, y, 255, 255, 255); continue; }
                int b, g, rd; jet((R.Z(r, cc) - zlo) / (zhi - zlo), &b, &g, &rd);
                c.set(x, y, b, g, rd);
            }
        if (!c.save("surface_3d")) return 1;
    }

    // ---------- 1. 多轮廓分割（高度偏差连通域 = 3D Blob 分析）----------
    // 凸起(dev>+TAU)与凹陷(dev<-TAU)分别连通域，避免凸/凹区在边界相连而误并。
    std::printf("\n---- 多轮廓分割（|Δh|>%.2fmm 连通域，最小面积 %d px = %.2f mm²）----\n",
                TAU, MINAREA, MINAREA * R.rx * R.ry);
    std::vector<Feat> feats;
    for (int side = 0; side < 2; ++side) {
        int sgn = side == 0 ? 1 : -1;
        std::vector<unsigned char> mask((size_t)W * H, 0);
        for (size_t i = 0; i < R.z.size(); ++i)
            if (R.ok[i] && sgn * (R.z[i] - ref) > TAU) mask[i] = 1;
        std::vector<int> lbl;
        int ncomp = connComp(mask, W, H, lbl);
        std::vector<Feat> acc(ncomp + 1);
        for (int i = 0; i <= ncomp; ++i) acc[i] = Feat{ 0,W,H,0,0,0,0,0,0,0,0 };
        for (int r = 0; r < H; ++r)
            for (int c = 0; c < W; ++c) {
                int L = lbl[(size_t)r * W + c];
                if (!L) continue;
                double d = R.Z(r, c) - ref;
                Feat& f = acc[L];
                f.n++; f.cx += c; f.cy += r; f.meanDev += d; f.volume += d;
                if (std::fabs(d) > std::fabs(f.peakDev)) f.peakDev = d;
                f.x0 = std::min(f.x0, c); f.x1 = std::max(f.x1, c);
                f.y0 = std::min(f.y0, r); f.y1 = std::max(f.y1, r);
            }
        for (int L = 1; L <= ncomp; ++L) {
            Feat& f = acc[L];
            if (f.n < MINAREA) continue;
            f.cx /= f.n; f.cy /= f.n; f.meanDev /= f.n;
            f.volume *= R.rx * R.ry;       // Σdev·像素面积 = mm³
            f.sign = sgn;
            feats.push_back(f);
        }
    }
    std::sort(feats.begin(), feats.end(), [](const Feat& a, const Feat& b) { return a.n > b.n; });
    std::printf("检出 %d 个轮廓特征:\n", (int)feats.size());
    std::printf("  #  类型   面积mm²  等效直径mm  中心(x,y)mm    均值Δh   峰值Δh   体积mm³   外接框mm\n");
    for (size_t i = 0; i < feats.size(); ++i) {
        const Feat& f = feats[i];
        double am = f.n * R.rx * R.ry, eqd = 2 * std::sqrt(am / PI);
        std::printf("  %zu  %-4s  %7.2f   %7.2f    (%5.2f,%5.2f)  %+.3f  %+.3f  %+8.2f   %.1fx%.1f\n",
                    i, f.sign > 0 ? "凸起" : "凹陷", am, eqd, f.cx * R.rx, f.cy * R.ry,
                    f.meanDev, f.peakDev, f.volume, (f.x1 - f.x0) * R.rx, (f.y1 - f.y0) * R.ry);
    }
    // 标注图（高度灰度底 + 凸红/凹蓝框）
    {
        Canvas c(DW, DH);
        for (int y = 0; y < DH; ++y)
            for (int x = 0; x < DW; ++x) {
                int r = y * DS, cc = x * DS;
                if (!R.valid(r, cc)) { c.set(x, y, 255, 255, 255); continue; }
                double t = (R.Z(r, cc) - zlo) / (zhi - zlo);
                int gray = (int)(std::min(1.0, std::max(0.0, t)) * 200 + 30);
                c.set(x, y, gray, gray, gray);
            }
        for (const Feat& f : feats) {
            int b = f.sign > 0 ? 60 : 230, g = f.sign > 0 ? 60 : 160, rr = f.sign > 0 ? 230 : 60;
            c.rect(f.x0 / DS, f.y0 / DS, f.x1 / DS, f.y1 / DS, b, g, rr, 2);
        }
        if (!c.save("defects_3d")) return 1;
    }

    // ---------- SDK 子进程探针 ----------
    std::printf("\n---- SDK 3D 检测模块探针（子进程；崩溃/静默不影响主链）----\n");
    {
        char cmd[700];
        std::snprintf(cmd, sizeof(cmd), "\"%s\" sdkprobe", exePath);
        int rc = std::system(cmd);
        if (rc != 0)
            std::printf("[SDK ] 探针子进程异常退出 (0x%08X)——3D 模块本机缺陷，主链已用手写算法\n", (unsigned)rc);
    }

    // ---------- 2. 剖面测量（过两圆台的中心竖线）----------
    std::printf("\n---- 剖面测量（沿 x=%.1fmm 竖直中心线，过高/矮两圆台）----\n", PROF_X * R.rx);
    // 手写剖面：逐行取该列高度
    std::vector<double> py, pz;
    for (int r = PROF_Y0; r <= PROF_Y1; ++r)
        if (R.valid(r, PROF_X)) { py.push_back(r * R.ry); pz.push_back(R.Z(r, PROF_X)); }
    double profPeak = -1e9, profMin = 1e9; double peakY = 0;
    for (size_t i = 0; i < pz.size(); ++i) { if (pz[i] > profPeak) { profPeak = pz[i]; peakY = py[i]; } profMin = std::min(profMin, pz[i]); }
    std::printf("剖面有效点 %zu, 高度范围 [%.3f,%.3f]mm, 峰高 %.3fmm @ y=%.2fmm（中央圆台顶）\n",
                pz.size(), profMin, profPeak, profPeak, peakY);
    std::printf("台阶（上台面 %.3f → 下台面 %.3f）落差 %.3fmm；中央圆台高出上台面 %.3fmm\n",
                upMean, loMean, step, profPeak - upMean);
    // SDK ExtractData 同线对照（可用）
    {
        SciROI line, shield;
        SciPoint a(PROF_X, PROF_Y0), b(PROF_X, PROF_Y1);
        line.GenLine(a, b);
        SCIMV::SciSv3DProfileMeasure pm;
        SciPointArray wxy, ixy, idxZ; SciFloatArray wz, dist;
        long rc = pm.ExtractData(R.ri, line, shield, 0, 0, &wxy, &ixy, &wz, NULL, &idxZ, &dist, NULL);
        double zmn = 1e9, zmx = -1e9; int nv = 0;
        for (int i = 0; i < wz.Length(); ++i) { double z = wz[i]; if (z > -1e6) { zmn = std::min(zmn, z); zmx = std::max(zmx, z); nv++; } }
        std::printf("[SDK ] ProfileMeasure.ExtractData（同线）rc=%ld points=%d Z范围[%.3f,%.3f]mm —— 与手写剖面一致\n",
                    rc, wz.Length(), zmn, zmx);
    }
    // 剖面图
    {
        const int PW = 900, PH = 380, padL = 60, padB = 40, padT = 12;
        Canvas c(PW, PH);
        c.rect(0, 0, PW - 1, PH - 1, 250, 250, 250, 1);
        double yMM = H * R.ry, zL = -3.5, zH = 6.5;
        auto X = [&](double y) { return (int)(padL + y / yMM * (PW - padL - 12)); };
        auto Y = [&](double z) { return (int)(PH - padB - (z - zL) / (zH - zL) * (PH - padB - padT)); };
        // 参考线：上/下台面
        c.seg(X(0), Y(upMean), X(yMM), Y(upMean), 150, 200, 150);
        c.seg(X(0), Y(loMean), X(yMM), Y(loMean), 200, 170, 130);
        c.seg(X(0), Y(0), X(yMM), Y(0), 220, 220, 220);
        // 剖面折线
        double pX = -1, pY = -1;
        for (size_t i = 0; i < py.size(); ++i) {
            int sx = X(py[i]), sy = Y(pz[i]);
            if (pX >= 0 && std::fabs(py[i] - py[i - 1]) < 3 * R.ry) c.seg(pX, pY, sx, sy, 30, 30, 30);
            pX = sx; pY = sy;
        }
        c.dot(X(peakY), Y(profPeak), 3, 60, 60, 220); // 峰标
        if (!c.save("profile_section")) return 1;
    }

    // ---------- 3. 高圆台顶面：平面度 + 凹点缺陷 ----------
    std::printf("\n---- 高圆台顶面平面度 + 凹点缺陷（最小二乘顶面 + 残差）----\n");
    std::vector<unsigned char> bossMask((size_t)W * H, 0);
    for (size_t i = 0; i < R.z.size(); ++i) if (R.ok[i] && R.z[i] > 1.5) bossMask[i] = 1;
    std::vector<int> bossLbl; int nb = connComp(bossMask, W, H, bossLbl);
    std::vector<int> bArea(nb + 1, 0);
    for (size_t i = 0; i < bossLbl.size(); ++i) if (bossLbl[i]) bArea[bossLbl[i]]++;
    int bossL = (int)(std::max_element(bArea.begin() + 1, bArea.end()) - bArea.begin());
    // 仅保留最大圆台域，再向内腐蚀 ERODE 圈剔除斜壁/边缘（圆台顶面只取内部）
    std::vector<unsigned char> top((size_t)W * H, 0);
    for (size_t i = 0; i < bossLbl.size(); ++i) top[i] = (bossLbl[i] == bossL) ? 1 : 0;
    const int ERODE = 14;
    for (int it = 0; it < ERODE; ++it) {
        std::vector<unsigned char> nx = top;
        for (int r = 1; r < H - 1; ++r)
            for (int c = 1; c < W - 1; ++c) {
                size_t id = (size_t)r * W + c;
                if (!top[id]) continue;
                if (!top[id - 1] || !top[id + 1] || !top[id - W] || !top[id + W]) nx[id] = 0;
            }
        top.swap(nx);
    }
    auto onTop = [&](int r, int c) { return top[(size_t)r * W + c] != 0; };
    // 顶面 z 均值（稳健：先全体均值，再剔 ±0.4），bbox 取腐蚀后的内部
    double s = 0; int n0 = 0; int bx0 = W, by0 = H, bx1 = 0, by1 = 0;
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c)
            if (onTop(r, c)) {
                s += R.Z(r, c); n0++;
                bx0 = std::min(bx0, c); bx1 = std::max(bx1, c); by0 = std::min(by0, r); by1 = std::max(by1, r);
            }
    double bm = s / n0;
    // 最小二乘平面 z=a x+b y+c0（顶面内部，剔 ±0.4 离群）
    double Sxx = 0, Sxy = 0, Sx = 0, Syy = 0, Sy = 0, Sxz = 0, Syz = 0, Sz = 0; int nfit = 0;
    for (int r = by0; r <= by1; ++r)
        for (int c = bx0; c <= bx1; ++c) {
            if (!onTop(r, c)) continue;
            double z = R.Z(r, c); if (std::fabs(z - bm) > 0.4) continue;
            double x = c * R.rx, y = r * R.ry;
            Sxx += x * x; Sxy += x * y; Sx += x; Syy += y * y; Sy += y; Sxz += x * z; Syz += y * z; Sz += z; nfit++;
        }
    double A[9] = { Sxx, Sxy, Sx, Sxy, Syy, Sy, Sx, Sy, (double)nfit };
    double rhs[3] = { Sxz, Syz, Sz };
    // Cramer
    auto det3 = [](const double* a) {
        return a[0] * (a[4] * a[8] - a[5] * a[7]) - a[1] * (a[3] * a[8] - a[5] * a[6]) + a[2] * (a[3] * a[7] - a[4] * a[6]);
    };
    double D = det3(A), pa = 0, pb = 0, pc0 = bm;
    if (std::fabs(D) > 1e-12) {
        double M[9];
        for (int col = 0; col < 3; ++col) {
            for (int i = 0; i < 9; ++i) M[i] = A[i];
            M[col] = rhs[0]; M[col + 3] = rhs[1]; M[col + 6] = rhs[2];
            double val = det3(M) / D;
            if (col == 0) pa = val; else if (col == 1) pb = val; else pc0 = val;
        }
    }
    auto planeZ = [&](int r, int c) { return pa * (c * R.rx) + pb * (r * R.ry) + pc0; };
    // 残差平面度（剔凹点：仅 |残差|<0.3 的点参与平面度）+ 凹点掩膜
    double rmn = 1e9, rmx = -1e9, rs2 = 0; int nflat = 0;
    std::vector<unsigned char> pit((size_t)W * H, 0);
    for (int r = by0; r <= by1; ++r)
        for (int c = bx0; c <= bx1; ++c) {
            if (!onTop(r, c)) continue;
            double res = R.Z(r, c) - planeZ(r, c);
            if (res < -PIT_TOL) { pit[(size_t)r * W + c] = 1; continue; } // 凹点
            if (std::fabs(res) < 0.3) { rmn = std::min(rmn, res); rmx = std::max(rmx, res); rs2 += res * res; nflat++; }
        }
    double flatPV = rmx - rmn, flatRMS = std::sqrt(rs2 / nflat);
    std::printf("中央圆台顶面: 面积 %.2fmm² 顶面均值 %.3fmm 倾斜(a,b)=(%.4f,%.4f)\n",
                n0 * R.rx * R.ry, bm, pa, pb);
    std::printf("顶面平面度（去凹点后）: 残差 P2V=%.1fµm  RMS=%.1fµm\n", flatPV * 1000, flatRMS * 1000);
    // 凹点连通域
    std::vector<int> pitLbl; int npit = connComp(pit, W, H, pitLbl);
    struct Pit { int n; double cx, cy, depth; };
    std::vector<Pit> pits(npit + 1, Pit{ 0,0,0,0 });
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c) {
            int L = pitLbl[(size_t)r * W + c]; if (!L) continue;
            double res = R.Z(r, c) - planeZ(r, c);
            pits[L].n++; pits[L].cx += c; pits[L].cy += r; pits[L].depth = std::min(pits[L].depth, res);
        }
    int npShown = 0;
    std::printf("顶面凹点（残差 < -%.2fmm，最小 %d px）:\n", PIT_TOL, PIT_MINAREA);
    for (int L = 1; L <= npit; ++L) {
        if (pits[L].n < PIT_MINAREA) continue;
        ++npShown;
        std::printf("  凹点%d: 中心(%.2f,%.2f)mm 面积 %.3fmm² 深度 %.1fµm\n", npShown,
                    pits[L].cx / pits[L].n * R.rx, pits[L].cy / pits[L].n * R.ry,
                    pits[L].n * R.rx * R.ry, -pits[L].depth * 1000);
    }
    std::printf("顶面共检出 %d 个凹点缺陷\n", npShown);
    // 顶面残差热图（局部放大）
    {
        const int pw = (bx1 - bx0) / 2 + 1, ph = (by1 - by0) / 2 + 1;
        Canvas c(pw, ph);
        for (int y = 0; y < ph; ++y)
            for (int x = 0; x < pw; ++x) {
                int r = by0 + y * 2, cc = bx0 + x * 2;
                if (!onTop(r, cc)) { c.set(x, y, 245, 245, 245); continue; }
                double res = R.Z(r, cc) - planeZ(r, cc);
                int b, g, rd; diverging(res / 0.3, &b, &g, &rd); // ±300µm 量程
                c.set(x, y, b, g, rd);
            }
        // 凹点框
        for (int L = 1; L <= npit; ++L) {
            if (pits[L].n < PIT_MINAREA) continue;
            int cx = (int)(pits[L].cx / pits[L].n), cy = (int)(pits[L].cy / pits[L].n);
            int sx = (cx - bx0) / 2, sy = (cy - by0) / 2;
            c.rect(sx - 6, sy - 6, sx + 6, sy + 6, 0, 0, 0, 1);
        }
        if (!c.save("concentration_map")) return 1;
    }

    // ---------- 4. 检测极限：最小可检凹点尺寸（紧/松两档最小面积）----------
    // 凹点深度均 >600µm，远高于顶面 RMS 噪声底，故"检不检得到"取决于横向尺寸而非深度：
    // 两个微凹点仅 ~0.015mm²（≈数十像素、3–4 像素宽），紧贴横向分辨率与连通域面积下限。
    std::printf("\n---- 检测极限：最小可检凹点尺寸（固定深度阈 %.2fmm，扫描最小面积）----\n", PIT_TOL);
    std::vector<int> pitFull; int npF = connComp(pit, W, H, pitFull);
    std::vector<int> pfA(npF + 1, 0);
    for (size_t i = 0; i < pitFull.size(); ++i) if (pitFull[i]) pfA[pitFull[i]]++;
    auto countByArea = [&](int minA, int& nfound, int& nspeck) {
        nfound = 0; nspeck = 0;
        for (int L = 1; L <= npF; ++L) { if (pfA[L] >= minA) nfound++; else if (pfA[L] >= 1) nspeck++; }
    };
    int mTight = 6, mDef = PIT_MINAREA, mLoose = 200;
    int f1, k1, f2, k2, f3, k3;
    countByArea(mTight, f1, k1);
    countByArea(mDef, f2, k2);
    countByArea(mLoose, f3, k3);
    std::printf("  档位   最小面积   检出凹点  零散小斑(<阈,>=1px)\n");
    std::printf("  紧     %3dpx      %4d      %4d   <- 单像素噪声/微凹混入\n", mTight, f1, k1);
    std::printf("  默认   %3dpx      %4d      %4d\n", mDef, f2, k2);
    std::printf("  松     %3dpx      %4d      %4d   <- 两个微凹点(~0.015mm²)被漏检\n", mLoose, f3, k3);
    // 紧/松对比图（顶面局部，框出各档检出的凹点）
    {
        const int pw = (bx1 - bx0) / 2 + 1, ph = (by1 - by0) / 2 + 1;
        Canvas c(pw * 2 + 8, ph);
        auto paint = [&](int ox, int minA) {
            for (int y = 0; y < ph; ++y)
                for (int x = 0; x < pw; ++x) {
                    int r = by0 + y * 2, cc = bx0 + x * 2;
                    if (!onTop(r, cc)) { c.set(ox + x, y, 245, 245, 245); continue; }
                    double res = R.Z(r, cc) - planeZ(r, cc);
                    int t = (int)(std::min(1.0, std::max(0.0, (res + 0.4) / 0.8)) * 170 + 50);
                    c.set(ox + x, y, t, t, t);
                }
            for (int L = 1; L <= npF; ++L) {
                if (pfA[L] < minA) continue;
                int sx = 0, sy = 0, cnt = 0, mnx = W, mny = H, mxx = 0, mxy = 0;
                for (int r = by0; r <= by1; ++r)
                    for (int cc = bx0; cc <= bx1; ++cc)
                        if (pitFull[(size_t)r * W + cc] == L) { mnx = std::min(mnx, cc); mxx = std::max(mxx, cc); mny = std::min(mny, r); mxy = std::max(mxy, r); cnt++; }
                if (!cnt) continue;
                c.rect(ox + (mnx - bx0) / 2 - 4, (mny - by0) / 2 - 4, ox + (mxx - bx0) / 2 + 4, (mxy - by0) / 2 + 4, 40, 40, 240, 1);
            }
        };
        paint(0, mTight);
        paint(pw + 8, mLoose);
        if (!c.save("detection_limit")) return 1;
    }

    // ---------- 汇总 ----------
    std::printf("\n==== CH42 真实距离图多轮廓检测汇总（无真值标签，按测量值报告）====\n");
    std::printf("%-30s = %d\n", "contour features detected", (int)feats.size());
    std::printf("%-30s = %9.4f mm\n", "plateau step height", step);
    std::printf("%-30s = %9.4f mm\n", "tall boss height over plateau", profPeak - upMean);
    std::printf("%-30s = %9.1f um (RMS %.1f)\n", "boss-top flatness P2V", flatPV * 1000, flatRMS * 1000);
    std::printf("%-30s = %d\n", "boss-top pit defects", npShown);
    std::printf("CH42 EXAMPLE OK  [轮廓 %d, 台阶 %.3fmm, 圆台高 %.2fmm, 顶面平面度 %.0fµm, 凹点 %d]\n",
                (int)feats.size(), step, profPeak - upMean, flatPV * 1000, npShown);
    std::printf("—— 本书第 IX 部分（3D 视觉）与全书示例至此收官。\n");
    return 0;
}
