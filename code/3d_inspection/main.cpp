#pragma warning(disable : 4828) // SDK 头文件为 GBK 编码，屏蔽 /utf-8 下的字符集警告
#define _USE_MATH_DEFINES       // MSVC 下启用 M_PI
#include "SciData.h"
#include "Sci3DData.h"
// 三个 3D 检测模块头文件的 dllexport/dllimport 约定彼此相反，本 SDK 对 export/import
// 混链是宽容的（SciData.h 自身即无条件 dllexport 仍能链接），故不再手动操纵 DLL_EXPORTS。
#include "SciSv3DBlobAnalysis.h"
#include "SciSv3DProfileMeasure.h"
#include "SciSv3DConcentrationDetection.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <vector>

// ============================================================
// 第 42 章 3D 检测：高度图缺陷检测（全书收官示例）
//   1. 合成"涂层平板"高度图 + 植入缺陷（凸起/凹陷/划痕/浓度纹理异常）
//   2. 3D Blob 分析：按高度偏差阈值连通域分析 → 体积/高度/面积 + 凸凹分类
//   3. 剖面测量：沿穿过三凸起的直线抽取高度剖面 → 峰高 vs 真值
//   4. 浓度/密度缺陷：局部高度方差 > 阈值 → 统计型缺陷（非几何）
//   5. 检测极限：0.2mm 凸起 vs σ=0.02mm 噪声，两档容差的误检/漏检
//   SDK 模块（3DBlob/Concentration/Profile）以子进程探针调用，主算法手写兜底。
// ============================================================

static const int W = 320, H = 240;
static const double PIX = 0.1;   // 横向分辨率 mm/px（32mm x 24mm 视野）
static const double PIXA = PIX * PIX; // 像素面积 mm^2
static const double BASE = 5.0;  // 涂层平板基准高度 mm
static const double NOISE = 0.02; // 全局高度噪声 σ mm
static const double ROUGH = 0.05; // 浓度区附加微观粗糙度 σ mm
static const double RESZ = 0.001; // SciRangeImage 高度量化 mm/count

// ---------------- 缺陷真值 ----------------
struct Defect {
    const char* name;
    int type;        // 0=bump 1=dent 2=scratch 3=concentration(texture)
    double cx, cy;   // 中心（凸/凹/纹理区中心）像素
    double mag;      // 高度幅值 mm（凸正凹负）
};
// 三凸起共线（y=60，供剖面测量）；两凹陷（y=150）；划痕；浓度纹理区
static const Defect GT[] = {
    { "bump_0.2", 0,  70, 60,  0.2 },
    { "bump_0.5", 0, 160, 60,  0.5 },
    { "bump_1.0", 0, 250, 60,  1.0 },
    { "dent_a",   1,  90,150, -0.3 },
    { "dent_b",   1, 210,150, -0.3 },
    { "scratch",  2, 160,195, -0.4 },
    { "rough",    3, 209,108,  0.0 }, // 浓度区中心 (x[170,248],y[88,128])
};
static const int NGT = (int)(sizeof(GT) / sizeof(GT[0]));
// 浓度纹理区矩形真值（与几何缺陷留出间隔，便于膨胀排除）
static const int RX0 = 170, RX1 = 248, RY0 = 88, RY1 = 128;
// 划痕端点
static const double SCR_AX = 50, SCR_AY = 185, SCR_BX = 270, SCR_BY = 205;
// 剖面测量直线（穿过三凸起）
static const int PROF_Y = 60, PROF_X0 = 20, PROF_X1 = 300;

// 平顶圆盘（升余弦边）：plateau 半径 8、过渡 4px → 外径 12
static double discProfile(double r, double Rp, double edge) {
    if (r <= Rp) return 1.0;
    if (r >= Rp + edge) return 0.0;
    return 0.5 * (1.0 + std::cos(M_PI * (r - Rp) / edge));
}

// ---------------- 合成高度图（mm，float） ----------------
static std::vector<double> makeSurface() {
    std::vector<double> h((size_t)W * H, BASE);
    // 凸起 / 凹陷：平顶圆盘
    for (int i = 0; i < NGT; ++i) {
        if (GT[i].type != 0 && GT[i].type != 1) continue;
        for (int y = 0; y < H; ++y)
            for (int x = 0; x < W; ++x) {
                double dx = x - GT[i].cx, dy = y - GT[i].cy;
                double r = std::sqrt(dx * dx + dy * dy);
                h[(size_t)y * W + x] += GT[i].mag * discProfile(r, 8.0, 4.0);
            }
    }
    // 划痕：沿线段的升余弦沟槽（plateau 半宽 1、过渡 2 → 半宽 3）
    {
        double vx = SCR_BX - SCR_AX, vy = SCR_BY - SCR_AY, len2 = vx * vx + vy * vy;
        for (int y = 0; y < H; ++y)
            for (int x = 0; x < W; ++x) {
                double t = ((x - SCR_AX) * vx + (y - SCR_AY) * vy) / len2;
                t = t < 0 ? 0 : (t > 1 ? 1 : t);
                double px = SCR_AX + t * vx, py = SCR_AY + t * vy;
                double d = std::sqrt((x - px) * (x - px) + (y - py) * (y - py));
                h[(size_t)y * W + x] += (-0.4) * discProfile(d, 1.0, 2.0);
            }
    }
    // 全局高斯噪声 + 浓度区附加粗糙度（区内方差抬升，均值不变）
    std::mt19937 rng(42);
    std::normal_distribution<double> gn(0.0, NOISE), gr(0.0, ROUGH);
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
            double v = gn(rng);
            if (x >= RX0 && x <= RX1 && y >= RY0 && y <= RY1) v += gr(rng);
            h[(size_t)y * W + x] += v;
        }
    return h;
}

// ---------------- 颜色/绘图工具 ----------------
struct Canvas {
    int w, h;
    std::vector<unsigned char> buf; // BGR
    Canvas(int w_, int h_) : w(w_), h(h_), buf((size_t)w_ * h_ * 3, 255) {}
    void set(int x, int y, int b, int g, int r) {
        if (x < 0 || y < 0 || x >= w || y >= h) return;
        unsigned char* p = &buf[((size_t)y * w + x) * 3];
        p[0] = (unsigned char)b; p[1] = (unsigned char)g; p[2] = (unsigned char)r;
    }
    void vspan(int x, int y0, int y1, int b, int g, int r) {
        if (y0 > y1) std::swap(y0, y1);
        for (int y = y0; y <= y1; ++y) set(x, y, b, g, r);
    }
    void rect(int x0, int y0, int x1, int y1, int b, int g, int r, int t) {
        for (int k = 0; k < t; ++k) {
            for (int x = x0 - k; x <= x1 + k; ++x) { set(x, y0 - k, b, g, r); set(x, y1 + k, b, g, r); }
            for (int y = y0 - k; y <= y1 + k; ++y) { set(x0 - k, y, b, g, r); set(x1 + k, y, b, g, r); }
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

// jet 风格 colormap：t∈[0,1] → BGR
static void jet(double t, int& b, int& g, int& r) {
    t = t < 0 ? 0 : (t > 1 ? 1 : t);
    double fr = std::min(std::max(1.5 - std::fabs(4 * t - 3), 0.0), 1.0);
    double fg = std::min(std::max(1.5 - std::fabs(4 * t - 2), 0.0), 1.0);
    double fb = std::min(std::max(1.5 - std::fabs(4 * t - 1), 0.0), 1.0);
    r = (int)(fr * 255 + 0.5); g = (int)(fg * 255 + 0.5); b = (int)(fb * 255 + 0.5);
}

static bool saveGray(const std::vector<unsigned char>& buf, int w, int h, const char* name) {
    SciImage img(const_cast<unsigned char*>(buf.data()), w, h, w, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\3d_inspection\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); return false; }
    return true;
}

// ---------------- 构造 SciRangeImage（SDK 探针的数据桥） ----------------
static std::vector<unsigned short> toCounts(const std::vector<double>& h) {
    std::vector<unsigned short> u((size_t)W * H);
    for (size_t i = 0; i < u.size(); ++i) {
        double c = h[i] / RESZ;
        if (c < 1) c = 1;
        if (c > 65535) c = 65535;
        u[i] = (unsigned short)(c + 0.5);
    }
    return u;
}

// ============================================================
// SDK 探针（子进程）：3DBlob / Concentration / Profile
// 3D 模块在本机历来 inert 或崩溃，故隔离到子进程，主流程用手写算法兜底。
// ============================================================
static int probeBlob() {
    std::vector<double> h = makeSurface();
    std::vector<unsigned short> u = toCounts(h);
    SciRangeImage ri(u.data(), W, H, W * (int)sizeof(unsigned short), SCI_DATA_USHORT,
                     1.0, 65535.0, RESZ, 0.0, PIX, 0.0, PIX, 0.0);
    SciROI roi; // UNDEF → 整图
    SciVector3d pp(0, 0, (float)BASE), pn(0, 0, 1);
    Sci3DPlane base(pp, pn);
    SciVarArray lo, hi, mn, mx, ft, rt;
    lo.Append(SciVar((double)(BASE + 0.12)));  // 凸起：高度高阈值
    hi.Append(SciVar((double)(BASE + 10.0)));
    for (int k = 0; k <= 6; ++k) rt.Append(SciVar(k)); // 请求若干结果特征
    SCIMV::SciSv3DBlobAnalysis ba;
    SciRegionArray blobs;
    SciMatrix res;
    long rc = ba.BlobAnalysis3D(ri, roi, base, lo, hi, mn, mx, ft, rt, false, false, &blobs, &res);
    std::printf("[SDK ] BlobAnalysis3D rc=%ld blobs=%d res(%dx%d)\n",
                rc, rc == 0 ? blobs.Length() : -1, res.Rows(), res.Cols());
    return 0;
}

static int probeConc() {
    std::vector<double> h = makeSurface();
    std::vector<unsigned short> u = toCounts(h);
    SciRangeImage ri(u.data(), W, H, W * (int)sizeof(unsigned short), SCI_DATA_USHORT,
                     1.0, 65535.0, RESZ, 0.0, PIX, 0.0, PIX, 0.0);
    SciROI roi;
    SCIMV::Sci3DConcentrationDetection cd;
    SciRangeImage diff;
    SciImage dst;
    SciRegion reg;
    // delta 阈值, blockSize 滤波核, method=MEAN, moveSpaceX/Y 邻域
    long rc = cd.DetectConcentration(ri, roi, 0.035, 9, SCI_CONCENTRATION_FILTER_MEAN, 4, 4, &diff, &dst, &reg);
    std::printf("[SDK ] DetectConcentration rc=%ld dst(%dx%d)\n", rc, dst.Width(), dst.Height());
    return 0;
}

static int probeProfile() {
    std::vector<double> h = makeSurface();
    std::vector<unsigned short> u = toCounts(h);
    SciRangeImage ri(u.data(), W, H, W * (int)sizeof(unsigned short), SCI_DATA_USHORT,
                     1.0, 65535.0, RESZ, 0.0, PIX, 0.0, PIX, 0.0);
    SciROI line, shield;
    SciPoint a(PROF_X0, PROF_Y), b(PROF_X1, PROF_Y);
    line.GenLine(a, b);
    SCIMV::SciSv3DProfileMeasure pm;
    SciPointArray wxy, ixy, idxZ;
    SciFloatArray wz, dist;
    long rc = pm.ExtractData(ri, line, shield, 0, 0, &wxy, &ixy, &wz, NULL, &idxZ, &dist, NULL);
    if (rc != 0 || wz.Length() == 0) {
        std::printf("[SDK ] Profile ExtractData rc=%ld points=%d（inert）\n", rc, wz.Length());
        return 0;
    }
    double zmin = 1e9, zmax = -1e9;
    for (int i = 0; i < wz.Length(); ++i) { double z = wz[i]; if (z < zmin) zmin = z; if (z > zmax) zmax = z; }
    std::printf("[SDK ] Profile ExtractData rc=%ld points=%d Z范围[%.3f,%.3f]mm 峰高%.3fmm (GT基准%.1f+1.0凸起)\n",
                rc, wz.Length(), zmin, zmax, zmax - BASE, BASE);
    return 0;
}

// ============================================================
// 手写主算法
// ============================================================
struct Blob {
    int n;                       // 像素数
    double cx, cy, meanDev, maxAbsDev, volume; // meanDev 带符号
    int x0, y0, x1, y1;
    int type;                    // 0=bump 1=dent
};

// 4 连通域分析：|dev|>tol 的像素，dev=h-ref
static std::vector<Blob> blobAnalysis(const std::vector<double>& dev, double tol, int minArea,
                                      std::vector<unsigned char>* labelOut = nullptr) {
    std::vector<unsigned char> on((size_t)W * H, 0);
    for (size_t i = 0; i < on.size(); ++i) if (std::fabs(dev[i]) > tol) on[i] = 1;
    std::vector<unsigned char> used((size_t)W * H, 0);
    std::vector<int> stk;
    std::vector<Blob> out;
    for (int s = 0; s < W * H; ++s) {
        if (on[s] != 1 || used[s]) continue;
        stk.assign(1, s); used[s] = 1;
        std::vector<int> comp;
        while (!stk.empty()) {
            int i = stk.back(); stk.pop_back(); comp.push_back(i);
            int x = i % W, y = i / W;
            const int nb[4][2] = { {1,0},{-1,0},{0,1},{0,-1} };
            for (int k = 0; k < 4; ++k) {
                int nx = x + nb[k][0], ny = y + nb[k][1];
                if (nx < 0 || nx >= W || ny < 0 || ny >= H) continue;
                int j = ny * W + nx;
                if (on[j] == 1 && !used[j]) { used[j] = 1; stk.push_back(j); }
            }
        }
        if ((int)comp.size() < minArea) continue;
        Blob bl; bl.n = (int)comp.size();
        double sx = 0, sy = 0, sd = 0, sv = 0, ma = 0;
        bl.x0 = W; bl.y0 = H; bl.x1 = 0; bl.y1 = 0;
        for (int idx : comp) {
            int x = idx % W, y = idx / W;
            sx += x; sy += y; sd += dev[idx]; sv += dev[idx];
            ma = std::max(ma, std::fabs(dev[idx]));
            bl.x0 = std::min(bl.x0, x); bl.x1 = std::max(bl.x1, x);
            bl.y0 = std::min(bl.y0, y); bl.y1 = std::max(bl.y1, y);
            if (labelOut) (*labelOut)[idx] = 255;
        }
        bl.cx = sx / bl.n; bl.cy = sy / bl.n;
        bl.meanDev = sd / bl.n; bl.maxAbsDev = ma;
        bl.volume = sv * PIXA;       // sum(dev[mm]) * 像素面积 = mm^3
        bl.type = bl.meanDev > 0 ? 0 : 1;
        out.push_back(bl);
    }
    return out;
}

// 把某缺陷真值匹配到检测 blob（按中心距离）
static int matchBlob(const std::vector<Blob>& bs, double cx, double cy, double tolPx) {
    int best = -1; double bd = tolPx;
    for (int i = 0; i < (int)bs.size(); ++i) {
        double d = std::hypot(bs[i].cx - cx, bs[i].cy - cy);
        if (d < bd) { bd = d; best = i; }
    }
    return best;
}

int main(int argc, char** argv) {
    std::setvbuf(stdout, NULL, _IONBF, 0);
    if (argc > 1 && std::strcmp(argv[1], "probe_blob") == 0) return probeBlob();
    if (argc > 1 && std::strcmp(argv[1], "probe_conc") == 0) return probeConc();
    if (argc > 1 && std::strcmp(argv[1], "probe_prof") == 0) return probeProfile();
    const char* exe = argv[0];

    std::printf("=== CH42 3D 检测（全书收官示例）===\n");

    // ---------- 1. 合成高度图 ----------
    std::vector<double> h = makeSurface();
    double hmin = 1e9, hmax = -1e9;
    for (double v : h) { hmin = std::min(hmin, v); hmax = std::max(hmax, v); }
    std::printf("[场景] %dx%d 高度图, 像素 %.2fmm, 基准 %.1fmm, 高度范围 [%.3f,%.3f]mm, 噪声 σ=%.3fmm\n",
                W, H, PIX, BASE, hmin, hmax, NOISE);
    std::printf("[真值] %d 缺陷: 凸起 0.2/0.5/1.0, 凹陷 -0.3x2, 划痕 -0.4, 浓度纹理区 σ=%.3fmm\n", NGT, ROUGH);
    for (int i = 0; i < NGT; ++i)
        std::printf("       #%d %-10s type=%d 中心(%.0f,%.0f) 幅值 %+.2fmm\n",
                    i, GT[i].name, GT[i].type, GT[i].cx, GT[i].cy, GT[i].mag);

    // 高度编码彩图
    {
        Canvas c(W, H);
        for (int y = 0; y < H; ++y)
            for (int x = 0; x < W; ++x) {
                double t = (h[(size_t)y * W + x] - hmin) / (hmax - hmin);
                int b, g, r; jet(t, b, g, r);
                c.set(x, y, b, g, r);
            }
        if (!c.save("surface_3d")) return 1;
    }
    // SciRangeImage 桥（16bit PNG）
    {
        std::vector<unsigned short> u = toCounts(h);
        SciRangeImage ri(u.data(), W, H, W * (int)sizeof(unsigned short), SCI_DATA_USHORT,
                         1.0, 65535.0, RESZ, 0.0, PIX, 0.0, PIX, 0.0);
        double v = ri.GetValue(GT[2].cy, GT[2].cx); // (row,col) 1.0mm 凸起中心
        std::printf("[场景] SciRangeImage %dx%d resZ=%.3f, GetValue(60,250)=%.0f -> %.3fmm (GT %.3f)\n",
                    ri.Width(), ri.Height(), ri.ResolutionZ(), v, v * ri.ResolutionZ() + ri.OffsetZ(),
                    BASE + GT[2].mag);
        if (ri.Save("out\\surface_range.png"))
            std::printf("[场景] SciRangeImage 已存 16bit PNG: out\\surface_range.png\n");
    }

    // 参考基准：全图中位数（鲁棒，≈BASE）
    std::vector<double> sorted = h;
    std::nth_element(sorted.begin(), sorted.begin() + sorted.size() / 2, sorted.end());
    double ref = sorted[sorted.size() / 2];
    std::vector<double> dev((size_t)W * H);
    for (size_t i = 0; i < dev.size(); ++i) dev[i] = h[i] - ref;
    std::printf("[基准] 中位数参考面 = %.4fmm (GT %.1f)\n", ref, BASE);

    // ---------- SDK 探针（子进程）----------
    std::printf("---- SDK 3D 模块探针（子进程，崩溃/inert 不影响主流程）----\n");
    const char* probes[3] = { "probe_blob", "probe_conc", "probe_prof" };
    const char* pdesc[3] = { "SciSv3DBlobAnalysis", "Sci3DConcentrationDetection", "SciSv3DProfileMeasure" };
    for (int p = 0; p < 3; ++p) {
        char cmd[600];
        std::snprintf(cmd, sizeof(cmd), "\"%s\" %s", exe, probes[p]);
        int rc = std::system(cmd);
        if (rc != 0)
            std::printf("[SDK ] %s 探针异常退出 (0x%08X)——本机 SDK 缺陷，改用手写兜底\n", pdesc[p], (unsigned)rc);
    }

    // ---------- 2. 3D Blob 分析（手写连通域）----------
    const double TOL = 0.12;     // 默认高度偏差容差 mm
    const int MINAREA = 20;
    std::vector<unsigned char> defMask((size_t)W * H, 0);
    std::vector<Blob> blobs = blobAnalysis(dev, TOL, MINAREA, &defMask);
    std::printf("\n---- 3D Blob 分析（|Δh|>%.2fmm, 最小面积 %d px）----\n", TOL, MINAREA);
    std::printf("检出 %d 个几何缺陷 blob:\n", (int)blobs.size());
    std::printf("  中心(x,y)    类型   像素   面积mm^2  最大高度mm  体积mm^3\n");
    for (const Blob& b : blobs)
        std::printf("  (%5.1f,%5.1f) %-5s %5d  %7.3f   %+8.3f   %+8.4f\n",
                    b.cx, b.cy, b.type == 0 ? "凸起" : "凹陷", b.n, b.n * PIXA,
                    b.type == 0 ? b.maxAbsDev : -b.maxAbsDev, b.volume);
    // 与真值逐项比对（6 个几何缺陷）
    int hits = 0, geomGT = 0;
    std::printf("缺陷比对（中心匹配，半径 18px）:\n");
    for (int i = 0; i < NGT; ++i) {
        if (GT[i].type == 3) continue; // 浓度区不在几何 blob 之列
        ++geomGT;
        int m = matchBlob(blobs, GT[i].cx, GT[i].cy, 18.0);
        if (m >= 0) {
            ++hits;
            std::printf("  %-10s GT %+.2fmm -> 检出 maxH=%+.3fmm 类型 %s %s\n",
                        GT[i].name, GT[i].mag, blobs[m].type == 0 ? blobs[m].maxAbsDev : -blobs[m].maxAbsDev,
                        blobs[m].type == 0 ? "凸起" : "凹陷",
                        ((GT[i].mag > 0) == (blobs[m].type == 0)) ? "(符号正确)" : "(符号错误!)");
        } else {
            std::printf("  %-10s GT %+.2fmm -> 漏检\n", GT[i].name, GT[i].mag);
        }
    }
    std::printf("几何缺陷检出 %d/%d；最小 0.2mm 凸起紧贴噪声底（SNR=%.0f）——检测极限教学点\n",
                hits, geomGT, GT[0].mag / NOISE);
    // 标注图
    {
        Canvas c(W, H);
        for (int y = 0; y < H; ++y)
            for (int x = 0; x < W; ++x) {
                double t = (h[(size_t)y * W + x] - hmin) / (hmax - hmin);
                int gray = (int)(t * 200 + 30);
                c.set(x, y, gray, gray, gray);
            }
        for (const Blob& b : blobs) {
            if (b.type == 0) c.rect(b.x0 - 2, b.y0 - 2, b.x1 + 2, b.y1 + 2, 60, 60, 230, 2); // 凸起红
            else             c.rect(b.x0 - 2, b.y0 - 2, b.x1 + 2, b.y1 + 2, 230, 160, 60, 2); // 凹陷蓝
        }
        if (!c.save("defects_3d")) return 1;
    }

    // ---------- 3. 剖面测量（沿 y=PROF_Y 直线）----------
    std::printf("\n---- 剖面测量（沿 y=%d 直线，穿过三凸起）----\n", PROF_Y);
    std::vector<double> prof(W);
    for (int x = 0; x < W; ++x) prof[x] = h[(size_t)PROF_Y * W + x] - ref;
    // 5 抽头平滑（抑制 σ=0.02 噪声后取峰）
    std::vector<double> sm(W);
    for (int x = 0; x < W; ++x) {
        double s = 0; int n = 0;
        for (int d = -2; d <= 2; ++d) { int xx = x + d; if (xx >= 0 && xx < W) { s += prof[xx]; ++n; } }
        sm[x] = s / n;
    }
    std::printf("  凸起    GT峰高   测量峰高   误差\n");
    double profErrMax = 0;
    for (int i = 0; i < 3; ++i) {
        int cx = (int)GT[i].cx;
        double pk = -1e9;
        for (int x = cx - 6; x <= cx + 6; ++x) if (x >= 0 && x < W) pk = std::max(pk, sm[x]);
        std::printf("  %-10s %.2f     %.3f      %+.3f\n", GT[i].name, GT[i].mag, pk, pk - GT[i].mag);
        profErrMax = std::max(profErrMax, std::fabs(pk - GT[i].mag));
    }
    std::printf("  剖面峰高最大误差 %.3fmm（0.2mm 凸起相对误差最大——紧贴噪声底）\n", profErrMax);
    // 剖面曲线图
    {
        Canvas c(W, 260);
        int y0 = 230; double sc = 180.0; // mm→px：1mm=180px
        for (int x = 0; x < W; ++x) c.set(x, y0, 200, 200, 200);          // 基线 dev=0
        for (int i = 0; i < 3; ++i) {                                     // GT 峰高虚线
            int yy = y0 - (int)(GT[i].mag * sc);
            for (int x = 0; x < W; x += 4) c.set(x, yy, 180, 220, 180);
        }
        int prev = -1;
        for (int x = 0; x < W; ++x) {
            int yy = y0 - (int)(sm[x] * sc + 0.5);
            if (yy < 2) yy = 2; if (yy > 258) yy = 258;
            if (prev >= 0) c.vspan(x, prev, yy, 30, 30, 30);
            prev = yy;
        }
        for (int i = 0; i < 3; ++i) c.dot((int)GT[i].cx, y0 - (int)(GT[i].mag * sc), 3, 50, 50, 230);
        if (!c.save("profile_section")) return 1;
    }

    // ---------- 4. 浓度/密度缺陷（局部高度方差）----------
    std::printf("\n---- 浓度/密度缺陷（局部高度标准差，窗口 7x7）----\n");
    const int WIN = 3; // 半径，7x7
    std::vector<double> lstd((size_t)W * H, 0);
    double lmax = 0;
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
            double s = 0, s2 = 0; int n = 0;
            for (int dy = -WIN; dy <= WIN; ++dy)
                for (int dx = -WIN; dx <= WIN; ++dx) {
                    int xx = x + dx, yy = y + dy;
                    if (xx < 0 || xx >= W || yy < 0 || yy >= H) continue;
                    double v = h[(size_t)yy * W + xx]; s += v; s2 += v * v; ++n;
                }
            double mu = s / n, var = s2 / n - mu * mu;
            double sd = std::sqrt(var > 0 ? var : 0);
            lstd[(size_t)y * W + x] = sd; lmax = std::max(lmax, sd);
        }
    // 几何缺陷的台阶边缘同样产生高局部方差（混淆项）。标准做法：把第 2 步已检出的
    // 几何缺陷区膨胀一圈后排除，剩下的高方差区即"纯纹理/浓度异常"。
    std::vector<unsigned char> excl = defMask;            // 几何缺陷掩膜
    const int DIL = 8;
    for (int it = 0; it < DIL; ++it) {                    // 4 连通膨胀 DIL 次
        std::vector<unsigned char> nx = excl;
        for (int y = 0; y < H; ++y)
            for (int x = 0; x < W; ++x)
                if (!excl[(size_t)y * W + x]) {
                    if ((x > 0 && excl[(size_t)y * W + x - 1]) || (x < W - 1 && excl[(size_t)y * W + x + 1]) ||
                        (y > 0 && excl[(size_t)(y - 1) * W + x]) || (y < H - 1 && excl[(size_t)(y + 1) * W + x]))
                        nx[(size_t)y * W + x] = 255;
                }
        excl.swap(nx);
    }
    // 浓度候选 = 局部σ>T 且 不在几何缺陷膨胀区内
    const double TSTD = 0.035;
    std::vector<unsigned char> con((size_t)W * H, 0);
    for (size_t i = 0; i < con.size(); ++i) if (lstd[i] > TSTD && !excl[i]) con[i] = 1;
    // 连通域统计
    std::vector<unsigned char> usedc((size_t)W * H, 0), texMask((size_t)W * H, 0);
    std::vector<int> stk;
    int texComp = 0, tx0 = W, ty0 = H, tx1 = 0, ty1 = 0, texN = 0;
    for (int s = 0; s < W * H; ++s) {
        if (con[s] != 1 || usedc[s]) continue;
        stk.assign(1, s); usedc[s] = 1; std::vector<int> comp;
        while (!stk.empty()) {
            int i = stk.back(); stk.pop_back(); comp.push_back(i);
            int x = i % W, y = i / W;
            const int nb[4][2] = { {1,0},{-1,0},{0,1},{0,-1} };
            for (int k = 0; k < 4; ++k) {
                int nx = x + nb[k][0], ny = y + nb[k][1];
                if (nx < 0 || nx >= W || ny < 0 || ny >= H) continue;
                int j = ny * W + nx;
                if (con[j] == 1 && !usedc[j]) { usedc[j] = 1; stk.push_back(j); }
            }
        }
        if ((int)comp.size() < 40) continue;
        ++texComp;
        for (int idx : comp) {
            texMask[idx] = 255; ++texN;
            int x = idx % W, y = idx / W;
            tx0 = std::min(tx0, x); tx1 = std::max(tx1, x);
            ty0 = std::min(ty0, y); ty1 = std::max(ty1, y);
        }
    }
    std::printf("局部σ>%.3fmm 且避开几何缺陷膨胀区 → 检出 %d 个纹理异常连通域\n", TSTD, texComp);
    if (texN > 0) {
        double mdev = 0; for (size_t i = 0; i < texMask.size(); ++i) if (texMask[i]) mdev += dev[i];
        mdev /= texN;
        std::printf("纹理异常区 bbox=[%d,%d]x[%d,%d] (GT [%d,%d]x[%d,%d]), 面积 %d px, mean Δh=%+.4fmm\n",
                    tx0, tx1, ty0, ty1, RX0, RX1, RY0, RY1, texN, mdev);
        std::printf("  —— 该区均值≈基准(几乎零高度偏差)却局部方差高：统计型缺陷，纯高度阈值检不出，需方差检测\n");
    }
    // 浓度图（局部σ 热力 + 纹理区框 + 几何 GT 框对照）
    {
        Canvas c(W, H);
        for (int y = 0; y < H; ++y)
            for (int x = 0; x < W; ++x) {
                double t = lstd[(size_t)y * W + x] / lmax;
                int b, g, r; jet(t, b, g, r);
                c.set(x, y, b, g, r);
            }
        c.rect(RX0, RY0, RX1, RY1, 255, 255, 255, 2);       // GT 纹理区白框
        if (texN > 0) c.rect(tx0, ty0, tx1, ty1, 0, 0, 0, 1); // 检出黑框
        if (!c.save("concentration_map")) return 1;
    }

    // ---------- 5. 检测极限：两档容差的误检/漏检 ----------
    std::printf("\n---- 检测极限：紧/松两档容差（mirror ch26 阈值教学）----\n");
    const double TOL_T = 0.05, TOL_L = 0.25; // 紧 / 松
    std::vector<unsigned char> maskT((size_t)W * H, 0), maskL((size_t)W * H, 0);
    std::vector<Blob> bT = blobAnalysis(dev, TOL_T, MINAREA, &maskT);
    std::vector<Blob> bL = blobAnalysis(dev, TOL_L, MINAREA, &maskL);
    auto score = [&](const std::vector<Blob>& bs, int& hit, int& miss, int& fp) {
        hit = 0; miss = 0;
        std::vector<char> matched(bs.size(), 0);
        for (int i = 0; i < NGT; ++i) {
            if (GT[i].type == 3) continue;
            int m = matchBlob(bs, GT[i].cx, GT[i].cy, 18.0);
            if (m >= 0) { ++hit; matched[m] = 1; } else ++miss;
        }
        fp = 0; for (size_t k = 0; k < bs.size(); ++k) if (!matched[k]) ++fp;
    };
    int hT, mT, fT, hL, mL, fL;
    score(bT, hT, mT, fT);
    score(bL, hL, mL, fL);
    std::printf("  容差档    blobs  命中  漏检  误检\n");
    std::printf("  紧 %.2fmm   %4d   %3d   %3d   %3d   <- 噪声/浓度纹理触发误检\n", TOL_T, (int)bT.size(), hT, mT, fT);
    std::printf("  默认%.2fmm  %4d   %3d   %3d   %3d\n", TOL, (int)blobs.size(), hits, geomGT - hits, (int)blobs.size() - hits);
    std::printf("  松 %.2fmm   %4d   %3d   %3d   %3d   <- 0.2mm 凸起被漏检\n", TOL_L, (int)bL.size(), hL, mL, fL);
    std::printf("  —— 容差过紧→噪声/纹理误报；过松→漏掉 0.2mm 弱信号：阈值须在 SNR 约束下折中\n");
    // 紧/松掩膜对比拼图
    {
        Canvas c(W * 2 + 6, H);
        auto paint = [&](int ox, const std::vector<unsigned char>& mask) {
            for (int y = 0; y < H; ++y)
                for (int x = 0; x < W; ++x) {
                    double t = (h[(size_t)y * W + x] - hmin) / (hmax - hmin);
                    int gray = (int)(t * 180 + 40);
                    int b = gray, g = gray, r = gray;
                    if (mask[(size_t)y * W + x]) { b = 40; g = 40; r = 240; }
                    c.set(ox + x, y, b, g, r);
                }
        };
        paint(0, maskT);
        paint(W + 6, maskL);
        if (!c.save("detection_limit")) return 1;
    }

    std::printf("\nCH42 EXAMPLE OK  [几何检出 %d/%d, 剖面峰高 %.2f/%.2f/%.2f 误差<%.3f, 纹理区 %dpx, 紧档误检 %d / 松档漏检 %d]\n",
                hits, geomGT, GT[0].mag, GT[1].mag, GT[2].mag, profErrMax, texN, fT, mL);
    std::printf("—— 本书第 IX 部分（3D 视觉）与全书示例至此收官。\n");
    return 0;
}
