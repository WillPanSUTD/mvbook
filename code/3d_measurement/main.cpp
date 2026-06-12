// 第 41 章 3D 测量：表面测量 / 几何测量 / GD&T 形位公差
// 实验对象是一幅真实 Smart3 距离图（sample\height01.srt，1600×1600，来自"高度测量"示例方案）：
// 一块精密机加工件，俯视约 19.2×19.2 mm——一片下沉的栅格状沟槽底面（floor），
// 其上一阵列抬起的圆形台面（boss lands），其中一个台面带一处局部凸起缺陷（bump）。
// 测量主链全部用手写最小二乘（平面拟合、Kasa 圆拟合、峰谷/最小区域评定都是"数学本体"，
// 确定可复现）；SDK 的 SciSv3DGeometryMeasure / SciSv3DGDTTools 放进子进程探针对照
//（3D 模块在本机常崩溃/静默，见 CONVENTIONS）。无真值标签，按测量值叙述，不编造真值对比。
#pragma warning(disable : 4828) // SDK 头文件 GBK 编码，/utf-8 下抑制 C4828
#pragma warning(disable : 4005) // SCI_DLL_EXPORTS 在多个头文件间重定义
#include "SciData.h"
#include "Sci3DData.h"
#include "Sci3DFileOperation.h"
#include "SciSv3DGeometryMeasure.h" // 默认 dllimport（宏 DLL_EXPORTS_3DGEOMETRYMENSURE 未定义）
#ifndef DLL_EXPORTS
#define DLL_EXPORTS // SciSv3DGDTTools.h：定义后取 dllimport 路径
#endif
#include "SciSv3DGDTTools.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

static const double PI = 3.14159265358979323846;

// 真实距离图的高度分带（mm）：低于 SPLIT 为沟槽底面，高于 SPLIT 为台面；
// 高于 BUMP_Z 视作台面上的局部凸起缺陷。台阶≈4.4mm >> 工件倾斜(±0.6mm)，全局阈值即可干净二分。
static const double SPLIT_Z = 33.5; // floor/boss 分界
static const double BUMP_Z = 36.5;  // 凸起缺陷阈值

// ===================== 点云类型与手写最小二乘 =====================
struct V3 { double x, y, z; };

// 3x3 线性方程组（Cramer）
static bool solve3(const double A[9], const double b[3], double x[3]) {
    auto det3 = [](const double* a) {
        return a[0] * (a[4] * a[8] - a[5] * a[7]) - a[1] * (a[3] * a[8] - a[5] * a[6]) +
               a[2] * (a[3] * a[7] - a[4] * a[6]);
    };
    double D = det3(A);
    if (std::fabs(D) < 1e-15) return false;
    for (int col = 0; col < 3; ++col) {
        double M[9];
        for (int i = 0; i < 9; ++i) M[i] = A[i];
        M[col] = b[0]; M[col + 3] = b[1]; M[col + 6] = b[2];
        x[col] = det3(M) / D;
    }
    return true;
}

// 平面拟合 z = a x + b y + c（最小二乘），返回系数与质心
struct Plane { double a, b, c, xc, yc; };
static bool fitPlane(const std::vector<V3>& p, Plane* pl) {
    double Sxx = 0, Sxy = 0, Sx = 0, Syy = 0, Sy = 0, Sxz = 0, Syz = 0, Sz = 0;
    size_t n = p.size();
    if (n < 3) return false;
    for (const auto& q : p) {
        Sxx += q.x * q.x; Sxy += q.x * q.y; Sx += q.x;
        Syy += q.y * q.y; Sy += q.y;
        Sxz += q.x * q.z; Syz += q.y * q.z; Sz += q.z;
    }
    double A[9] = { Sxx, Sxy, Sx, Sxy, Syy, Sy, Sx, Sy, (double)n };
    double rhs[3] = { Sxz, Syz, Sz };
    double sol[3];
    if (!solve3(A, rhs, sol)) return false;
    pl->a = sol[0]; pl->b = sol[1]; pl->c = sol[2];
    pl->xc = Sx / n; pl->yc = Sy / n;
    return true;
}
// 单位法向（指向 +z）
static V3 planeNormal(const Plane& pl) {
    double nx = -pl.a, ny = -pl.b, nz = 1.0, m = std::sqrt(nx * nx + ny * ny + nz * nz);
    return { nx / m, ny / m, nz / m };
}
// 点到平面的有符号垂距（沿单位法向）
static double signedDist(const Plane& pl, const V3& q) {
    V3 n = planeNormal(pl);
    double zp = pl.a * q.x + pl.b * q.y + pl.c; // 平面在 (x,y) 处的 z
    return (q.z - zp) * n.z;                     // 垂距 = 竖直差 × cosθ（n.z=cosθ）
}
// 残差极差（最小二乘评定区平面度/直线度的数学本体）+ RMS
static double peakToValley(const Plane& pl, const std::vector<V3>& p, double* rms = nullptr) {
    double mn = 1e18, mx = -1e18, s2 = 0;
    for (const auto& q : p) {
        double d = signedDist(pl, q);
        mn = std::min(mn, d); mx = std::max(mx, d); s2 += d * d;
    }
    if (rms) *rms = std::sqrt(s2 / p.size());
    return mx - mn;
}
// 带离群剔除的稳健平面拟合：拟合→剔除 |残差|>thr 的点（壁/飞点）→重拟合
static Plane robustPlane(std::vector<V3>& pts, double thr, int* kept) {
    Plane pl; fitPlane(pts, &pl);
    std::vector<V3> in; in.reserve(pts.size());
    for (const auto& q : pts) if (std::fabs(signedDist(pl, q)) < thr) in.push_back(q);
    fitPlane(in, &pl);
    pts.swap(in);
    if (kept) *kept = (int)pts.size();
    return pl;
}
// 最小区域平面度（min-zone）：在最小二乘残差基础上微调平面倾角，最小化极差（子采样）
static double minZoneFlatness(const Plane& pl, const std::vector<V3>& p, int maxN) {
    std::vector<double> r, dx, dy;
    int stride = std::max(1, (int)p.size() / maxN);
    for (size_t i = 0; i < p.size(); i += stride) {
        r.push_back(signedDist(pl, p[i]));
        dx.push_back(p[i].x - pl.xc);
        dy.push_back(p[i].y - pl.yc);
    }
    auto p2v = [&](double da, double db) {
        double mn = 1e18, mx = -1e18;
        for (size_t i = 0; i < r.size(); ++i) {
            double v = r[i] - da * dx[i] - db * dy[i];
            mn = std::min(mn, v); mx = std::max(mx, v);
        }
        return mx - mn;
    };
    double da = 0, db = 0, best = p2v(0, 0), step = 0.005;
    for (int iter = 0; iter < 400 && step > 1e-7; ++iter) {
        bool improved = false;
        const double cand[4][2] = { { step, 0 }, { -step, 0 }, { 0, step }, { 0, -step } };
        for (auto& cd : cand) {
            double v = p2v(da + cd[0], db + cd[1]);
            if (v < best - 1e-12) { best = v; da += cd[0]; db += cd[1]; improved = true; break; }
        }
        if (!improved) step *= 0.5;
    }
    return best;
}
// 圆拟合（Kasa）：返回圆心 (cx,cy) 与半径 r；用于单个圆形台面边界
static bool fitCircleXY(const std::vector<V3>& p, double* cx, double* cy, double* r) {
    double Sxx = 0, Sxy = 0, Sx = 0, Syy = 0, Sy = 0, Sz = 0, Sxz = 0, Syz = 0;
    size_t n = p.size();
    if (n < 3) return false;
    for (const auto& q : p) {
        double z = q.x * q.x + q.y * q.y;
        Sxx += q.x * q.x; Sxy += q.x * q.y; Sx += q.x;
        Syy += q.y * q.y; Sy += q.y;
        Sz += z; Sxz += q.x * z; Syz += q.y * z;
    }
    double A[9] = { Sxx, Sxy, Sx, Sxy, Syy, Sy, Sx, Sy, (double)n };
    double rhs[3] = { Sxz, Syz, Sz };
    double sol[3]; // 解 D,E,F：x²+y² = D x + E y + F
    if (!solve3(A, rhs, sol)) return false;
    *cx = sol[0] / 2.0; *cy = sol[1] / 2.0;
    *r = std::sqrt(sol[2] + (*cx) * (*cx) + (*cy) * (*cy));
    return true;
}

// ===================== 距离图载入 =====================
struct Range {
    int W, H;
    double rx, ry, rz, oz;
    std::vector<float> z;   // 物理高度 mm；NaN = 无效
    bool valid(int r, int c) const { return !std::isnan(z[(size_t)r * W + c]); }
    double Z(int r, int c) const { return z[(size_t)r * W + c]; }
};
static bool loadRange(Range* R) {
    SciRangeImage ri;
    SCIMV::Sci3DFileOperation fop;
    SciVar path("sample\\height01.srt");
    long rc = fop.LoadRangeImage(path, &ri, false);
    if (rc != 0) { std::printf("LoadRangeImage 失败 rc=%ld\n", rc); return false; }
    R->W = ri.Width(); R->H = ri.Height();
    R->rx = ri.ResolutionX(); R->ry = ri.ResolutionY();
    R->rz = ri.ResolutionZ(); R->oz = ri.OffsetZ();
    R->z.assign((size_t)R->W * R->H, std::nanf(""));
    for (int r = 0; r < R->H; ++r)
        for (int c = 0; c < R->W; ++c) {
            double v = ri.GetValue(r, c);
            if (v == 0.0) continue;                  // 0 = 无效/背景（距离图未命中）
            R->z[(size_t)r * R->W + c] = (float)(v * R->rz);
        }
    return true;
}

// ===================== 连通域（4 连通，显式栈） =====================
static int connComp(const std::vector<unsigned char>& mask, int W, int H, std::vector<int>& lbl) {
    lbl.assign((size_t)W * H, 0);
    std::vector<int> st;
    int next = 0;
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
        unsigned char* px = &buf[((size_t)y * w + x) * 3];
        px[0] = (unsigned char)b; px[1] = (unsigned char)g; px[2] = (unsigned char)r;
    }
    void rect(int x0, int y0, int x1, int y1, int b, int g, int r) {
        for (int y = y0; y <= y1; ++y) for (int x = x0; x <= x1; ++x) set(x, y, b, g, r);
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
        std::snprintf(path, sizeof(path), "..\\..\\figures\\3d_measurement\\%s.png", name);
        if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); return false; }
        return true;
    }
};
// jet 颜色映射（t∈[0,1] → BGR）
static void jet(double t, int* b, int* g, int* r) {
    t = std::min(1.0, std::max(0.0, t));
    double R = std::min(std::max(1.5 - std::fabs(4 * t - 3), 0.0), 1.0);
    double G = std::min(std::max(1.5 - std::fabs(4 * t - 2), 0.0), 1.0);
    double B = std::min(std::max(1.5 - std::fabs(4 * t - 1), 0.0), 1.0);
    *r = (int)(R * 255); *g = (int)(G * 255); *b = (int)(B * 255);
}
// 蓝-白-红 发散映射（s∈[-1,1]）
static void diverging(double s, int* b, int* g, int* r) {
    s = std::min(1.0, std::max(-1.0, s));
    if (s >= 0) { *r = 255; *g = (int)(255 * (1 - s)); *b = (int)(255 * (1 - s)); }
    else { *b = 255; *g = (int)(255 * (1 + s)); *r = (int)(255 * (1 + s)); }
}

// ===================== SDK 子进程探针 =====================
static void appendV3(SciVector3dArray& arr, const std::vector<V3>& p, int stride) {
    for (size_t i = 0; i < p.size(); i += stride) {
        SciVector3d v((float)p[i].x, (float)p[i].y, (float)p[i].z);
        arr.Append(v);
    }
}
static int runSdkProbe() {
    std::setvbuf(stdout, NULL, _IONBF, 0);
    Range R;
    if (!loadRange(&R)) return 1;
    std::vector<V3> floorC, bossC;
    for (int r = 0; r < R.H; ++r)
        for (int c = 0; c < R.W; ++c) {
            if (!R.valid(r, c)) continue;
            double z = R.Z(r, c); V3 q{ c * R.rx, r * R.ry, z };
            if (z < SPLIT_Z) floorC.push_back(q);
            else if (z < BUMP_Z) bossC.push_back(q);
        }
    // 与主链一致：先稳健拟合剔除壁/飞点，再送入 SDK（否则壁像素污染 GD&T 评定）
    int kf = 0, kb = 0;
    robustPlane(floorC, 0.10, &kf);
    robustPlane(bossC, 0.12, &kb);
    // 子采样后送入 SDK（点太多易拖慢/崩溃）
    SciVector3dArray floorA, bossA;
    appendV3(floorA, floorC, 16);
    appendV3(bossA, bossC, 16);
    std::printf("[SDK ] 进入探针：floor=%d boss=%d 点（稳健剔除后子采样）\n", floorA.Length(), bossA.Length());

    SCIMV::SciSv3DGeometryMeasure gm;
    Sci3DPlane floorPlane, bossPlane;
    double meF = 0, meB = 0;
    long rc1 = gm.LeastSquarePlaneFit(floorA, 5.0, 5.0, 1, &floorPlane, &meF);
    std::printf("[SDK ] LeastSquarePlaneFit(floor) rc=%ld meanErr=%.5f mm\n", rc1, meF);
    long rc2 = gm.LeastSquarePlaneFit(bossA, 5.0, 5.0, 1, &bossPlane, &meB);
    std::printf("[SDK ] LeastSquarePlaneFit(boss)  rc=%ld meanErr=%.5f mm\n", rc2, meB);
    if (rc1 == 0 && rc2 == 0) {
        double ang = 0;
        long rc3 = gm.AngleFromPlanes(floorPlane, bossPlane, &ang);
        std::printf("[SDK ] AngleFromPlanes(floor|boss) rc=%ld angle=%.5f deg\n", rc3, ang);
        double dist = 0;
        long rc4 = gm.PlanesDistance(floorPlane, bossPlane, &dist);
        std::printf("[SDK ] PlanesDistance(floor|boss)  rc=%ld dist=%.5f mm\n", rc4, dist);
    }
    SCIMV::SciSv3DGDTTools gdt;
    double fRes = 0, fCheb = 0, par = 0;
    long rg1 = gdt.ResidualFlatness(floorA, &fRes);
    std::printf("[SDK ] GDT ResidualFlatness(floor) rc=%ld v=%.5f mm\n", rg1, fRes);
    long rg2 = gdt.ChebyshevFlatness(floorA, 1, 0.0, &fCheb);
    std::printf("[SDK ] GDT ChebyshevFlatness(floor,min-zone) rc=%ld v=%.5f mm\n", rg2, fCheb);
    if (rc1 == 0) {
        long rg3 = gdt.Parallelism(bossA, floorPlane, 0, 0.0, &par);
        std::printf("[SDK ] GDT Parallelism(boss|floor) rc=%ld v=%.5f mm\n", rg3, par);
    }
    std::printf("[SDK ] —— 与手写最小二乘对照：值接近则确认 SDK 3D 模块返回真实 mm 量纲\n");
    return 0;
}

// ===================== 主流程 =====================
int main(int argc, char** argv) {
    std::setvbuf(stdout, NULL, _IONBF, 0);
    if (argc > 1 && std::strcmp(argv[1], "sdkprobe") == 0) return runSdkProbe();
    const char* exePath = argv[0];
    std::printf("=== CH41 3D 测量（真实距离图 height01.srt） ===\n");

    Range R;
    if (!loadRange(&R)) return 1;
    std::printf("[载入] %dx%d  resX=%.4f resY=%.4f resZ=%.4f mm  视场 %.2fx%.2f mm  offsetZ=%.0f\n",
                R.W, R.H, R.rx, R.ry, R.rz, R.W * R.rx, R.H * R.ry, R.oz);

    // ---------- 1. 分割两个高度带 ----------
    std::vector<V3> floorC, bossC;
    int nInvalid = 0, nBumpRaw = 0;
    double zmin = 1e9, zmax = -1e9;
    for (int r = 0; r < R.H; ++r)
        for (int c = 0; c < R.W; ++c) {
            if (!R.valid(r, c)) { nInvalid++; continue; }
            double z = R.Z(r, c); V3 q{ c * R.rx, r * R.ry, z };
            zmin = std::min(zmin, z); zmax = std::max(zmax, z);
            if (z < SPLIT_Z) floorC.push_back(q);
            else if (z < BUMP_Z) bossC.push_back(q);
            else nBumpRaw++;
        }
    std::printf("[分割] 有效像素 floor=%zu boss=%zu  无效(背景)=%d  高于鼓包阈=%d  高度范围[%.3f,%.3f]mm\n",
                floorC.size(), bossC.size(), nInvalid, nBumpRaw, zmin, zmax);

    // ---------- 2. 稳健平面拟合（剔除壁/飞点）----------
    int keptF = 0, keptB = 0;
    Plane floorPl = robustPlane(floorC, 0.10, &keptF);
    Plane bossPl = robustPlane(bossC, 0.12, &keptB);
    V3 nF = planeNormal(floorPl), nB = planeNormal(bossPl);
    double tiltF = std::acos(std::min(1.0, nF.z)) * 180 / PI;
    std::printf("[平面] floor: z=%.5f x +%.5f y +%.4f  (装夹倾斜 %.3f°, 保留 %d 点)\n",
                floorPl.a, floorPl.b, floorPl.c, tiltF, keptF);
    std::printf("[平面] boss : z=%.5f x +%.5f y +%.4f  (保留 %d 点)\n",
                bossPl.a, bossPl.b, bossPl.c, keptB);

    // ---------- 3. 台阶高 + 平行度 ----------
    V3 bossCtr{ bossPl.xc, bossPl.yc, bossPl.a * bossPl.xc + bossPl.b * bossPl.yc + bossPl.c };
    double stepH = std::fabs(signedDist(floorPl, bossCtr));
    double dotv = nF.x * nB.x + nF.y * nB.y + nF.z * nB.z;
    double parAngle = std::acos(std::min(1.0, std::fabs(dotv))) * 180.0 / PI;
    std::printf("[台阶] 台面相对沟槽底面高度（沿法向）= %.4f mm\n", stepH);
    std::printf("[平行] floor∠boss 法向夹角 = %.4f°（≈0 即两面平行）\n", parAngle);

    // ---------- 4. 平面度（GD&T）：µm 量级 ----------
    double rmsF = 0, rmsB = 0;
    double flatF = peakToValley(floorPl, floorC, &rmsF);
    double flatB = peakToValley(bossPl, bossC, &rmsB);
    double flatFmz = minZoneFlatness(floorPl, floorC, 60000);
    double flatBmz = minZoneFlatness(bossPl, bossC, 60000);
    std::printf("[平面度] 沟槽底面: 最小二乘 P2V=%.1f µm (RMS %.1f µm), 最小区域 MZ=%.1f µm\n",
                flatF * 1000, rmsF * 1000, flatFmz * 1000);
    std::printf("[平面度] 台面阵列: 最小二乘 P2V=%.1f µm (RMS %.1f µm), 最小区域 MZ=%.1f µm\n",
                flatB * 1000, rmsB * 1000, flatBmz * 1000);
    std::printf("         —— 同一面，最小区域评定 ≤ 最小二乘评定（基准取法不同，值就不同）\n");

    // ---------- 5. 凸起缺陷（bump）：连通域定位 + 峰高 ----------
    std::vector<unsigned char> bumpMask((size_t)R.W * R.H, 0);
    for (int r = 0; r < R.H; ++r)
        for (int c = 0; c < R.W; ++c)
            if (R.valid(r, c) && R.Z(r, c) > BUMP_Z) bumpMask[(size_t)r * R.W + c] = 1;
    std::vector<int> bumpLbl;
    int nBump = connComp(bumpMask, R.W, R.H, bumpLbl);
    // 取最大连通域
    std::vector<int> bumpArea(nBump + 1, 0);
    for (size_t i = 0; i < bumpLbl.size(); ++i) if (bumpLbl[i]) bumpArea[bumpLbl[i]]++;
    int bumpBig = (int)(std::max_element(bumpArea.begin() + 1, bumpArea.end()) - bumpArea.begin());
    double bzmax = -1e9; int bpr = 0, bpc = 0; double bcx = 0, bcy = 0; int bcnt = 0;
    double bxmin = 1e9, bxmax = -1e9, bymin = 1e9, bymax = -1e9;
    for (int r = 0; r < R.H; ++r)
        for (int c = 0; c < R.W; ++c) {
            if (bumpLbl[(size_t)r * R.W + c] != bumpBig) continue;
            double z = R.Z(r, c); bcx += c; bcy += r; bcnt++;
            bxmin = std::min(bxmin, c * R.rx); bxmax = std::max(bxmax, c * R.rx);
            bymin = std::min(bymin, r * R.ry); bymax = std::max(bymax, r * R.ry);
            if (z > bzmax) { bzmax = z; bpr = r; bpc = c; }
        }
    bcx /= bcnt; bcy /= bcnt;
    V3 bumpPeak{ bpc * R.rx, bpr * R.ry, bzmax };
    double bumpProtr = signedDist(bossPl, bumpPeak);
    double bumpDia = ((bxmax - bxmin) + (bymax - bymin)) / 2.0;
    std::printf("[缺陷] 凸起连通域 area=%d  峰值像素(row %d,col %d) z=%.4f mm\n", bcnt, bpr, bpc, bzmax);
    std::printf("[缺陷] 凸起高出台面基准 = %.4f mm，横向尺度 ≈ %.2f mm\n", bumpProtr, bumpDia);

    // ---------- 6. 单个圆台直径（Kasa 圆拟合边界）----------
    std::vector<unsigned char> bossMask((size_t)R.W * R.H, 0);
    for (int r = 0; r < R.H; ++r)
        for (int c = 0; c < R.W; ++c)
            if (R.valid(r, c) && R.Z(r, c) > SPLIT_Z) bossMask[(size_t)r * R.W + c] = 1;
    std::vector<int> bossLbl;
    int nBoss = connComp(bossMask, R.W, R.H, bossLbl);
    // 选不触边、面积最大的圆台
    std::vector<long long> area(nBoss + 1, 0);
    std::vector<unsigned char> touch(nBoss + 1, 0);
    for (int r = 0; r < R.H; ++r)
        for (int c = 0; c < R.W; ++c) {
            int L = bossLbl[(size_t)r * R.W + c];
            if (!L) continue;
            area[L]++;
            if (r == 0 || c == 0 || r == R.H - 1 || c == R.W - 1) touch[L] = 1;
        }
    int chosen = 0; long long bestA = 0;
    for (int L = 1; L <= nBoss; ++L) if (!touch[L] && area[L] > bestA) { bestA = area[L]; chosen = L; }
    // 该域面积质心（≈圆台中心，比边界质心稳健）
    double gx = 0, gy = 0; long long gn = 0;
    for (int r = 0; r < R.H; ++r)
        for (int c = 0; c < R.W; ++c)
            if (bossLbl[(size_t)r * R.W + c] == chosen) { gx += c * R.rx; gy += r * R.ry; gn++; }
    gx /= gn; gy /= gn;
    std::printf("[圆台] 台面连通域=%d，选定内部最大域 L=%d area=%lld 质心(%.3f,%.3f)mm\n", nBoss, chosen, bestA, gx, gy);
    // 提取该域边界点（4 邻域有非本域）。圆台内有两处凹坑（暗点）会贡献内边界，
    // 故按角度分箱只取每个方向上半径最大的外轮廓点，干净排除内孔。
    const int NBIN = 720;
    std::vector<double> binR(NBIN, -1); std::vector<V3> binP(NBIN);
    for (int r = 1; r < R.H - 1; ++r)
        for (int c = 1; c < R.W - 1; ++c) {
            if (bossLbl[(size_t)r * R.W + c] != chosen) continue;
            bool edge = bossLbl[(size_t)(r - 1) * R.W + c] != chosen ||
                        bossLbl[(size_t)(r + 1) * R.W + c] != chosen ||
                        bossLbl[(size_t)r * R.W + (c - 1)] != chosen ||
                        bossLbl[(size_t)r * R.W + (c + 1)] != chosen;
            if (!edge) continue;
            double x = c * R.rx, y = r * R.ry, rad = std::hypot(x - gx, y - gy);
            int bin = (int)((std::atan2(y - gy, x - gx) + PI) / (2 * PI) * NBIN) % NBIN;
            if (rad > binR[bin]) { binR[bin] = rad; binP[bin] = { x, y, 0 }; }
        }
    std::vector<V3> bnd;
    for (int i = 0; i < NBIN; ++i) if (binR[i] > 0) bnd.push_back(binP[i]);
    double cx = 0, cy = 0, rr = 0;
    fitCircleXY(bnd, &cx, &cy, &rr);
    double rmn = 1e9, rmx = -1e9, rs2 = 0;
    for (const auto& q : bnd) { double d = std::hypot(q.x - cx, q.y - cy) - rr; rmn = std::min(rmn, d); rmx = std::max(rmx, d); rs2 += d * d; }
    double roundness = rmx - rmn;
    std::printf("[圆台] 边界点=%zu  圆心=(%.3f,%.3f)mm  半径=%.4f mm  直径=%.4f mm\n",
                bnd.size(), cx, cy, rr, 2 * rr);
    std::printf("[圆台] 圆度(径向P2V)=%.1f µm (RMS %.1f µm)\n", roundness * 1000, std::sqrt(rs2 / bnd.size()) * 1000);

    // ======================= 成图 =======================
    const int DS = 2;                 // 距离图 1600→显示 800
    const int DW = R.W / DS, DH = R.H / DS;
    const double zlo = 30.5, zhi = 38.2;

    // 6a. part_3d.png：真实高度 jet 编码图（无效像素白）
    {
        Canvas c(DW, DH);
        for (int y = 0; y < DH; ++y)
            for (int x = 0; x < DW; ++x) {
                int r = y * DS, cc = x * DS;
                if (!R.valid(r, cc)) { c.set(x, y, 255, 255, 255); continue; }
                int b, g, rd; jet((R.Z(r, cc) - zlo) / (zhi - zlo), &b, &g, &rd);
                c.set(x, y, b, g, rd);
            }
        if (!c.save("part_3d")) return 1;
    }

    // 6b. planes_fit.png：分割着色（floor 蓝 / boss 绿 / bump 红 / 无效白）
    {
        Canvas c(DW, DH);
        for (int y = 0; y < DH; ++y)
            for (int x = 0; x < DW; ++x) {
                int r = y * DS, cc = x * DS;
                if (!R.valid(r, cc)) { c.set(x, y, 255, 255, 255); continue; }
                double z = R.Z(r, cc);
                if (z > BUMP_Z) c.set(x, y, 60, 60, 220);       // 凸起缺陷 红
                else if (z >= SPLIT_Z) c.set(x, y, 90, 175, 90); // 台面 绿
                else c.set(x, y, 200, 130, 60);                  // 沟槽底面 蓝
            }
        // 标出选定圆台拟合圆
        c.seg(cx / R.rx / DS, (cy / R.ry) / DS, cx / R.rx / DS, (cy / R.ry) / DS, 0, 0, 0);
        for (int i = 0; i < 720; ++i) {
            double a = i * PI / 360.0;
            int X = (int)((cx + rr * std::cos(a)) / R.rx / DS);
            int Y = (int)((cy + rr * std::sin(a)) / R.ry / DS);
            c.set(X, Y, 0, 0, 0);
        }
        if (!c.save("planes_fit")) return 1;
    }

    // 6c. flatness_plot.png：沟槽底面(左) | 台面(右) 残差热图（发散色标 ±60µm）
    {
        const int half = DW;          // 每幅 DW 宽
        Canvas c(half * 2 + 20, DH);
        c.rect(0, 0, half * 2 + 19, DH - 1, 245, 245, 245);
        const double SCALE = 0.060;   // 半量程 60µm
        for (int y = 0; y < DH; ++y)
            for (int x = 0; x < DW; ++x) {
                int r = y * DS, cc = x * DS;
                if (!R.valid(r, cc)) continue;
                double z = R.Z(r, cc); V3 q{ cc * R.rx, r * R.ry, z };
                int b, g, rd;
                if (z < SPLIT_Z) { diverging(signedDist(floorPl, q) / SCALE, &b, &g, &rd); c.set(x, y, b, g, rd); }
                else if (z < BUMP_Z) { diverging(signedDist(bossPl, q) / SCALE, &b, &g, &rd); c.set(half + 20 + x, y, b, g, rd); }
            }
        if (!c.save("flatness_plot")) return 1;
    }

    // 6d. angle_profile.png：过缺陷峰所在行的 x–z 剖面（显示台阶 + 凸起）
    {
        const int PW = 760, PH = 300, padL = 50, padB = 40;
        Canvas c(PW, PH);
        c.rect(0, 0, PW - 1, PH - 1, 250, 250, 250);
        int row = bpr;                         // 过缺陷峰的行
        double zL = 30.0, zH = 38.5;
        auto X = [&](double xmm) { return (int)(padL + xmm / (R.W * R.rx) * (PW - padL - 10)); };
        auto Y = [&](double z) { return (int)(PH - padB - (z - zL) / (zH - zL) * (PH - padB - 10)); };
        // 参考线：底面 / 台面 水平
        double zFloor = floorPl.a * (R.W * R.rx / 2) + floorPl.b * (row * R.ry) + floorPl.c;
        double zBoss = bossPl.a * (R.W * R.rx / 2) + bossPl.b * (row * R.ry) + bossPl.c;
        c.seg(X(0), Y(zFloor), X(R.W * R.rx), Y(zFloor), 200, 150, 120);
        c.seg(X(0), Y(zBoss), X(R.W * R.rx), Y(zBoss), 120, 180, 120);
        // 剖面折线
        double pX = -1, pY = -1;
        for (int cc = 0; cc < R.W; ++cc) {
            if (!R.valid(row, cc)) { pX = -1; continue; }
            int sx = X(cc * R.rx), sy = Y(R.Z(row, cc));
            if (pX >= 0) c.seg(pX, pY, sx, sy, 40, 40, 40);
            pX = sx; pY = sy;
        }
        // 标缺陷峰
        c.dot(X(bpc * R.rx), Y(bzmax), 3, 60, 60, 220);
        if (!c.save("angle_profile")) return 1;
    }

    // 6e. cylinder_fit.png：选定圆台边界点 + Kasa 拟合圆（局部放大俯视）
    {
        const int PW = 360, PH = 360;
        Canvas c(PW, PH);
        c.rect(0, 0, PW - 1, PH - 1, 250, 250, 250);
        double span = 2.4 * rr;                 // 视窗物理边长 mm
        auto toX = [&](double xmm) { return (int)((xmm - cx + span / 2) / span * PW); };
        auto toY = [&](double ymm) { return (int)((ymm - cy + span / 2) / span * PH); };
        // 名义拟合圆（灰）
        for (int i = 0; i < 1440; ++i) {
            double a = i * PI / 720.0;
            c.set(toX(cx + rr * std::cos(a)), toY(cy + rr * std::sin(a)), 200, 200, 200);
        }
        // 边界点（红）
        for (const auto& q : bnd) c.dot(toX(q.x), toY(q.y), 0, 60, 60, 220);
        c.dot(toX(cx), toY(cy), 2, 0, 0, 0);   // 圆心
        if (!c.save("cylinder_fit")) return 1;
    }

    // ---------- 7. SDK 对照（子进程探针） ----------
    std::printf("\n[SDK ] 启动 SciSv3DGeometryMeasure / SciSv3DGDTTools 子进程探针……\n");
    {
        char cmd[600];
        std::snprintf(cmd, sizeof(cmd), "\"%s\" sdkprobe", exePath);
        int rc = std::system(cmd);
        if (rc != 0)
            std::printf("[SDK ] 探针子进程异常退出 (0x%08X)——3D 模块本机缺陷，主链已用手写最小二乘\n",
                        (unsigned)rc);
    }

    // ---------- 8. 汇总 ----------
    std::printf("\n==== CH41 真实距离图测量汇总（无真值标签，按测量值报告）====\n");
    std::printf("%-30s = %9.4f mm\n", "step height floor->boss", stepH);
    std::printf("%-30s = %9.4f deg\n", "parallelism floor|boss", parAngle);
    std::printf("%-30s = %9.4f mm (dia %.4f)\n", "boss land radius", rr, 2 * rr);
    std::printf("%-30s = %9.1f um\n", "boss roundness (radial P2V)", roundness * 1000);
    std::printf("%-30s = %9.1f um (MZ %.1f)\n", "floor flatness LSQ P2V", flatF * 1000, flatFmz * 1000);
    std::printf("%-30s = %9.1f um (MZ %.1f)\n", "boss  flatness LSQ P2V", flatB * 1000, flatBmz * 1000);
    std::printf("%-30s = %9.4f mm\n", "bump protrusion above boss", bumpProtr);
    std::printf("CH41 EXAMPLE OK\n");
    return 0;
}
