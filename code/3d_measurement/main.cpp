// 第 41 章 3D 测量：表面测量 / 几何测量 / GD&T 形位公差
// 第 21 章几何测量的 3D 类比：把"机加工件"从图像平面搬进点云。
// 解析亚像素合成一块精密机加工块（已知名义几何 + 噪声 σ=0.05mm）：
//   · 顶面     名义 Z=50.000mm，法向 +z
//   · 台阶下面 名义 Z=30.000mm，与顶面平行 → 台阶高 GT 20.000mm
//   · 凸台圆柱 轴竖直、半径 GT 15.000mm（侧面采样）
//   · 倾斜参考面 相对顶面倾角 GT 15.000°
// 测量主链全部用手写最小二乘（平面/圆/圆柱拟合都是"数学本体"，确定可复现）；
// SDK 的 SciSv3DGeometryMeasure / SciSv3DGDTTools 放进子进程探针对照
//（3D 模块在本机常崩溃/静默，见 CONVENTIONS）。注意 ch21 的 2D GDTTools 返回
// 归一化 [0,1] 分数；本章探针会打印 3D GDTTools 的实际返回以判定其量纲。
#pragma warning(disable : 4828) // SDK 头文件 GBK 编码，/utf-8 下抑制 C4828
#pragma warning(disable : 4005) // SCI_DLL_EXPORTS 在多个头文件间重定义
#include "SciData.h"
#include "Sci3DData.h"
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
#include <random>
#include <vector>

static const double PI = 3.14159265358979323846;

// ===================== 名义几何（真值，单位 mm） =====================
static const double Z_TOP = 50.0;        // 顶面名义高度
static const double Z_STEP = 30.0;       // 台阶下面名义高度
static const double STEP_GT = 20.0;      // 台阶高真值 = 50-30
static const double BOSS_CX = 30.0;      // 凸台轴心 x
static const double BOSS_CY = 40.0;      // 凸台轴心 y
static const double BOSS_R = 15.0;       // 凸台半径真值
static const double BOSS_ZTOP = 70.0;    // 凸台顶
static const double TILT_DEG = 15.0;     // 倾斜参考面相对顶面倾角真值
static const double TILT_X0 = 92.0;      // 倾斜面起始 x
static const double NOISE_SIGMA = 0.05;  // 各点高度噪声标准差

static const double tiltSlope = std::tan(TILT_DEG * PI / 180.0); // 倾斜面斜率 dz/dx

// 俯视 footprint，单位 mm
static const double FX0 = 0.0, FX1 = 120.0, FY0 = 0.0, FY1 = 80.0;
static const double GRID = 0.5; // 采样栅格 mm

// ----------- 区域归属（俯视 x,y）-----------
static bool inTop(double x, double y) {
    if (x < 5 || x > 55 || y < 5 || y > 75) return false;
    return std::hypot(x - BOSS_CX, y - BOSS_CY) > BOSS_R + 0.5; // 挖去凸台底盘
}
static bool inStep(double x, double y) { return x >= 65 && x <= 90 && y >= 5 && y <= 75; }
static bool inTilt(double x, double y) { return x >= TILT_X0 && x <= 116 && y >= 5 && y <= 75; }
static bool inBossDisk(double x, double y) { return std::hypot(x - BOSS_CX, y - BOSS_CY) <= BOSS_R; }

static double tiltZ(double x) { return Z_STEP + tiltSlope * (x - TILT_X0); }

// 干净高度场（俯视，用于成图）。返回 false 表示该处无零件（背景）
static bool heightField(double x, double y, double* z) {
    if (inBossDisk(x, y) && x <= 55 && y <= 75 && x >= 5) { *z = BOSS_ZTOP; return true; } // 凸台顶盖
    if (inTop(x, y)) { *z = Z_TOP; return true; }
    if (inStep(x, y)) { *z = Z_STEP; return true; }
    if (inTilt(x, y)) { *z = tiltZ(x); return true; }
    return false;
}

// ===================== 点云合成 =====================
struct V3 { double x, y, z; };

struct Cloud {
    std::vector<V3> top, step, tilt, boss; // 四个特征面各自的点
};

// 生成点云：栅格采样四个平面区域 + 凸台侧面参数化采样，高度加 N(0,σ)
static Cloud synthesize(double bumpAmp, double bumpX, double bumpY, double bumpSigma) {
    Cloud c;
    std::mt19937 rng(41);
    std::normal_distribution<double> noise(0.0, NOISE_SIGMA);
    for (double y = FY0; y <= FY1; y += GRID) {
        for (double x = FX0; x <= FX1; x += GRID) {
            if (inTop(x, y)) {
                double z = Z_TOP + noise(rng);
                if (bumpAmp != 0.0) { // 人工翘曲（高斯包）
                    double r2 = (x - bumpX) * (x - bumpX) + (y - bumpY) * (y - bumpY);
                    z += bumpAmp * std::exp(-r2 / (2.0 * bumpSigma * bumpSigma));
                }
                c.top.push_back({ x, y, z });
            } else if (inStep(x, y)) {
                c.step.push_back({ x, y, Z_STEP + noise(rng) });
            } else if (inTilt(x, y)) {
                c.tilt.push_back({ x, y, tiltZ(x) + noise(rng) });
            }
        }
    }
    // 凸台侧面：(θ, h) 网格，半径方向加噪
    for (int it = 0; it < 72; ++it) {
        double th = it * 2.0 * PI / 72.0;
        for (double h = Z_TOP + 1.0; h <= BOSS_ZTOP - 1.0; h += GRID) {
            double rr = BOSS_R + noise(rng);
            c.boss.push_back({ BOSS_CX + rr * std::cos(th), BOSS_CY + rr * std::sin(th), h });
        }
    }
    return c;
}

// ===================== 手写最小二乘 =====================
// 3x3 线性方程组（Cramer）
static bool solve3(const double A[9], const double b[3], double x[3]) {
    auto det3 = [](const double* a) {
        return a[0] * (a[4] * a[8] - a[5] * a[7]) - a[1] * (a[3] * a[8] - a[5] * a[6]) +
               a[2] * (a[3] * a[7] - a[4] * a[6]);
    };
    double D = det3(A);
    if (std::fabs(D) < 1e-12) return false;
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
    int n = (int)p.size();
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
// 残差极差（最小二乘评定区平面度/直线度的数学本体）
static double peakToValley(const Plane& pl, const std::vector<V3>& p, double* rms = nullptr,
                           std::vector<double>* devOut = nullptr) {
    double mn = 1e18, mx = -1e18, s2 = 0;
    for (const auto& q : p) {
        double d = signedDist(pl, q);
        mn = std::min(mn, d); mx = std::max(mx, d); s2 += d * d;
        if (devOut) devOut->push_back(d);
    }
    if (rms) *rms = std::sqrt(s2 / p.size());
    return mx - mn;
}

// 最小区域平面度（min-zone）：在最小二乘残差基础上微调平面倾角，最小化极差
// 残差 r_i'(da,db)=r_i - da*(x_i-xc) - db*(y_i-yc)，坐标下降搜索 (da,db)
static double minZoneFlatness(const Plane& pl, const std::vector<V3>& p) {
    std::vector<double> r, dx, dy;
    r.reserve(p.size());
    for (const auto& q : p) {
        r.push_back(signedDist(pl, q));
        dx.push_back(q.x - pl.xc);
        dy.push_back(q.y - pl.yc);
    }
    auto p2v = [&](double da, double db) {
        double mn = 1e18, mx = -1e18;
        for (size_t i = 0; i < r.size(); ++i) {
            double v = r[i] - da * dx[i] - db * dy[i];
            mn = std::min(mn, v); mx = std::max(mx, v);
        }
        return mx - mn;
    };
    double da = 0, db = 0, best = p2v(0, 0), step = 0.01; // 0.01 mm/mm 初始步长
    for (int iter = 0; iter < 200 && step > 1e-6; ++iter) {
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

// 圆拟合（Kasa）：返回圆心 (cx,cy) 与半径 r；用于轴竖直的凸台
static bool fitCircleXY(const std::vector<V3>& p, double* cx, double* cy, double* r) {
    double Sxx = 0, Sxy = 0, Sx = 0, Syy = 0, Sy = 0, Sz = 0, Sxz = 0, Syz = 0;
    int n = (int)p.size();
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
        for (int y = y0; y <= y1; ++y)
            for (int x = x0; x <= x1; ++x) set(x, y, b, g, r);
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

static const int IMG_W = 480, IMG_H = 320;
static const double PXMM = 4.0; // px/mm
static int px(double x) { return (int)(x * PXMM + 0.5); }
static int py(double y) { return IMG_H - 1 - (int)(y * PXMM + 0.5); } // y 向上

// ===================== SDK 子进程探针 =====================
static void appendV3(SciVector3dArray& arr, const std::vector<V3>& p) {
    for (const auto& q : p) {
        SciVector3d v((float)q.x, (float)q.y, (float)q.z);
        arr.Append(v);
    }
}
static int runSdkProbe() {
    std::setvbuf(stdout, NULL, _IONBF, 0);
    Cloud clean = synthesize(0, 0, 0, 1);
    Cloud warp = synthesize(0.10, 40.0, 60.0, 8.0);
    SciVector3dArray topA, stepA, bossA, warpA;
    appendV3(topA, clean.top);
    appendV3(stepA, clean.step);
    appendV3(bossA, clean.boss);
    appendV3(warpA, warp.top);
    std::printf("[SDK ] 进入探针：top=%d step=%d boss=%d 点\n", topA.Length(), stepA.Length(), bossA.Length());

    SCIMV::SciSv3DGeometryMeasure gm;
    Sci3DPlane topPlane, stepPlane;
    double meTop = 0, meStep = 0;
    long rc = gm.LeastSquarePlaneFit(topA, 5.0, 5.0, 1, &topPlane, &meTop);
    std::printf("[SDK ] LeastSquarePlaneFit(top)  rc=%ld meanErr=%.5f\n", rc, meTop);
    long rc2 = gm.LeastSquarePlaneFit(stepA, 5.0, 5.0, 1, &stepPlane, &meStep);
    std::printf("[SDK ] LeastSquarePlaneFit(step) rc=%ld meanErr=%.5f\n", rc2, meStep);
    if (rc == 0 && rc2 == 0) {
        double dist = 0;
        long rc3 = gm.PlanesDistance(topPlane, stepPlane, &dist);
        std::printf("[SDK ] PlanesDistance(top|step) rc=%ld dist=%.5f mm (GT 20.000)\n", rc3, dist);
        double ang = 0;
        long rc4 = gm.AngleFromPlanes(topPlane, stepPlane, &ang);
        std::printf("[SDK ] AngleFromPlanes(top|step) rc=%ld angle=%.5f deg (GT 0.000)\n", rc4, ang);
    }
    SciVector3dArray tiltA;
    appendV3(tiltA, clean.tilt);
    Sci3DPlane tiltPlane;
    double meTilt = 0;
    long rc5 = gm.LeastSquarePlaneFit(tiltA, 5.0, 5.0, 1, &tiltPlane, &meTilt);
    if (rc5 == 0 && rc == 0) {
        double ang = 0;
        long rc6 = gm.AngleFromPlanes(topPlane, tiltPlane, &ang);
        std::printf("[SDK ] AngleFromPlanes(top|tilt) rc=%ld angle=%.5f deg (GT 15.000)\n", rc6, ang);
    }
    Sci3DCylinder cyl;
    double meCyl = 0;
    long rc7 = gm.LeastSquareCylinderFit(bossA, &cyl, &meCyl);
    std::printf("[SDK ] LeastSquareCylinderFit rc=%ld radius=%.5f mm (GT 15.000) meanErr=%.5f\n",
                rc7, rc7 == 0 ? cyl.Radius() : 0.0, meCyl);

    // GD&T 工具：平面度（最小二乘残差 / 切比雪夫最小区域）+ 台阶面平行度
    SCIMV::SciSv3DGDTTools gdt;
    double fRes = 0, fResW = 0, fCheb = 0;
    long rg1 = gdt.ResidualFlatness(topA, &fRes);
    std::printf("[SDK ] GDT ResidualFlatness(top clean) rc=%ld v=%.5f\n", rg1, fRes);
    long rg2 = gdt.ResidualFlatness(warpA, &fResW);
    std::printf("[SDK ] GDT ResidualFlatness(top warped) rc=%ld v=%.5f\n", rg2, fResW);
    long rg3 = gdt.ChebyshevFlatness(topA, 1, 0.0, &fCheb);
    std::printf("[SDK ] GDT ChebyshevFlatness(top clean,min-zone) rc=%ld v=%.5f\n", rg3, fCheb);
    if (rc == 0) {
        double par = 0;
        long rg4 = gdt.Parallelism(stepA, topPlane, 0, 0.0, &par);
        std::printf("[SDK ] GDT Parallelism(step|top) rc=%ld v=%.5f\n", rg4, par);
    }
    std::printf("[SDK ] —— 若上述值为真实 mm 量纲（与手写对照接近），则 3D GDTTools 不同于 ch21 的归一化[0,1]\n");
    return 0;
}

// ===================== 主流程 =====================
int main(int argc, char** argv) {
    std::setvbuf(stdout, NULL, _IONBF, 0);
    if (argc > 1 && std::strcmp(argv[1], "sdkprobe") == 0) return runSdkProbe();
    const char* exePath = argv[0];
    std::printf("=== CH41 3D 测量（表面/几何/GD&T） ===\n");

    // ---------- 1. 合成精密机加工块点云 ----------
    Cloud cl = synthesize(0, 0, 0, 1);
    Cloud warp = synthesize(0.10, 40.0, 60.0, 8.0); // 顶面叠 0.1mm 高斯翘曲
    std::printf("[合成] 点数: 顶面=%zu 台阶面=%zu 倾斜面=%zu 凸台侧面=%zu, 噪声σ=%.3fmm\n",
                cl.top.size(), cl.step.size(), cl.tilt.size(), cl.boss.size(), NOISE_SIGMA);

    // part_3d.png：俯视高度编码图
    {
        Canvas c(IMG_W, IMG_H);
        c.rect(0, 0, IMG_W - 1, IMG_H - 1, 245, 245, 245);
        for (int yy = 0; yy < IMG_H; ++yy)
            for (int xx = 0; xx < IMG_W; ++xx) {
                double wx = xx / PXMM, wy = (IMG_H - 1 - yy) / PXMM, z;
                if (heightField(wx, wy, &z)) {
                    int b, g, r;
                    jet((z - Z_STEP) / (BOSS_ZTOP - Z_STEP), &b, &g, &r); // 30..70 → 蓝..红
                    c.set(xx, yy, b, g, r);
                }
            }
        if (!c.save("part_3d")) return 1;
    }

    // ---------- 2. 平面拟合与台阶高 ----------
    Plane topPl, stepPl, tiltPl;
    if (!fitPlane(cl.top, &topPl) || !fitPlane(cl.step, &stepPl) || !fitPlane(cl.tilt, &tiltPl)) {
        std::printf("plane fit failed\n"); return 1;
    }
    // 台阶高 = 台阶面质心到顶面的垂距（沿顶面法向）
    V3 stepCentroid{ stepPl.xc, stepPl.yc, stepPl.a * stepPl.xc + stepPl.b * stepPl.yc + stepPl.c };
    double stepH = std::fabs(signedDist(topPl, stepCentroid));
    std::printf("[平面] 顶面 z=%.4f x+%.4f y+%.4f, 台阶面 z=%.4f\n", topPl.a, topPl.b, topPl.c,
                stepPl.a * stepPl.xc + stepPl.b * stepPl.yc + stepPl.c);
    std::printf("[台阶] 台阶高=%.4f mm  (GT %.3f, err %+.4f)\n", stepH, STEP_GT, stepH - STEP_GT);

    // planes_fit.png：分割着色 + 拟合面投影
    {
        Canvas c(IMG_W, IMG_H);
        c.rect(0, 0, IMG_W - 1, IMG_H - 1, 250, 250, 250);
        for (int yy = 0; yy < IMG_H; ++yy)
            for (int xx = 0; xx < IMG_W; ++xx) {
                double wx = xx / PXMM, wy = (IMG_H - 1 - yy) / PXMM, z;
                if (!heightField(wx, wy, &z)) continue;
                if (inBossDisk(wx, wy)) c.set(xx, yy, 60, 60, 220);       // 凸台 红
                else if (inTop(wx, wy)) c.set(xx, yy, 200, 120, 60);      // 顶面 蓝
                else if (inStep(wx, wy)) c.set(xx, yy, 70, 180, 70);      // 台阶面 绿
                else if (inTilt(wx, wy)) c.set(xx, yy, 60, 160, 230);     // 倾斜面 橙
            }
        if (!c.save("planes_fit")) return 1;
    }

    // ---------- 3. 平面度（GD&T）：干净 vs 翘曲 ----------
    double rmsClean = 0, rmsWarp = 0;
    std::vector<double> devClean, devWarp;
    double flatClean = peakToValley(topPl, cl.top, &rmsClean, &devClean);
    Plane warpPl;
    fitPlane(warp.top, &warpPl);
    double flatWarp = peakToValley(warpPl, warp.top, &rmsWarp, &devWarp);
    double flatCleanMZ = minZoneFlatness(topPl, cl.top);
    double flatWarpMZ = minZoneFlatness(warpPl, warp.top);
    std::printf("[平面度] 干净: 最小二乘区 P2V=%.4f mm (RMS %.4f), 最小区域 MZ=%.4f mm\n",
                flatClean, rmsClean, flatCleanMZ);
    std::printf("[平面度] 翘曲(+0.1mm包): 最小二乘区 P2V=%.4f mm (RMS %.4f), 最小区域 MZ=%.4f mm\n",
                flatWarp, rmsWarp, flatWarpMZ);
    std::printf("         —— 同一组点，最小区域评定 < 最小二乘评定（基准面取法不同，值就不同）\n");

    // flatness_plot.png：顶面残差热图（干净 | 翘曲），×放大色标 ±0.15mm
    {
        const int PW = 480, PH = 220, pad = 10;
        Canvas c(PW, PH);
        const double SCALE = 0.15; // 色标半量程 mm
        auto draw = [&](const std::vector<V3>& pts, const Plane& pl, int ox) {
            for (const auto& q : pts) {
                double d = signedDist(pl, q);
                int b, g, r;
                diverging(d / SCALE, &b, &g, &r);
                int X = ox + (int)((q.x - 5.0) * 4.0);
                int Y = pad + (int)((75.0 - q.y) * 2.6);
                c.dot(X, Y, 1, b, g, r);
            }
        };
        draw(cl.top, topPl, pad);             // 左：干净
        draw(warp.top, warpPl, pad + 235);    // 右：翘曲
        if (!c.save("flatness_plot")) return 1;
    }

    // ---------- 4. 凸台圆柱拟合与直径/圆柱度 ----------
    double cx = 0, cy = 0, rr = 0;
    if (!fitCircleXY(cl.boss, &cx, &cy, &rr)) { std::printf("cylinder fit failed\n"); return 1; }
    double cmn = 1e18, cmx = -1e18;
    std::vector<double> phi, rdev;
    for (const auto& q : cl.boss) {
        double d = std::hypot(q.x - cx, q.y - cy) - rr;
        cmn = std::min(cmn, d); cmx = std::max(cmx, d);
        phi.push_back(std::atan2(q.y - cy, q.x - cx));
        rdev.push_back(d);
    }
    double cylindricity = cmx - cmn;
    std::printf("[凸台] 轴心=(%.3f,%.3f) (GT %.1f,%.1f), 半径=%.4f mm (GT %.3f, err %+.4f)\n",
                cx, cy, BOSS_CX, BOSS_CY, rr, BOSS_R, rr - BOSS_R);
    std::printf("[凸台] 圆柱度(径向极差)=%.4f mm (理想 0, 噪声限 ~6σ=%.3f)\n", cylindricity, 6 * NOISE_SIGMA);

    // cylinder_fit.png：径向偏差极坐标图（×放大）
    {
        const int PW = 320, PH = 320;
        Canvas c(PW, PH);
        const double pcx = 160, pcy = 160, R0 = 110, MAG = 220; // 偏差放大 220×
        for (int i = 0; i < 1440; ++i) { // 名义圆
            double a = i * PI / 720.0;
            c.set((int)(pcx + R0 * std::cos(a)), (int)(pcy + R0 * std::sin(a)), 200, 200, 200);
        }
        std::vector<int> idx(phi.size());
        for (size_t i = 0; i < idx.size(); ++i) idx[i] = (int)i;
        std::sort(idx.begin(), idx.end(), [&](int a, int b) { return phi[a] < phi[b]; });
        double pX = -1, pY = -1;
        for (size_t k = 0; k <= idx.size(); ++k) {
            int i = idx[k % idx.size()];
            double R = R0 + MAG * rdev[i];
            double X = pcx + R * std::cos(phi[i]), Y = pcy + R * std::sin(phi[i]);
            if (pX >= 0) c.seg(pX, pY, X, Y, 60, 60, 220);
            pX = X; pY = Y;
        }
        if (!c.save("cylinder_fit")) return 1;
    }

    // ---------- 5. 面间夹角：顶面 vs 倾斜参考面 ----------
    V3 nTop = planeNormal(topPl), nTilt = planeNormal(tiltPl);
    double dotv = nTop.x * nTilt.x + nTop.y * nTilt.y + nTop.z * nTilt.z;
    double angle = std::acos(std::min(1.0, std::fabs(dotv))) * 180.0 / PI;
    std::printf("[夹角] 顶面∠倾斜面=%.4f deg (GT %.3f, err %+.4f)\n", angle, TILT_DEG, angle - TILT_DEG);

    // angle_profile.png：y=60 处 x-z 剖面，标注顶面/台阶/倾斜面与夹角
    {
        const int PW = 480, PH = 260;
        Canvas c(PW, PH);
        c.rect(0, 0, PW - 1, PH - 1, 250, 250, 250);
        auto X = [&](double x) { return (int)(20 + x * 3.6); };
        auto Y = [&](double z) { return (int)(PH - 30 - (z - 20) * 4.0); };
        c.seg(X(0), Y(20), X(120), Y(20), 200, 200, 200); // z=20 基线
        double yslice = 60.0, pX = -1, pY = -1;
        for (double x = 0; x <= 120; x += 0.25) {
            double z;
            if (!heightField(x, yslice, &z)) { pX = -1; continue; }
            int sx = X(x), sy = Y(z);
            if (pX >= 0) c.seg(pX, pY, sx, sy, 40, 40, 40);
            pX = sx; pY = sy;
        }
        // 顶面与倾斜面延长虚线 + 夹角标注点
        c.seg(X(5), Y(Z_TOP), X(60), Y(Z_TOP), 200, 120, 60);
        for (double x = TILT_X0; x <= 116; x += 1.0)
            c.dot(X(x), Y(tiltZ(x)), 0, 60, 160, 230);
        if (!c.save("angle_profile")) return 1;
    }

    // ---------- 6. SDK 对照（子进程探针） ----------
    std::printf("\n[SDK ] 启动 SciSv3DGeometryMeasure / SciSv3DGDTTools 子进程探针……\n");
    {
        char cmd[600];
        std::snprintf(cmd, sizeof(cmd), "\"%s\" sdkprobe", exePath);
        int rc = std::system(cmd);
        if (rc != 0)
            std::printf("[SDK ] 探针子进程异常退出 (0x%08X)——3D 模块本机缺陷，主链已用手写最小二乘\n",
                        (unsigned)rc);
    }

    // ---------- 7. GD&T 教学点 + 汇总表 ----------
    std::printf("\n[GD&T] 基准依赖性：平面度/平行度的数值取决于参考面的评定方法——\n");
    std::printf("        同一顶面，最小二乘基准 P2V=%.4f，最小区域基准 MZ=%.4f（后者必然≤前者）。\n",
                flatClean, flatCleanMZ);
    std::printf("        报告形位公差必须连同评定方法一并给出，否则数值无意义（与 ch21 同一课）。\n");

    std::printf("\n==== CH41 measured vs ground truth ====\n");
    std::printf("%-34s meas=%9.4f  GT=%9.3f  err=%+.4f\n", "step height (mm)", stepH, STEP_GT, stepH - STEP_GT);
    std::printf("%-34s meas=%9.4f  GT=%9.3f  err=%+.4f\n", "boss radius (mm)", rr, BOSS_R, rr - BOSS_R);
    std::printf("%-34s meas=%9.4f  GT=%9.3f  err=%+.4f\n", "face angle top|tilt (deg)", angle, TILT_DEG, angle - TILT_DEG);
    std::printf("%-34s LSQ=%8.4f  MZ=%8.4f  (ideal 0)\n", "flatness clean (mm)", flatClean, flatCleanMZ);
    std::printf("%-34s LSQ=%8.4f  MZ=%8.4f  (>clean)\n", "flatness warped (mm)", flatWarp, flatWarpMZ);
    std::printf("%-34s meas=%9.4f             (ideal 0)\n", "cylindricity (mm)", cylindricity);
    std::printf("CH41 EXAMPLE OK\n");
    return 0;
}
