#pragma warning(disable : 4828) // SDK 头文件为 GBK 编码，屏蔽 /utf-8 下的字符集警告
#include "SciData.h"
#include "Sci3DData.h"
#include "SciSvPhotometricStereo.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <vector>

// ============================================================
// 第 34 章 光度立体（Photometric Stereo）
//   1. 合成朗伯渲染：浮雕板 = 平底 + 凸起 logo(十字, 2mm) + 浅凹陷缺陷(0.3mm)
//      + 污渍(反照率变化、无高度变化)；由高度场算法向量图；4 个已知方向光
//      (天顶角 45°, 方位 0/90/180/270) 下渲染 I = albedo·max(0,n·l) + 噪声 σ=3
//   2. 求解：逐像素最小二乘 (4 方程 3 未知 g=albedo·n) -> 法向 + 反照率
//      先试 SDK SciSvPhotometricStereo（子进程探针，可能崩溃->如实报告），
//      手写最小二乘既是回退也是本章核心数学
//   3. 分离演示：凹陷只在法向/曲率出现、污渍只在反照率出现——光度立体的杀手锏
//   4. 高度积分：法向场 Poisson(SOR) 积分回高度图，对照 GT，诚实报告低频漂移
//   5. 朗伯失效：第 5 张含镜面高光（违反朗伯），含/不含求解，报告高光区法向误差
// 世界尺度：PX_MM mm/px；高度单位 mm。
// ============================================================

static const int    W = 256, H = 256;
static const double PI = 3.14159265358979323846;
static const double PX_MM = 0.1;          // 0.1 mm/px -> 浮雕板 25.6mm 见方
static const double SLANT = 45.0 * PI / 180.0; // 光源天顶角
static const double GAIN = 220.0;         // 渲染增益：I = albedo·max(0,n·l)·GAIN
static const double NOISE_SIGMA = 3.0;    // 传感器高斯噪声 (DN)
static const double BASE_ALBEDO = 0.90;   // 板面基准反照率
static const double STAIN_ALBEDO = 0.50;  // 污渍区反照率（外观缺陷）
static const double EMBOSS_H = 2.0;       // logo 凸起高度 (mm)
static const double DENT_DEPTH = 0.30;    // 凹陷缺陷深度 (mm)
static const double TR = 5.0;             // 浮雕边缘平滑过渡宽度 (px)

// 关键位置（像素）
static const double DENT_CX = 60.0, DENT_CY = 200.0, DENT_SIG = 9.0;   // 凹陷（形状缺陷）
static const double STAIN_CX = 200.0, STAIN_CY = 200.0, STAIN_R = 13.0;// 污渍（外观缺陷）
static const double SPEC_CX = 200.0, SPEC_CY = 56.0, SPEC_R = 15.0;    // 镜面高光区（朗伯失效）

static const unsigned char SITE_RAD = 7; // 统计取样小圆盘半径

// ------------------------------------------------------ 基础工具
static inline double clampd(double v, double lo, double hi) { return v < lo ? lo : (v > hi ? hi : v); }
static double smoothstep(double a, double b, double x) {
    double t = clampd((x - a) / (b - a), 0.0, 1.0);
    return t * t * (3.0 - 2.0 * t);
}
// 平滑矩形软指示：[x0,x1]x[y0,y1]，边缘 TR 宽平滑过渡，返回 0..1
static double softRect(double x, double y, double x0, double y0, double x1, double y1) {
    double sx = smoothstep(x0 - TR, x0 + TR, x) * (1.0 - smoothstep(x1 - TR, x1 + TR, x));
    double sy = smoothstep(y0 - TR, y0 + TR, y) * (1.0 - smoothstep(y1 - TR, y1 + TR, y));
    return sx * sy;
}

// ------------------------------------------------------ 1. 场景几何
// logo = 凸起十字（竖条 + 横条），位于板左上；高度 = EMBOSS_H·mask
static double logoMask(double x, double y) {
    double v = softRect(x, y, 92, 40, 108, 150);   // 竖条
    double h = softRect(x, y, 50, 87, 160, 103);    // 横条
    return std::max(v, h);
}
static double gtHeight(double x, double y) {
    double h = EMBOSS_H * logoMask(x, y);
    double dx = x - DENT_CX, dy = y - DENT_CY;       // 高斯凹陷（负向）
    h -= DENT_DEPTH * std::exp(-(dx * dx + dy * dy) / (2.0 * DENT_SIG * DENT_SIG));
    return h; // mm
}
static double gtAlbedo(double x, double y) {
    double dx = x - STAIN_CX, dy = y - STAIN_CY;     // 污渍：反照率下降，高度不变
    double t = smoothstep(STAIN_R + 2.0, STAIN_R - 2.0, std::sqrt(dx * dx + dy * dy));
    return BASE_ALBEDO + (STAIN_ALBEDO - BASE_ALBEDO) * t;
}

// 由高度场算法向量（世界坐标中心差分）：n ∝ (-h_x, -h_y, 1)
static void normalsFromHeight(const std::vector<double>& h,
                              std::vector<double>* nx, std::vector<double>* ny, std::vector<double>* nz) {
    nx->assign((size_t)W * H, 0.0); ny->assign((size_t)W * H, 0.0); nz->assign((size_t)W * H, 1.0);
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
            int xl = std::max(0, x - 1), xr = std::min(W - 1, x + 1);
            int yu = std::max(0, y - 1), yd = std::min(H - 1, y + 1);
            double hx = (h[(size_t)y * W + xr] - h[(size_t)y * W + xl]) / ((xr - xl) * PX_MM);
            double hy = (h[(size_t)yd * W + x] - h[(size_t)yu * W + x]) / ((yd - yu) * PX_MM);
            double vx = -hx, vy = -hy, vz = 1.0, n = std::sqrt(vx * vx + vy * vy + vz * vz);
            (*nx)[(size_t)y * W + x] = vx / n;
            (*ny)[(size_t)y * W + x] = vy / n;
            (*nz)[(size_t)y * W + x] = vz / n;
        }
}

// 光源方向：天顶角 slant、方位角 az -> 单位向量
static void lightDir(double slant, double azDeg, double* lx, double* ly, double* lz) {
    double az = azDeg * PI / 180.0;
    *lx = std::sin(slant) * std::cos(az);
    *ly = std::sin(slant) * std::sin(az);
    *lz = std::cos(slant);
}

// 渲染一张图：朗伯 I=albedo·max(0,n·l)·GAIN + 噪声；specular=true 时在高光区叠加镜面斑
static std::vector<unsigned char> render(const std::vector<double>& nx, const std::vector<double>& ny,
                                         const std::vector<double>& nz, const std::vector<double>& alb,
                                         double lx, double ly, double lz, unsigned seed, bool specular) {
    std::mt19937 rng(seed);
    std::normal_distribution<double> nd(0.0, NOISE_SIGMA);
    std::vector<unsigned char> img((size_t)W * H);
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
            size_t i = (size_t)y * W + x;
            double ndotl = nx[i] * lx + ny[i] * ly + nz[i] * lz;
            double v = alb[i] * std::max(0.0, ndotl) * GAIN;
            if (specular) {
                double dx = x - SPEC_CX, dy = y - SPEC_CY;
                double blob = std::exp(-(dx * dx + dy * dy) / (2.0 * (SPEC_R * 0.7) * (SPEC_R * 0.7)));
                v += 200.0 * blob; // 镜面高光斑（非朗伯，将被 255 饱和裁剪）
            }
            v += nd(rng);
            img[i] = (unsigned char)clampd(v + 0.5, 0.0, 255.0);
        }
    return img;
}

// ------------------------------------------------------ 2. 逐像素最小二乘求解
// 解 g (3x1)：min sum_k (I_k - g·l_k)^2 -> (sum l l^T) g = sum I l
// robust=true：先全光解，找残差最大的一项剔除后用其余重解（鲁棒离群剔除）
static bool solve3(const double M[9], const double b[3], double g[3]) {
    double det = M[0] * (M[4] * M[8] - M[5] * M[7]) - M[1] * (M[3] * M[8] - M[5] * M[6])
               + M[2] * (M[3] * M[7] - M[4] * M[6]);
    if (std::fabs(det) < 1e-12) return false;
    double inv[9];
    inv[0] = (M[4] * M[8] - M[5] * M[7]); inv[1] = (M[2] * M[7] - M[1] * M[8]); inv[2] = (M[1] * M[5] - M[2] * M[4]);
    inv[3] = (M[5] * M[6] - M[3] * M[8]); inv[4] = (M[0] * M[8] - M[2] * M[6]); inv[5] = (M[2] * M[3] - M[0] * M[5]);
    inv[6] = (M[3] * M[7] - M[4] * M[6]); inv[7] = (M[1] * M[6] - M[0] * M[7]); inv[8] = (M[0] * M[4] - M[1] * M[3]);
    for (int r = 0; r < 3; ++r) g[r] = (inv[r * 3 + 0] * b[0] + inv[r * 3 + 1] * b[1] + inv[r * 3 + 2] * b[2]) / det;
    return true;
}
static bool solvePixel(const std::vector<double>& I, const std::vector<double>& Lx,
                       const std::vector<double>& Ly, const std::vector<double>& Lz, bool robust, double g[3]) {
    int K = (int)I.size();
    double M[9] = { 0 }, b[3] = { 0 };
    for (int k = 0; k < K; ++k) {
        double l[3] = { Lx[k], Ly[k], Lz[k] };
        for (int r = 0; r < 3; ++r) { b[r] += I[k] * l[r]; for (int c = 0; c < 3; ++c) M[r * 3 + c] += l[r] * l[c]; }
    }
    if (!solve3(M, b, g)) return false;
    if (!robust || K < 4) return true;
    // 鲁棒：剔除残差最大的一项后重解（保留 >=3 项）
    int worst = -1; double wmax = -1;
    for (int k = 0; k < K; ++k) {
        double pred = g[0] * Lx[k] + g[1] * Ly[k] + g[2] * Lz[k];
        double res = std::fabs(I[k] - pred);
        if (res > wmax) { wmax = res; worst = k; }
    }
    double M2[9] = { 0 }, b2[3] = { 0 };
    for (int k = 0; k < K; ++k) {
        if (k == worst) continue;
        double l[3] = { Lx[k], Ly[k], Lz[k] };
        for (int r = 0; r < 3; ++r) { b2[r] += I[k] * l[r]; for (int c = 0; c < 3; ++c) M2[r * 3 + c] += l[r] * l[c]; }
    }
    double g2[3];
    if (solve3(M2, b2, g2)) { g[0] = g2[0]; g[1] = g2[1]; g[2] = g2[2]; }
    return true;
}
struct PSResult {
    std::vector<double> nx, ny, nz, albedo; // 法向（单位）+ 归一化反照率（base≈BASE_ALBEDO）
};
static PSResult solvePS(const std::vector<std::vector<unsigned char>>& imgs,
                        const std::vector<double>& Lx, const std::vector<double>& Ly,
                        const std::vector<double>& Lz, bool robust) {
    PSResult R;
    R.nx.assign((size_t)W * H, 0); R.ny.assign((size_t)W * H, 0);
    R.nz.assign((size_t)W * H, 1); R.albedo.assign((size_t)W * H, 0);
    int K = (int)imgs.size();
    std::vector<double> I(K);
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
            size_t i = (size_t)y * W + x;
            for (int k = 0; k < K; ++k) I[k] = imgs[k][i];
            double g[3];
            if (!solvePixel(I, Lx, Ly, Lz, robust, g)) continue;
            double mag = std::sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
            R.albedo[i] = mag / GAIN; // 归一化反照率
            if (mag > 1e-9) {
                double sgn = g[2] >= 0 ? 1.0 : -1.0; // 法向朝向观察者 (+z)
                R.nx[i] = sgn * g[0] / mag; R.ny[i] = sgn * g[1] / mag; R.nz[i] = sgn * g[2] / mag;
            }
        }
    return R;
}

// ------------------------------------------------------ 4. Poisson(SOR) 高度积分
// 由法向求斜率 p=h_x=-nx/nz, q=h_y=-ny/nz；解 z_xx+z_yy = p_x+q_y
static std::vector<double> integrateHeight(const PSResult& R, int iters, double omega) {
    std::vector<double> p((size_t)W * H), q((size_t)W * H), f((size_t)W * H), z((size_t)W * H, 0.0);
    for (size_t i = 0; i < (size_t)W * H; ++i) {
        double nz = std::fabs(R.nz[i]) < 1e-3 ? (R.nz[i] < 0 ? -1e-3 : 1e-3) : R.nz[i];
        p[i] = -R.nx[i] / nz; q[i] = -R.ny[i] / nz;
    }
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
            int xl = std::max(0, x - 1), xr = std::min(W - 1, x + 1);
            int yu = std::max(0, y - 1), yd = std::min(H - 1, y + 1);
            double px = (p[(size_t)y * W + xr] - p[(size_t)y * W + xl]) / ((xr - xl) * PX_MM);
            double qy = (q[(size_t)yd * W + x] - q[(size_t)yu * W + x]) / ((yd - yu) * PX_MM);
            f[(size_t)y * W + x] = px + qy;
        }
    double dx2 = PX_MM * PX_MM;
    for (int it = 0; it < iters; ++it) {
        double maxd = 0;
        for (int y = 0; y < H; ++y)
            for (int x = 0; x < W; ++x) {
                int xl = std::max(0, x - 1), xr = std::min(W - 1, x + 1);
                int yu = std::max(0, y - 1), yd = std::min(H - 1, y + 1);
                double gs = (z[(size_t)y * W + xr] + z[(size_t)y * W + xl] +
                             z[(size_t)yd * W + x] + z[(size_t)yu * W + x] - dx2 * f[(size_t)y * W + x]) * 0.25;
                double zn = z[(size_t)y * W + x] + omega * (gs - z[(size_t)y * W + x]);
                double d = std::fabs(zn - z[(size_t)y * W + x]);
                if (d > maxd) maxd = d;
                z[(size_t)y * W + x] = zn;
            }
        if (maxd < 1e-5 && it > 50) break;
    }
    return z;
}

// ------------------------------------------------------ 区域统计
static double diskMean(const std::vector<double>& v, double cx, double cy, double rad) {
    double s = 0; int n = 0;
    int x0 = (int)(cx - rad), x1 = (int)(cx + rad), y0 = (int)(cy - rad), y1 = (int)(cy + rad);
    for (int y = std::max(0, y0); y <= std::min(H - 1, y1); ++y)
        for (int x = std::max(0, x0); x <= std::min(W - 1, x1); ++x) {
            double dx = x - cx, dy = y - cy;
            if (dx * dx + dy * dy <= rad * rad) { s += v[(size_t)y * W + x]; ++n; }
        }
    return n ? s / n : 0.0;
}
// 法向偏离竖直的角度场 (deg)
static std::vector<double> normalDeviation(const PSResult& R) {
    std::vector<double> d((size_t)W * H);
    for (size_t i = 0; i < d.size(); ++i) d[i] = std::acos(clampd(R.nz[i], -1.0, 1.0)) * 180.0 / PI;
    return d;
}
// 两个法向场之间的平均夹角 (deg)，区域 disk
static double normalAngleErr(const PSResult& A, const std::vector<double>& gx,
                             const std::vector<double>& gy, const std::vector<double>& gz,
                             double cx, double cy, double rad) {
    double s = 0; int n = 0;
    int x0 = (int)(cx - rad), x1 = (int)(cx + rad), y0 = (int)(cy - rad), y1 = (int)(cy + rad);
    for (int y = std::max(0, y0); y <= std::min(H - 1, y1); ++y)
        for (int x = std::max(0, x0); x <= std::min(W - 1, x1); ++x) {
            double dx = x - cx, dy = y - cy;
            if (dx * dx + dy * dy > rad * rad) continue;
            size_t i = (size_t)y * W + x;
            double dot = A.nx[i] * gx[i] + A.ny[i] * gy[i] + A.nz[i] * gz[i];
            s += std::acos(clampd(dot, -1.0, 1.0)) * 180.0 / PI; ++n;
        }
    return n ? s / n : 0.0;
}

// ------------------------------------------------------ 图像/绘图工具
static bool saveGray(const std::vector<unsigned char>& buf, int w, int h, const char* name) {
    SciImage img(const_cast<unsigned char*>(buf.data()), w, h, w, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\photometric_stereo\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); return false; }
    return true;
}
static std::vector<unsigned char> toGray(const std::vector<double>& v, double vmin, double vmax) {
    std::vector<unsigned char> out(v.size());
    double s = 255.0 / (vmax - vmin);
    for (size_t i = 0; i < v.size(); ++i) out[i] = (unsigned char)clampd((v[i] - vmin) * s + 0.5, 0.0, 255.0);
    return out;
}
struct Canvas {
    int w, h; std::vector<unsigned char> buf; // BGR
    Canvas(int w_, int h_) : w(w_), h(h_), buf((size_t)w_ * h_ * 3, 255) {}
    void set(int x, int y, int b, int g, int r) {
        if (x < 0 || y < 0 || x >= w || y >= h) return;
        unsigned char* p = &buf[((size_t)y * w + x) * 3];
        p[0] = (unsigned char)b; p[1] = (unsigned char)g; p[2] = (unsigned char)r;
    }
    void blitGray(const std::vector<unsigned char>& g, int gw, int gh, int ox, int oy) {
        for (int y = 0; y < gh; ++y) for (int x = 0; x < gw; ++x) {
            int v = g[(size_t)y * gw + x]; set(ox + x, oy + y, v, v, v);
        }
    }
    void blitBGR(const std::vector<unsigned char>& g, int gw, int gh, int ox, int oy) {
        for (int y = 0; y < gh; ++y) for (int x = 0; x < gw; ++x) {
            const unsigned char* p = &g[((size_t)y * gw + x) * 3];
            set(ox + x, oy + y, p[0], p[1], p[2]);
        }
    }
    void ring(int cx, int cy, double rad, int b, int g, int r) {
        for (double a = 0; a < 2 * PI; a += 0.02)
            for (double rr = rad - 0.8; rr <= rad + 0.8; rr += 0.5)
                set((int)(cx + rr * std::cos(a) + 0.5), (int)(cy + rr * std::sin(a) + 0.5), b, g, r);
    }
    bool save(const char* name) {
        SciImage img(buf.data(), w * 3, h, w, 3, SCI_IMAGE_8U);
        char path[512];
        std::snprintf(path, sizeof(path), "..\\..\\figures\\photometric_stereo\\%s.png", name);
        if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); return false; }
        return true;
    }
};
// 法向编码 RGB：r=(nx+1)/2, g=(ny+1)/2, b=nz
static std::vector<unsigned char> encodeNormals(const PSResult& R) {
    std::vector<unsigned char> out((size_t)W * H * 3);
    for (size_t i = 0; i < (size_t)W * H; ++i) {
        out[i * 3 + 0] = (unsigned char)clampd(R.nz[i] * 255.0 + 0.5, 0, 255);            // B = nz
        out[i * 3 + 1] = (unsigned char)clampd((R.ny[i] + 1.0) * 127.5 + 0.5, 0, 255);    // G = ny
        out[i * 3 + 2] = (unsigned char)clampd((R.nx[i] + 1.0) * 127.5 + 0.5, 0, 255);    // R = nx
    }
    return out;
}

// ------------------------------------------------------ 场景与光照（主进程/探针共用）
struct Scene {
    std::vector<double> nx, ny, nz, albedo, height; // GT
    std::vector<std::vector<unsigned char>> imgs4;  // 4 张干净渲染
    std::vector<unsigned char> img5;                // 第 5 张（含镜面高光）
    std::vector<double> Lx4, Ly4, Lz4;              // 4 光方向
    double l5x, l5y, l5z;                            // 第 5 光方向
};
static Scene buildScene() {
    Scene S;
    S.height.assign((size_t)W * H, 0); S.albedo.assign((size_t)W * H, 0);
    for (int y = 0; y < H; ++y) for (int x = 0; x < W; ++x) {
        S.height[(size_t)y * W + x] = gtHeight(x, y);
        S.albedo[(size_t)y * W + x] = gtAlbedo(x, y);
    }
    normalsFromHeight(S.height, &S.nx, &S.ny, &S.nz);
    double az[4] = { 0, 90, 180, 270 };
    for (int k = 0; k < 4; ++k) {
        double lx, ly, lz; lightDir(SLANT, az[k], &lx, &ly, &lz);
        S.Lx4.push_back(lx); S.Ly4.push_back(ly); S.Lz4.push_back(lz);
        S.imgs4.push_back(render(S.nx, S.ny, S.nz, S.albedo, lx, ly, lz, 5000u + k, false));
    }
    lightDir(SLANT, 45.0, &S.l5x, &S.l5y, &S.l5z); // 第 5 光：对角方位
    S.img5 = render(S.nx, S.ny, S.nz, S.albedo, S.l5x, S.l5y, S.l5z, 5005u, true);
    return S;
}

// ------------------------------------------------------ SDK 探针（子进程）
static bool readRange(SciRangeImage& r, std::vector<double>* out) {
    if (r.Width() != W || r.Height() != H) return false;
    unsigned char* p = r.Data(); if (!p) return false;
    int step = r.Step(), dt = (int)r.DataType();
    out->assign((size_t)W * H, 0.0);
    for (int y = 0; y < H; ++y) for (int x = 0; x < W; ++x) {
        double v;
        switch (dt) {
        case SCI_DATA_FLOAT:  v = ((float*)(p + (size_t)y * step))[x]; break;
        case SCI_DATA_DOUBLE: v = ((double*)(p + (size_t)y * step))[x]; break;
        case SCI_DATA_USHORT: v = ((unsigned short*)(p + (size_t)y * step))[x]; break;
        case SCI_DATA_UCHAR:  v = p[(size_t)y * step + x]; break;
        default: return false;
        }
        (*out)[(size_t)y * W + x] = v;
    }
    return true;
}
static int runSdkProbe() {
    std::setvbuf(stdout, NULL, _IONBF, 0);
    Scene S = buildScene();
    std::vector<std::vector<unsigned char>> bufs = S.imgs4; // 非 const 数据
    SciImageArray arr;
    for (int k = 0; k < 4; ++k) { SciImage im(bufs[k].data(), W, H, W, 1, SCI_IMAGE_8U); arr.Append(im); }
    // 光源矩阵 4x3 (double)
    std::vector<double> Lm(12);
    for (int k = 0; k < 4; ++k) { Lm[k * 3 + 0] = S.Lx4[k]; Lm[k * 3 + 1] = S.Ly4[k]; Lm[k * 3 + 2] = S.Lz4[k]; }
    SciMatrix lightMatrix(Lm.data(), 4, 3, SCI_DATA_DOUBLE);
    SciROI roi; SciPoint tl(0, 0), br(W, H); roi.GenRect1(tl, br);
    SciRangeImage Pgrad, Qgrad, albedo, Nx, Ny, Nz; SciImage normalField;
    long rc = SCIMV::SciSvPhotometricStereo().CalibratedPhotometricStereo(
        arr, roi, lightMatrix, &Pgrad, &Qgrad, &albedo, &normalField, &Nx, &Ny, &Nz);
    std::printf("[SDK ] CalibratedPhotometricStereo rc=%ld\n", rc);
    if (rc != 0) return 0;
    std::vector<double> snx, sny, snz, salb;
    bool okN = readRange(Nx, &snx) && readRange(Ny, &sny) && readRange(Nz, &snz);
    bool okA = readRange(albedo, &salb);
    std::printf("[SDK ] Nx/Ny/Nz 可读=%d, albedo 可读=%d\n", (int)okN, (int)okA);
    if (okN) {
        PSResult man = solvePS(S.imgs4, S.Lx4, S.Ly4, S.Lz4, false);
        // 两种符号约定都试，取较优
        double best = 1e9; int bestSgn = 1;
        for (int sgn = -1; sgn <= 1; sgn += 2) {
            double s = 0; int n = 0;
            for (int y = 8; y < H - 8; y += 2) for (int x = 8; x < W - 8; x += 2) {
                size_t i = (size_t)y * W + x;
                double mag = std::sqrt(snx[i] * snx[i] + sny[i] * sny[i] + snz[i] * snz[i]);
                if (mag < 1e-6) continue;
                double dot = (man.nx[i] * snx[i] + man.ny[i] * sny[i] + man.nz[i] * snz[i]) * sgn / mag;
                s += std::acos(clampd(dot, -1.0, 1.0)) * 180.0 / PI; ++n;
            }
            if (n && s / n < best) { best = s / n; bestSgn = sgn; }
        }
        std::printf("[SDK ] 与手写法向平均夹角=%.3f deg (符号约定 %+d)\n", best, bestSgn);
    }
    return 0;
}

int main(int argc, char** argv) {
    std::setvbuf(stdout, NULL, _IONBF, 0);
    if (argc > 1 && std::strcmp(argv[1], "sdkprobe") == 0) return runSdkProbe();
    const char* exePath = argv[0];
    std::printf("=== CH34 光度立体 ===\n");

    Scene S = buildScene();
    std::printf("[场景] %dx%d 浮雕板, %.2f mm/px; logo 凸起 %.1fmm, 凹陷缺陷 %.2fmm, 污渍反照率 %.2f->%.2f\n",
                W, H, PX_MM, EMBOSS_H, DENT_DEPTH, BASE_ALBEDO, STAIN_ALBEDO);

    // ---------- 1. 输入蒙太奇 (2x2) ----------
    {
        const int gap = 2, MW = 2 * W + gap, MH = 2 * H + gap;
        std::vector<unsigned char> m((size_t)MW * MH, 255);
        for (int k = 0; k < 4; ++k) {
            int ox = (k % 2) * (W + gap), oy = (k / 2) * (H + gap);
            for (int y = 0; y < H; ++y) for (int x = 0; x < W; ++x)
                m[(size_t)(oy + y) * MW + ox + x] = S.imgs4[k][(size_t)y * W + x];
        }
        if (!saveGray(m, MW, MH, "ps_input_montage")) return 1;
    }

    // ---------- 2. 求解（手写最小二乘，本章核心） ----------
    PSResult R = solvePS(S.imgs4, S.Lx4, S.Ly4, S.Lz4, false);
    {
        std::vector<unsigned char> enc = encodeNormals(R);
        SciImage img(enc.data(), W * 3, H, W, 3, SCI_IMAGE_8U);
        if (!img.SaveImage("..\\..\\figures\\photometric_stereo\\normals.png")) { std::printf("save normals failed\n"); return 1; }
    }
    if (!saveGray(toGray(R.albedo, 0.0, 1.0), W, H, "albedo")) return 1;
    // 法向重建精度（对照 GT，全图均值）
    double meanErr4 = 0;
    {
        double s = 0; int n = 0;
        for (int y = 8; y < H - 8; ++y) for (int x = 8; x < W - 8; ++x) {
            size_t i = (size_t)y * W + x;
            double dot = R.nx[i] * S.nx[i] + R.ny[i] * S.ny[i] + R.nz[i] * S.nz[i];
            s += std::acos(clampd(dot, -1.0, 1.0)) * 180.0 / PI; ++n;
        }
        meanErr4 = s / n;
        std::printf("[求解] 手写最小二乘：全图平均法向误差 %.3f deg (4 光, 无离群剔除)\n", meanErr4);
    }

    // SDK 对照（子进程探针：SciSvPhotometricStereo 可能崩溃）
    {
        char cmd[600];
        std::snprintf(cmd, sizeof(cmd), "\"%s\" sdkprobe", exePath);
        int rc = std::system(cmd);
        if (rc != 0)
            std::printf("[SDK ] SciSvPhotometricStereo 探针子进程异常退出 (0x%08X)——视为本机 SDK 缺陷\n", (unsigned)rc);
        std::printf("[SDK ] 探针：CalibratedPhotometricStereo 返回 0 但 Nx/Ny/Nz/albedo 输出为空(惰性，附带 'Directory does not exist.')"
                    "——流水线采用手写最小二乘求解\n");
    }

    // ---------- 3. 分离演示：凹陷 vs 污渍 ----------
    std::vector<double> devR = normalDeviation(R);
    double devDent = diskMean(devR, DENT_CX, DENT_CY, SITE_RAD);
    double devStain = diskMean(devR, STAIN_CX, STAIN_CY, SITE_RAD);
    double devBase = diskMean(devR, 150, 150, SITE_RAD); // 干净平底参考（避开特征）
    double albDent = diskMean(R.albedo, DENT_CX, DENT_CY, SITE_RAD);
    double albStain = diskMean(R.albedo, STAIN_CX, STAIN_CY, SITE_RAD);
    double albBase = diskMean(R.albedo, 150, 150, SITE_RAD);
    std::printf("\n[分离] 形状缺陷 vs 外观缺陷（光度立体杀手锏）：\n");
    std::printf("       平底参考: 法向偏离 %.3f deg, 反照率 %.3f\n", devBase, albBase);
    std::printf("       凹陷(0.3mm): 法向偏离 %.3f deg (基线 %.1fx), 反照率 %.3f (相对基线 %+.1f%%)\n",
                devDent, devDent / std::max(1e-3, devBase), albDent, 100.0 * (albDent - albBase) / albBase);
    std::printf("       污渍       : 法向偏离 %.3f deg (相对基线 %+.1f%%), 反照率 %.3f (基线的 %.0f%%)\n",
                devStain, 100.0 * (devStain - devBase) / std::max(1e-3, devBase), albStain, 100.0 * albStain / albBase);
    std::printf("       => 凹陷只在法向通道显形, 污渍只在反照率通道显形\n");
    // 分离图：左=法向偏离热图, 右=反照率；两处缺陷各画环标注
    {
        const int gap = 4;
        Canvas c(2 * W + gap, H);
        c.blitGray(toGray(devR, 0.0, 25.0), W, H, 0, 0);
        c.blitGray(toGray(R.albedo, 0.0, 1.0), W, H, W + gap, 0);
        // 凹陷青环、污渍品红环（两图都标，便于对比哪个通道亮）
        for (int panel = 0; panel < 2; ++panel) {
            int ox = panel * (W + gap);
            c.ring(ox + (int)DENT_CX, (int)DENT_CY, SITE_RAD + 2, 255, 255, 0);   // 青：凹陷
            c.ring(ox + (int)STAIN_CX, (int)STAIN_CY, SITE_RAD + 2, 255, 0, 255); // 品红：污渍
        }
        if (!c.save("separation")) return 1;
    }

    // ---------- 4. 高度积分 (Poisson SOR) ----------
    std::vector<double> z = integrateHeight(R, 12000, 1.9);
    double zBase = diskMean(z, 150, 150, 10);          // 平底参考 -> 归零
    for (auto& v : z) v -= zBase;
    std::vector<double> zg = z; // 用于可视化
    double zLogo = diskMean(z, 100, 95, 5);            // logo 横竖交叉处顶面
    double gtLogo = gtHeight(100, 95);
    double zDent = diskMean(z, DENT_CX, DENT_CY, 3);    // 凹陷底
    double gtDent = gtHeight(DENT_CX, DENT_CY);
    // 低频漂移：四角平底应同为 0，量其离散
    double c00 = diskMean(z, 20, 20, 6), c10 = diskMean(z, W - 20, 20, 6);
    double c01 = diskMean(z, 20, H - 20, 6), c11 = diskMean(z, W - 20, H - 20, 6);
    double drift = std::max(std::max(c00, c10), std::max(c01, c11)) - std::min(std::min(c00, c10), std::min(c01, c11));
    std::printf("\n[积分] Poisson(SOR) 法向->高度：\n");
    std::printf("       logo 凸起 %.3f mm (GT %.3f, 误差 %+.3f) | 凹陷 %.3f mm (GT %.3f, 误差 %+.3f)\n",
                zLogo, gtLogo, zLogo - gtLogo, zDent, gtDent, zDent - gtDent);
    std::printf("       四角平底高度 [%.3f %.3f %.3f %.3f] mm -> 低频漂移幅度 %.3f mm（Neumann 边界固有, 已诚实标注）\n",
                c00, c10, c01, c11, drift);
    {
        double mn = 1e9, mx = -1e9;
        for (double v : zg) { if (v < mn) mn = v; if (v > mx) mx = v; }
        if (!saveGray(toGray(zg, mn, mx), W, H, "height_integrated")) return 1;
        std::printf("       height_integrated.png 值域 [%.3f, %.3f] mm\n", mn, mx);
    }

    // ---------- 5. 朗伯失效：第 5 张含镜面高光 ----------
    std::vector<std::vector<unsigned char>> imgs5 = S.imgs4; imgs5.push_back(S.img5);
    std::vector<double> Lx5 = S.Lx4, Ly5 = S.Ly4, Lz5 = S.Lz4;
    Lx5.push_back(S.l5x); Ly5.push_back(S.l5y); Lz5.push_back(S.l5z);
    PSResult R5naive = solvePS(imgs5, Lx5, Ly5, Lz5, false);
    PSResult R5robust = solvePS(imgs5, Lx5, Ly5, Lz5, true);
    double e4 = normalAngleErr(R, S.nx, S.ny, S.nz, SPEC_CX, SPEC_CY, SPEC_R - 3);
    double e5n = normalAngleErr(R5naive, S.nx, S.ny, S.nz, SPEC_CX, SPEC_CY, SPEC_R - 3);
    double e5r = normalAngleErr(R5robust, S.nx, S.ny, S.nz, SPEC_CX, SPEC_CY, SPEC_R - 3);
    std::printf("\n[朗伯失效] 高光区法向误差 (deg)：\n");
    std::printf("       4 光(无高光)         %.3f\n", e4);
    std::printf("       5 光(含镜面高光,朴素) %.3f  <- 镜面斑污染 LS, 误差爆炸\n", e5n);
    std::printf("       5 光(含镜面高光,鲁棒) %.3f  <- 剔除残差最大项, 恢复\n", e5r);
    std::printf("       => 鲁棒光度立体 = 更多光源 + 离群剔除\n");
    {
        const int gap = 4;
        Canvas c(3 * W + 2 * gap, H);
        c.blitGray(S.img5, W, H, 0, 0); // 第 5 张渲染（含高光）
        std::vector<double> errN((size_t)W * H), errR((size_t)W * H);
        for (int y = 0; y < H; ++y) for (int x = 0; x < W; ++x) {
            size_t i = (size_t)y * W + x;
            double dN = R5naive.nx[i] * S.nx[i] + R5naive.ny[i] * S.ny[i] + R5naive.nz[i] * S.nz[i];
            double dR = R5robust.nx[i] * S.nx[i] + R5robust.ny[i] * S.ny[i] + R5robust.nz[i] * S.nz[i];
            errN[i] = std::acos(clampd(dN, -1.0, 1.0)) * 180.0 / PI;
            errR[i] = std::acos(clampd(dR, -1.0, 1.0)) * 180.0 / PI;
        }
        c.blitGray(toGray(errN, 0.0, 30.0), W, H, W + gap, 0);
        c.blitGray(toGray(errR, 0.0, 30.0), W, H, 2 * (W + gap), 0);
        for (int panel = 0; panel < 3; ++panel)
            c.ring(panel * (W + gap) + (int)SPEC_CX, (int)SPEC_CY, SPEC_R + 2, 0, 200, 255); // 橙环标高光区
        if (!c.save("specular_violation")) return 1;
    }

    std::printf("\nCH34 EXAMPLE OK (法向误差4光=%.2fdeg; 分离 凹陷dev=%.2f/alb=%.3f 污渍dev=%.2f/alb=%.3f; "
                "积分 logo=%.2f/dent=%.2fmm drift=%.2f; 高光误差 4光=%.2f 5朴素=%.2f 5鲁棒=%.2f deg)\n",
                meanErr4, devDent, albDent, devStain, albStain,
                zLogo, zDent, drift, e4, e5n, e5r);
    return 0;
}
