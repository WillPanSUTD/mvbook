#pragma warning(disable : 4828) // SDK 头文件为 GBK 编码，屏蔽 /utf-8 下的字符集警告
#include "SciData.h"
#include "Sci3DData.h"
#ifndef DLL_EXPORTS
#define DLL_EXPORTS // 取 dllimport 路径（与 ch33 激光示例一致）
#endif
#include "SciSv3DPointsMatching.h"
#include "SciSv3DSurfaceMatch.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <vector>

// ============================================================
// 第 40 章 3D 匹配：在含杂波/遮挡的场景点云中找已知模型的 6 自由度位姿
//   模型：非对称 L 形支架（长短臂 + 顶部凸台），~5000 表面点
//   场景：地面 + 2 个已知位姿实例（其一被遮挡）+ 干扰物 + 噪声 σ=0.1mm
//   流程：去地面(RANSAC) → 欧氏聚类 → 每簇 PCA 主轴粗匹配 → ICP 精配准
//   教学点：粗匹配给出几度/几毫米初值，ICP 收敛到亚噪声；遮挡实例覆盖分低
//   SDK 对照（子进程探针）：SciSv3DPointsMatching(ICP/PCA) 与 SciSv3DSurfaceMatch
// 几何单位：毫米(mm)。位姿定义：scene = R * model_local + t （model→scene）
// ============================================================

static const double NOISE_SIGMA = 0.1; // 场景点云噪声标准差 mm
static const double DEG = SCI_PI / 180.0;

// ---------------- 基础三维数学（double） ----------------
struct V3 { double x, y, z; };
static V3 vsub(V3 a, V3 b) { return { a.x - b.x, a.y - b.y, a.z - b.z }; }
static double vdot(V3 a, V3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static V3 vcross(V3 a, V3 b) { return { a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x }; }
static double vnorm(V3 a) { return std::sqrt(vdot(a, a)); }

// 3x3 行主序
static void matMul(const double A[9], const double B[9], double C[9]) {
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            C[i * 3 + j] = A[i * 3] * B[j] + A[i * 3 + 1] * B[3 + j] + A[i * 3 + 2] * B[6 + j];
}
static void matT(const double A[9], double T[9]) {
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) T[i * 3 + j] = A[j * 3 + i];
}
static V3 matVec(const double A[9], V3 v) {
    return { A[0] * v.x + A[1] * v.y + A[2] * v.z,
             A[3] * v.x + A[4] * v.y + A[5] * v.z,
             A[6] * v.x + A[7] * v.y + A[8] * v.z };
}
static double det3(const double A[9]) {
    return A[0] * (A[4] * A[8] - A[5] * A[7]) - A[1] * (A[3] * A[8] - A[5] * A[6]) + A[2] * (A[3] * A[7] - A[4] * A[6]);
}
static V3 applyRt(const double R[9], const double t[3], V3 p) {
    V3 r = matVec(R, p); return { r.x + t[0], r.y + t[1], r.z + t[2] };
}

// 对称 3x3 的 Jacobi 特征分解：特征值 w[3]、特征向量为 V 的各列（V 行主序）
static void jacobiEig(const double A0[9], double w[3], double V[9]) {
    double a[9]; for (int i = 0; i < 9; ++i) a[i] = A0[i];
    for (int i = 0; i < 9; ++i) V[i] = (i % 4 == 0) ? 1.0 : 0.0; // 单位阵
    for (int sweep = 0; sweep < 60; ++sweep) {
        // 找最大非对角元
        int p = 0, q = 1; double mx = std::fabs(a[1]);
        if (std::fabs(a[2]) > mx) { mx = std::fabs(a[2]); p = 0; q = 2; }
        if (std::fabs(a[5]) > mx) { mx = std::fabs(a[5]); p = 1; q = 2; }
        if (mx < 1e-14) break;
        double app = a[p * 3 + p], aqq = a[q * 3 + q], apq = a[p * 3 + q];
        double phi = 0.5 * std::atan2(2 * apq, aqq - app);
        double c = std::cos(phi), s = std::sin(phi);
        double b[9]; for (int i = 0; i < 9; ++i) b[i] = a[i];
        for (int k = 0; k < 3; ++k) {
            b[p * 3 + k] = c * a[p * 3 + k] - s * a[q * 3 + k];
            b[q * 3 + k] = s * a[p * 3 + k] + c * a[q * 3 + k];
        }
        for (int i = 0; i < 9; ++i) a[i] = b[i];
        for (int i = 0; i < 9; ++i) b[i] = a[i];
        for (int k = 0; k < 3; ++k) {
            b[k * 3 + p] = c * a[k * 3 + p] - s * a[k * 3 + q];
            b[k * 3 + q] = s * a[k * 3 + p] + c * a[k * 3 + q];
        }
        for (int i = 0; i < 9; ++i) a[i] = b[i];
        double g[9]; for (int i = 0; i < 9; ++i) g[i] = V[i];
        for (int k = 0; k < 3; ++k) {
            g[k * 3 + p] = c * V[k * 3 + p] - s * V[k * 3 + q];
            g[k * 3 + q] = s * V[k * 3 + p] + c * V[k * 3 + q];
        }
        for (int i = 0; i < 9; ++i) V[i] = g[i];
    }
    w[0] = a[0]; w[1] = a[4]; w[2] = a[8];
}

// 主成分：对点集求质心 c、协方差特征向量（列按特征值降序），并强制右手系(det=+1)
static void pca(const std::vector<V3>& P, V3& c, double Vsorted[9]) {
    c = { 0, 0, 0 };
    for (auto& p : P) { c.x += p.x; c.y += p.y; c.z += p.z; }
    double n = (double)P.size(); c.x /= n; c.y /= n; c.z /= n;
    double cov[9] = { 0,0,0,0,0,0,0,0,0 };
    for (auto& p : P) {
        V3 d = vsub(p, c);
        double v[3] = { d.x, d.y, d.z };
        for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) cov[i * 3 + j] += v[i] * v[j];
    }
    for (int i = 0; i < 9; ++i) cov[i] /= n;
    double w[3], V[9]; jacobiEig(cov, w, V);
    int ord[3] = { 0,1,2 };
    std::sort(ord, ord + 3, [&](int a, int b) { return w[a] > w[b]; }); // 降序
    for (int j = 0; j < 3; ++j) for (int i = 0; i < 3; ++i) Vsorted[i * 3 + j] = V[i * 3 + ord[j]];
    if (det3(Vsorted) < 0) for (int i = 0; i < 3; ++i) Vsorted[i * 3 + 2] = -Vsorted[i * 3 + 2];
}

// Kabsch：求把 src 刚体对齐到 dst 的 R,t（src->dst），用 C^T C 的特征分解实现 3x3 SVD
static void kabsch(const std::vector<V3>& src, const std::vector<V3>& dst, double R[9], double t[3]) {
    int n = (int)src.size();
    V3 sc = { 0,0,0 }, dc = { 0,0,0 };
    for (int i = 0; i < n; ++i) { sc.x += src[i].x; sc.y += src[i].y; sc.z += src[i].z; dc.x += dst[i].x; dc.y += dst[i].y; dc.z += dst[i].z; }
    sc.x /= n; sc.y /= n; sc.z /= n; dc.x /= n; dc.y /= n; dc.z /= n;
    double C[9] = { 0,0,0,0,0,0,0,0,0 }; // C = sum (dst-dc)(src-sc)^T
    for (int i = 0; i < n; ++i) {
        V3 d = vsub(dst[i], dc), s = vsub(src[i], sc);
        double dv[3] = { d.x,d.y,d.z }, sv[3] = { s.x,s.y,s.z };
        for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) C[a * 3 + b] += dv[a] * sv[b];
    }
    double Ct[9], CtC[9]; matT(C, Ct); matMul(Ct, C, CtC);
    double s2[3], Vmat[9]; jacobiEig(CtC, s2, Vmat); // 列 = V 的特征向量
    double sigma[3]; for (int i = 0; i < 3; ++i) sigma[i] = std::sqrt(std::max(0.0, s2[i]));
    // U 列 = C * v_i / sigma_i
    double U[9];
    for (int j = 0; j < 3; ++j) {
        V3 v = { Vmat[j], Vmat[3 + j], Vmat[6 + j] };
        V3 u = matVec(C, v);
        double sg = sigma[j] > 1e-9 ? sigma[j] : 1e-9;
        U[j] = u.x / sg; U[3 + j] = u.y / sg; U[6 + j] = u.z / sg;
    }
    double Vt[9]; matT(Vmat, Vt); matMul(U, Vt, R); // R = U V^T
    if (det3(R) < 0) { // 反射校正：翻转最小奇异值对应的 U 列
        int k = 0; double mn = sigma[0];
        for (int i = 1; i < 3; ++i) if (sigma[i] < mn) { mn = sigma[i]; k = i; }
        U[k] = -U[k]; U[3 + k] = -U[3 + k]; U[6 + k] = -U[6 + k];
        matMul(U, Vt, R);
    }
    V3 Rsc = matVec(R, sc);
    t[0] = dc.x - Rsc.x; t[1] = dc.y - Rsc.y; t[2] = dc.z - Rsc.z;
}

// 暴力最近邻
static int nearest(const std::vector<V3>& cloud, V3 q, double& dist2) {
    int best = -1; double bd = 1e30;
    for (int i = 0; i < (int)cloud.size(); ++i) {
        V3 d = vsub(cloud[i], q); double dd = vdot(d, d);
        if (dd < bd) { bd = dd; best = i; }
    }
    dist2 = bd; return best;
}

// 以位姿 (R,t) 评估 modelDown 在 cluster 上的 RMS 内点距离与覆盖率(<tight)
static double evalPose(const std::vector<V3>& model, const double R[9], const double t[3],
                       const std::vector<V3>& cluster, double maxDist, double tight, double& coverage) {
    double s2 = 0; int nin = 0, ncov = 0;
    for (auto& m : model) {
        V3 mt = applyRt(R, t, m); double d2; nearest(cluster, mt, d2);
        double d = std::sqrt(d2);
        if (d < maxDist) { s2 += d2; ++nin; }
        if (d < tight) ++ncov;
    }
    coverage = 100.0 * ncov / (double)model.size();
    return nin > 0 ? std::sqrt(s2 / nin) : 1e9;
}

// ICP：以 (R,t) 为初值把 model 对齐到 cluster；maxDist 从 d0 线性收紧到 d1
// hist 非空时记录每次迭代当前位姿的内点 RMS（收敛轨迹）
static double icp(const std::vector<V3>& model, const std::vector<V3>& cluster,
                  double R[9], double t[3], int iters, double d0, double d1, std::vector<double>* hist = nullptr) {
    std::vector<V3> ms, ds; ms.reserve(model.size()); ds.reserve(model.size());
    double rms = 1e9;
    for (int it = 0; it < iters; ++it) {
        double maxDist = d0 + (d1 - d0) * it / std::max(1, iters - 1);
        ms.clear(); ds.clear(); double s2 = 0;
        for (auto& m : model) {
            V3 mt = applyRt(R, t, m); double d2; int j = nearest(cluster, mt, d2);
            if (std::sqrt(d2) < maxDist) { ms.push_back(m); ds.push_back(cluster[j]); s2 += d2; }
        }
        if (ms.size() < 10) break;
        rms = std::sqrt(s2 / ms.size());
        if (hist) hist->push_back(rms);
        kabsch(ms, ds, R, t); // 用原始 model 坐标拟合 → 绝对位姿
    }
    return rms;
}

// ---------------- 模型几何：非对称 L 形支架 ----------------
static void addBoxFaces(std::vector<V3>& P, V3 mn, V3 mx, double s, bool faces[6]) {
    auto rng = [&](double a, double b) { std::vector<double> v; for (double x = a; x <= b + 1e-6; x += s) v.push_back(x); return v; };
    auto X = rng(mn.x, mx.x), Y = rng(mn.y, mx.y), Z = rng(mn.z, mx.z);
    if (faces[0]) for (double y : Y) for (double z : Z) P.push_back({ mn.x, y, z }); // -x
    if (faces[1]) for (double y : Y) for (double z : Z) P.push_back({ mx.x, y, z }); // +x
    if (faces[2]) for (double x : X) for (double z : Z) P.push_back({ x, mn.y, z }); // -y
    if (faces[3]) for (double x : X) for (double z : Z) P.push_back({ x, mx.y, z }); // +y
    if (faces[4]) for (double x : X) for (double y : Y) P.push_back({ x, y, mn.z }); // -z
    if (faces[5]) for (double x : X) for (double y : Y) P.push_back({ x, y, mx.z }); // +z
}
static std::vector<V3> sampleModel() {
    std::vector<V3> P; const double s = 1.0;
    bool all[6] = { 1,1,1,1,1,1 };
    bool noBottom[6] = { 1,1,1,1,0,1 };
    addBoxFaces(P, { 0,0,0 }, { 50,15,10 }, s, all);      // 长臂
    addBoxFaces(P, { 0,15,0 }, { 15,40,10 }, s, all);     // 短臂（沿 +y，避免与长臂体积重叠）
    addBoxFaces(P, { 32,2,10 }, { 46,13,16 }, s, noBottom); // 长臂顶凸台（破坏对称）
    return P;
}

// ---------------- 旋转构造 ----------------
static void rotZ(double a, double R[9]) { double c = std::cos(a), s = std::sin(a); double M[9] = { c,-s,0, s,c,0, 0,0,1 }; std::memcpy(R, M, sizeof M); }
static void rotX(double a, double R[9]) { double c = std::cos(a), s = std::sin(a); double M[9] = { 1,0,0, 0,c,-s, 0,s,c }; std::memcpy(R, M, sizeof M); }
static void rotY(double a, double R[9]) { double c = std::cos(a), s = std::sin(a); double M[9] = { c,0,s, 0,1,0, -s,0,c }; std::memcpy(R, M, sizeof M); }

struct Inst { double R[9], t[3]; bool occluded; };

// ---------------- 场景合成 ----------------
// label: 0=地面 1=实例1 2=实例2 3=干扰物
static std::vector<V3> buildScene(const std::vector<V3>& model, std::vector<Inst>& gts, std::vector<int>& label) {
    std::vector<V3> S; std::mt19937 rng(40); std::normal_distribution<double> nz(0.0, NOISE_SIGMA);
    auto noisy = [&](V3 p) { return V3{ p.x + nz(rng), p.y + nz(rng), p.z + nz(rng) }; };
    // 地面 x[-25,195] y[-25,175] z=0
    for (double x = -25; x <= 195; x += 3.0)
        for (double y = -25; y <= 175; y += 3.0) { S.push_back(noisy({ x,y,0 })); label.push_back(0); }
    // 实例1（干净）
    Inst i1; double rz[9], rx[9]; rotZ(35 * DEG, rz); rotX(8 * DEG, rx); matMul(rz, rx, i1.R);
    i1.t[0] = 45; i1.t[1] = 40; i1.t[2] = 2; i1.occluded = false; gts.push_back(i1);
    for (auto& p : model) { S.push_back(noisy(applyRt(i1.R, i1.t, p))); label.push_back(1); }
    // 实例2（遮挡：去掉 local x>28 的点，约 1/3）
    Inst i2; double rz2[9], ry2[9]; rotZ(-50 * DEG, rz2); rotY(12 * DEG, ry2); matMul(rz2, ry2, i2.R);
    i2.t[0] = 120; i2.t[1] = 100; i2.t[2] = 2; i2.occluded = true; gts.push_back(i2);
    for (auto& p : model) { if (p.x > 28.0) continue; S.push_back(noisy(applyRt(i2.R, i2.t, p))); label.push_back(2); }
    // 干扰物：圆柱（半径12 高25），主轴竖直，置于 (130,35)
    for (double th = 0; th < 360; th += 4.0)
        for (double z = 0; z <= 25; z += 1.5) { double a = th * DEG; S.push_back(noisy({ 130 + 12 * std::cos(a), 35 + 12 * std::sin(a), z })); label.push_back(3); }
    for (double r = 0; r <= 12; r += 1.5) for (double th = 0; th < 360; th += 8.0) { double a = th * DEG; S.push_back(noisy({ 130 + r * std::cos(a), 35 + r * std::sin(a), 25 })); label.push_back(3); }
    return S;
}

// ---------------- RANSAC 平面分割（去地面） ----------------
static std::vector<char> ransacPlane(const std::vector<V3>& P, double tol) {
    std::mt19937 rng(7); std::uniform_int_distribution<int> pick(0, (int)P.size() - 1);
    int bestCnt = 0; double bestN[3] = { 0,0,1 }, bestD = 0;
    for (int trial = 0; trial < 200; ++trial) {
        int i = pick(rng), j = pick(rng), k = pick(rng);
        if (i == j || j == k || i == k) continue;
        V3 n = vcross(vsub(P[j], P[i]), vsub(P[k], P[i]));
        double nn = vnorm(n); if (nn < 1e-6) continue;
        n.x /= nn; n.y /= nn; n.z /= nn; double d = -vdot(n, P[i]);
        int cnt = 0;
        for (auto& p : P) if (std::fabs(n.x * p.x + n.y * p.y + n.z * p.z + d) < tol) ++cnt;
        if (cnt > bestCnt) { bestCnt = cnt; bestN[0] = n.x; bestN[1] = n.y; bestN[2] = n.z; bestD = d; }
    }
    std::vector<char> inlier(P.size(), 0);
    for (int i = 0; i < (int)P.size(); ++i)
        if (std::fabs(bestN[0] * P[i].x + bestN[1] * P[i].y + bestN[2] * P[i].z + bestD) < tol) inlier[i] = 1;
    return inlier;
}

// ---------------- 欧氏聚类（网格 + 并查集） ----------------
struct UF { std::vector<int> p; UF(int n) : p(n) { for (int i = 0; i < n; ++i) p[i] = i; }
    int f(int x) { while (p[x] != x) { p[x] = p[p[x]]; x = p[x]; } return x; }
    void u(int a, int b) { p[f(a)] = f(b); } };
static std::vector<std::vector<int>> cluster(const std::vector<V3>& P, double tol, int minSize) {
    int n = (int)P.size(); UF uf(n);
    double inv = 1.0 / tol;
    std::vector<long long> key(n);
    auto enc = [](int a, int b, int c) { return ((long long)(a + 100000)) * 1000000LL + (b + 100000) * 1000LL + (c + 500); };
    std::vector<std::pair<long long, int>> cells(n);
    for (int i = 0; i < n; ++i) { int a = (int)std::floor(P[i].x * inv), b = (int)std::floor(P[i].y * inv), c = (int)std::floor(P[i].z * inv); cells[i] = { enc(a,b,c), i }; }
    // 用 map 查邻域
    std::vector<std::pair<long long, int>> sorted = cells;
    std::sort(sorted.begin(), sorted.end());
    auto findCell = [&](long long k, std::vector<int>& out) {
        auto lo = std::lower_bound(sorted.begin(), sorted.end(), std::make_pair(k, -1));
        for (auto it = lo; it != sorted.end() && it->first == k; ++it) out.push_back(it->second);
    };
    double tol2 = tol * tol;
    for (int i = 0; i < n; ++i) {
        int a = (int)std::floor(P[i].x * inv), b = (int)std::floor(P[i].y * inv), c = (int)std::floor(P[i].z * inv);
        for (int da = -1; da <= 1; ++da) for (int db = -1; db <= 1; ++db) for (int dc = -1; dc <= 1; ++dc) {
            std::vector<int> nb; findCell(enc(a + da, b + db, c + dc), nb);
            for (int j : nb) if (j > i) { V3 d = vsub(P[i], P[j]); if (vdot(d, d) < tol2) uf.u(i, j); }
        }
    }
    std::vector<std::vector<int>> groups; std::vector<int> root2g(n, -1);
    for (int i = 0; i < n; ++i) { int r = uf.f(i); if (root2g[r] < 0) { root2g[r] = (int)groups.size(); groups.push_back({}); } groups[root2g[r]].push_back(i); }
    std::vector<std::vector<int>> out;
    for (auto& g : groups) if ((int)g.size() >= minSize) out.push_back(g);
    std::sort(out.begin(), out.end(), [](const std::vector<int>& a, const std::vector<int>& b) { return a.size() > b.size(); });
    return out;
}

// ---------------- 24 个右手系签名置换矩阵 ----------------
static void buildSignedPerms(std::vector<std::array<double, 9>>& out) {
    int perm[6][3] = { {0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0} };
    int permSign[6] = { 1,-1,-1,1,1,-1 };
    for (int pi = 0; pi < 6; ++pi)
        for (int sgn = 0; sgn < 8; ++sgn) {
            double s0 = (sgn & 1) ? -1 : 1, s1 = (sgn & 2) ? -1 : 1, s2 = (sgn & 4) ? -1 : 1;
            if (permSign[pi] * s0 * s1 * s2 < 0) continue; // 仅保留 det=+1
            std::array<double, 9> M = { 0,0,0,0,0,0,0,0,0 };
            double sg[3] = { s0,s1,s2 };
            for (int col = 0; col < 3; ++col) M[perm[pi][col] * 3 + col] = sg[col]; // 列 col 落在行 perm[col]
            out.push_back(M);
        }
}

// 场景解释覆盖率：把 model 变换到场景后，cluster 点中有多少落在模型表面附近(<tight)
// —— 对遮挡不敏感（遮挡只删场景点，剩下的仍落在模型上），用于候选筛选与接受判定
// 注意：NN 目标须用稠密完整模型 modelFull（用稀疏降采样会把距离抬高造成假阴）
static double sceneCov(const std::vector<V3>& modelFull, const double R[9], const double t[3],
                       const std::vector<V3>& cluDown, double tight, double& rms) {
    std::vector<V3> mt; mt.reserve(modelFull.size());
    for (auto& m : modelFull) mt.push_back(applyRt(R, t, m));
    int ncov = 0; double s2 = 0; int nin = 0;
    for (auto& s : cluDown) {
        double d2; nearest(mt, s, d2); double d = std::sqrt(d2);
        if (d < tight) { ++ncov; s2 += d2; ++nin; }
    }
    rms = nin > 0 ? std::sqrt(s2 / nin) : 1e9;
    return 100.0 * ncov / (double)cluDown.size();
}

// ---------------- 簇匹配（PCA 粗匹配 + ICP 精配准） ----------------
struct Match {
    bool ok; double R[9], t[3], Rc[9], tc[3];
    double score, sceneScore, resid, residCoarse; V3 centroid;
};
static Match matchCluster(const std::vector<V3>& model, const std::vector<V3>& modelScreen,
                          const std::vector<V3>& modelDown, const std::vector<V3>& clu) {
    Match best; best.ok = false; best.resid = 1e9; best.score = 0;
    V3 cm, cs; double Vm[9], Vs[9];
    pca(model, cm, Vm); pca(clu, cs, Vs);
    best.centroid = cs;
    // 簇降采样（用于场景覆盖率评估）
    std::vector<V3> cluDown; for (size_t i = 0; i < clu.size(); i += 3) cluDown.push_back(clu[i]);
    static std::vector<std::array<double, 9>> perms; if (perms.empty()) buildSignedPerms(perms);
    double VmT[9]; matT(Vm, VmT);
    // 24 个 PCA 候选（主轴符号/置换歧义）：各做宽捕获半径快速 ICP，按场景解释覆盖率挑最优基底
    // —— 上报的"粗位姿"为该胜出候选的原始 PCA 位姿；遮挡使主轴严重偏置时其本身可能很差，
    //    正体现"ICP 需良好初值/需配合候选搜索"——单纯 PCA 或单纯 ICP 都不足
    double bestSC = -1; double bestRc[9], bestTc[3];
    for (auto& P : perms) {
        double VsP[9], Rc[9]; matMul(Vs, P.data(), VsP); matMul(VsP, VmT, Rc);
        V3 Rcm = matVec(Rc, cm); double tc[3] = { cs.x - Rcm.x, cs.y - Rcm.y, cs.z - Rcm.z };
        double Rt[9]; std::memcpy(Rt, Rc, sizeof Rt); double tt[3]; std::memcpy(tt, tc, sizeof tt);
        icp(modelScreen, clu, Rt, tt, 25, 14.0, 2.5); // 宽捕获半径快速筛选 ICP
        double rms; double sc = sceneCov(model, Rt, tt, cluDown, 0.6, rms);
        if (sc > bestSC) { bestSC = sc; std::memcpy(bestRc, Rc, sizeof Rc); std::memcpy(bestTc, tc, sizeof tc); }
    }
    // 记录粗位姿（最优 PCA 候选，ICP 前）及其残差
    std::memcpy(best.Rc, bestRc, sizeof bestRc); std::memcpy(best.tc, bestTc, sizeof bestTc);
    double cov0; best.residCoarse = evalPose(modelDown, best.Rc, best.tc, clu, 8.0, 0.5, cov0);
    // 以最优候选做完整 ICP 精配准
    double R[9]; std::memcpy(R, bestRc, sizeof R); double t[3]; std::memcpy(t, bestTc, sizeof t);
    best.resid = icp(modelDown, clu, R, t, 60, 10.0, 0.8);
    std::memcpy(best.R, R, sizeof R); std::memcpy(best.t, t, sizeof t);
    double cov; evalPose(modelDown, best.R, best.t, clu, 1.0, 0.5, cov); best.score = cov; // 模型覆盖率(遮挡指标)
    double rmsS; best.sceneScore = sceneCov(model, best.R, best.t, cluDown, 0.5, rmsS); // 场景解释覆盖率
    best.ok = (best.sceneScore > 60.0 && best.resid < 1.5);
    return best;
}

// ---------------- 渲染（正交俯视 + 高度伪彩 z-buffer） ----------------
static void jet(double t, int& r, int& g, int& b) {
    if (t < 0) t = 0; if (t > 1) t = 1; double ft = 4 * t;
    auto cl = [](double v) { return (int)std::min(255.0, std::max(0.0, 255.0 * v)); };
    r = cl(std::min(ft - 1.5, -ft + 4.5)); g = cl(std::min(ft - 0.5, -ft + 3.5)); b = cl(std::min(ft + 0.5, -ft + 2.5));
}
struct Renderer {
    int W, H; double minx, miny, scale; std::vector<unsigned char> buf; std::vector<double> zb;
    Renderer(double mnx, double mxx, double mny, double mxy, int targetW) {
        minx = mnx; miny = mny; double wmm = mxx - mnx, hmm = mxy - mny;
        scale = (targetW - 20) / wmm; W = targetW; H = (int)((hmm)*scale) + 20;
        buf.assign((size_t)W * H * 3, 245); zb.assign((size_t)W * H, -1e30);
    }
    void px(double wx, double wy, double z, int r, int g, int b, int rad = 1) {
        int x = (int)(10 + (wx - minx) * scale), y = H - 10 - (int)((wy - miny) * scale);
        for (int dy = -rad; dy <= rad; ++dy) for (int dx = -rad; dx <= rad; ++dx) {
            int xx = x + dx, yy = y + dy; if (xx < 0 || yy < 0 || xx >= W || yy >= H) continue;
            size_t k = (size_t)yy * W + xx; if (z < zb[k]) continue; zb[k] = z;
            unsigned char* p = &buf[k * 3]; p[0] = (unsigned char)b; p[1] = (unsigned char)g; p[2] = (unsigned char)r;
        }
    }
    bool save(const char* name) {
        SciImage img(buf.data(), W * 3, H, W, 3, SCI_IMAGE_8U);
        char path[512]; std::snprintf(path, sizeof(path), "..\\..\\figures\\3d_matching\\%s.png", name);
        if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); return false; }
        return true;
    }
};
static void bounds(const std::vector<V3>& P, double& mnx, double& mxx, double& mny, double& mxy, double& mnz, double& mxz) {
    mnx = mny = mnz = 1e30; mxx = mxy = mxz = -1e30;
    for (auto& p : P) { mnx = std::min(mnx, p.x); mxx = std::max(mxx, p.x); mny = std::min(mny, p.y); mxy = std::max(mxy, p.y); mnz = std::min(mnz, p.z); mxz = std::max(mxz, p.z); }
}
static bool renderHeight(const std::vector<V3>& P, int targetW, const char* name) {
    double mnx, mxx, mny, mxy, mnz, mxz; bounds(P, mnx, mxx, mny, mxy, mnz, mxz);
    Renderer R(mnx, mxx, mny, mxy, targetW);
    for (auto& p : P) { int r, g, b; jet((p.z - mnz) / std::max(1e-6, mxz - mnz), r, g, b); R.px(p.x, p.y, p.z, r, g, b, 1); }
    return R.save(name);
}

// ---------------- 位姿误差 ----------------
static double rotErrDeg(const double Ra[9], const double Rb[9]) {
    double RaT[9]; matT(Ra, RaT); double M[9]; matMul(RaT, Rb, M);
    double tr = M[0] + M[4] + M[8]; double c = (tr - 1) * 0.5; if (c > 1) c = 1; if (c < -1) c = -1;
    return std::acos(c) / DEG;
}
static double transErr(const double ta[3], const double tb[3]) {
    double dx = ta[0] - tb[0], dy = ta[1] - tb[1], dz = ta[2] - tb[2]; return std::sqrt(dx * dx + dy * dy + dz * dz);
}

// ============================================================
//  SDK 探针（子进程）：A. SciSv3DPointsMatching  B. SciSv3DSurfaceMatch
// ============================================================
static SciPointCloud makeCloud(const std::vector<V3>& P, std::vector<float>& store) {
    store.resize(P.size() * 3);
    for (size_t i = 0; i < P.size(); ++i) { store[i * 3] = (float)P[i].x; store[i * 3 + 1] = (float)P[i].y; store[i * 3 + 2] = (float)P[i].z; }
    SciVector3dArray va(store.data(), (int)P.size());
    SciColorArray ca; SciVector3dArray na;
    return SciPointCloud(va, ca, na);
}
static int probePoints() {
    std::setvbuf(stdout, NULL, _IONBF, 0);
    std::vector<V3> model = sampleModel();
    // 场景 = 模型经小旋转(5°z)+平移(3,4,2)，ICP 应能从单位阵收敛
    double R[9]; rotZ(5 * DEG, R); double t[3] = { 3,4,2 };
    std::vector<V3> scene; for (auto& p : model) scene.push_back(applyRt(R, t, p));
    std::vector<float> sm, ss; SciPointCloud mPC = makeCloud(model, sm), sPC = makeCloud(scene, ss);
    SCIMV::SciSv3DPointsMatching pm;
    std::printf("[SDK ] SciSv3DPointsMatching::GetTransformationICP 调用...\n");
    SciMatrix4 init(1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1), dst; double res = -1;
    long rc = pm.GetTransformationICP(mPC, sPC, 20, 8.0, 0, init, &dst, &res);
    std::printf("[SDK ] ICP rc=%ld residual=%.4f 恢复平移=(%.3f,%.3f,%.3f) GT=(3,4,2)\n",
                rc, res, dst.Value(0, 3), dst.Value(1, 3), dst.Value(2, 3));
    // PCA：用 30° 大旋转检验
    double R2[9]; rotZ(30 * DEG, R2); double t2[3] = { 5,6,1 };
    std::vector<V3> scene2; for (auto& p : model) scene2.push_back(applyRt(R2, t2, p));
    std::vector<float> sm2, ss2; SciVector3dArray mv(sm2.data() ? sm2.data() : nullptr, 0);
    { sm2.resize(model.size() * 3); for (size_t i = 0; i < model.size(); ++i) { sm2[i * 3] = (float)model[i].x; sm2[i * 3 + 1] = (float)model[i].y; sm2[i * 3 + 2] = (float)model[i].z; } mv = SciVector3dArray(sm2.data(), (int)model.size()); }
    ss2.resize(scene2.size() * 3); for (size_t i = 0; i < scene2.size(); ++i) { ss2[i * 3] = (float)scene2[i].x; ss2[i * 3 + 1] = (float)scene2[i].y; ss2[i * 3 + 2] = (float)scene2[i].z; }
    SciVector3dArray sv(ss2.data(), (int)scene2.size());
    SciMatrix4 pcaMat; long rc2 = pm.GetTransformationPCA(mv, sv, &pcaMat);
    std::printf("[SDK ] PCA  rc=%ld 恢复平移=(%.3f,%.3f,%.3f) GT=(5,6,1)\n",
                rc2, pcaMat.Value(0, 3), pcaMat.Value(1, 3), pcaMat.Value(2, 3));
    return 0;
}
static SciRangeImage rasterRange(const std::vector<V3>& P, double cell, double resZ, std::vector<unsigned short>& buf, int& W, int& H) {
    double mnx, mxx, mny, mxy, mnz, mxz; bounds(P, mnx, mxx, mny, mxy, mnz, mxz);
    W = (int)((mxx - mnx) / cell) + 1; H = (int)((mxy - mny) / cell) + 1;
    buf.assign((size_t)W * H, 0); double mxv = 1;
    for (auto& p : P) {
        int x = (int)((p.x - mnx) / cell), y = (int)((p.y - mny) / cell); if (x < 0 || y < 0 || x >= W || y >= H) continue;
        unsigned short v = (unsigned short)((p.z - mnz) / resZ + 1.5); size_t k = (size_t)y * W + x;
        if (v > buf[k]) { buf[k] = v; if (v > mxv) mxv = v; }
    }
    return SciRangeImage((void*)buf.data(), W, H, W * (int)sizeof(unsigned short), SCI_DATA_USHORT, 1.0, mxv, resZ, mnz, cell, mnx, cell, mny);
}
static int probeSurface() {
    std::setvbuf(stdout, NULL, _IONBF, 0);
    std::vector<V3> model = sampleModel();
    std::vector<Inst> gts; std::vector<int> lab; std::vector<V3> scene = buildScene(model, gts, lab);
    std::vector<unsigned short> mb, sb; int mw, mh, sw, sh;
    SciRangeImage mRI = rasterRange(model, 0.6, 0.02, mb, mw, mh);
    SciRangeImage sRI = rasterRange(scene, 1.0, 0.02, sb, sw, sh);
    std::printf("[SDK ] 模型距离图 %dx%d, 场景距离图 %dx%d\n", mw, mh, sw, sh);
    SCIMV::SciSv3DSurfaceMatch sm;
    SciROI mask; SciPoint mtl(0, 0), mbr(mw, mh); mask.GenRect1(mtl, mbr);
    SciMatchModel modelId;
    std::printf("[SDK ] CreateSurface3DModel 调用...\n");
    long rc = sm.CreateSurface3DModel(mRI, mask, 2, 40.0, 40, 1, 2000, &modelId);
    std::printf("[SDK ] CreateSurface3DModel rc=%ld\n", rc);
    SciROI roi; SciPoint stl(0, 0), sbr(sw, sh); roi.GenRect1(stl, sbr);
    SciVector3dArray angArr, shiftArr; SciPointArray centerArr; SciMatrixArray matArr; SciFloatArray scoreArr, errArr;
    std::printf("[SDK ] FindSurface3DImageModel 调用...\n");
    long rc2 = sm.FindSurface3DImageModel(sRI, roi, modelId, 40, 5.0, 20.0, 10, 2, 30, 30,
                                          &angArr, &shiftArr, &centerArr, &matArr, &scoreArr, &errArr);
    std::printf("[SDK ] FindSurface3DImageModel rc=%ld 找到 %d 个匹配\n", rc2, scoreArr.Length());
    for (int i = 0; i < scoreArr.Length(); ++i)
        std::printf("[SDK ]   匹配%d 得分=%.2f\n", i, scoreArr[i]);
    return 0;
}

int main(int argc, char** argv) {
    std::setvbuf(stdout, NULL, _IONBF, 0);
    if (argc > 1 && std::strcmp(argv[1], "probe_points") == 0) return probePoints();
    if (argc > 1 && std::strcmp(argv[1], "probe_surface") == 0) return probeSurface();
    const char* exe = argv[0];
    std::printf("=== CH40 3D 匹配（表面匹配 / 点对匹配，6 自由度位姿）===\n");

    // ---------- 1. 模型与场景合成 ----------
    std::vector<V3> model = sampleModel();
    std::printf("[模型] 非对称 L 形支架：长臂50 短臂40 + 顶凸台, 表面点 %d\n", (int)model.size());
    std::vector<Inst> gts; std::vector<int> label; std::vector<V3> scene = buildScene(model, gts, label);
    int n1 = 0, n2 = 0, ng = 0, nd = 0; for (int l : label) { if (l == 0)++ng; else if (l == 1)++n1; else if (l == 2)++n2; else ++nd; }
    std::printf("[场景] 总点 %d = 地面 %d + 实例1 %d + 实例2(遮挡) %d + 干扰物 %d, 噪声 σ=%.2fmm\n",
                (int)scene.size(), ng, n1, n2, nd, NOISE_SIGMA);
    std::printf("[GT  ] 实例1: Rz35°Rx8°, t=(45,40,2)  实例2: Rz-50°Ry12°, t=(120,100,2)[去 local x>28]\n");
    if (!renderHeight(model, 360, "model_3d")) return 1;
    if (!renderHeight(scene, 900, "scene_3d")) return 1;
    std::printf("[图  ] model_3d.png / scene_3d.png（正交俯视, 高度伪彩）\n");

    // ---------- 2. SDK 探针（子进程，3D 模块易崩溃/失效，诚实记录） ----------
    {
        char cmd[700];
        std::snprintf(cmd, sizeof(cmd), "\"%s\" probe_points", exe);
        std::printf("--- SDK 探针 A: SciSv3DPointsMatching (点云 ICP/PCA) ---\n");
        int rc = std::system(cmd);
        if (rc != 0) std::printf("[SDK ] 点云匹配探针异常退出 (0x%08X)——改用下方手写流程\n", (unsigned)rc);
        std::snprintf(cmd, sizeof(cmd), "\"%s\" probe_surface", exe);
        std::printf("--- SDK 探针 B: SciSv3DSurfaceMatch (距离图表面匹配) ---\n");
        rc = std::system(cmd);
        if (rc != 0) std::printf("[SDK ] 表面匹配探针异常退出 (0x%08X)——改用下方手写流程\n", (unsigned)rc);
    }

    // ---------- 3. 手写流程：去地面 → 聚类 ----------
    std::vector<char> ground = ransacPlane(scene, 0.4);
    std::vector<V3> rest; std::vector<int> restLabel; int gRemoved = 0;
    for (int i = 0; i < (int)scene.size(); ++i) { if (ground[i]) { ++gRemoved; continue; } rest.push_back(scene[i]); restLabel.push_back(label[i]); }
    std::printf("[分割] RANSAC 平面去除 %d 点(地面), 剩余 %d 点\n", gRemoved, (int)rest.size());
    std::vector<std::vector<int>> clusters = cluster(rest, 4.0, 200);
    std::printf("[聚类] 欧氏聚类(tol=4mm) 得 %d 个簇:", (int)clusters.size());
    for (auto& c : clusters) std::printf(" %d", (int)c.size()); std::printf("\n");

    // 聚类可视化
    {
        double mnx, mxx, mny, mxy, mnz, mxz; bounds(scene, mnx, mxx, mny, mxy, mnz, mxz);
        Renderer R(mnx, mxx, mny, mxy, 900);
        for (int i = 0; i < (int)scene.size(); ++i) if (ground[i]) R.px(scene[i].x, scene[i].y, -1, 205, 205, 205, 1);
        int pal[6][3] = { {220,50,50},{50,120,220},{40,170,80},{200,140,30},{150,60,200},{30,180,180} };
        for (int ci = 0; ci < (int)clusters.size(); ++ci) { int* c = pal[ci % 6]; for (int idx : clusters[ci]) R.px(rest[idx].x, rest[idx].y, 100, c[0], c[1], c[2], 1); }
        if (!R.save("segmentation")) return 1;
    }

    // 模型降采样（精配准）与筛选用更稀疏集
    std::vector<V3> modelDown, modelScreen;
    for (size_t i = 0; i < model.size(); i += 7) modelDown.push_back(model[i]);
    for (size_t i = 0; i < model.size(); i += 15) modelScreen.push_back(model[i]);

    // ---------- 4. 每簇粗匹配 + ICP 精配准 ----------
    struct Found { Match m; int gt; };
    std::vector<Found> founds;
    for (auto& c : clusters) {
        std::vector<V3> clu; clu.reserve(c.size()); for (int idx : c) clu.push_back(rest[idx]);
        Match m = matchCluster(model, modelScreen, modelDown, clu);
        // 关联到最近 GT 实例（按场景质心）
        int gt = -1; double bd = 1e30; V3 cm; double Vmtmp[9]; pca(model, cm, Vmtmp);
        for (int g = 0; g < (int)gts.size(); ++g) { V3 gc = applyRt(gts[g].R, gts[g].t, cm); double d = vnorm(vsub(gc, m.centroid)); if (d < bd) { bd = d; gt = g; } }
        founds.push_back({ m, m.ok ? gt : -1 });
        if (m.ok) {
            double reC = rotErrDeg(m.Rc, gts[gt].R), teC = transErr(m.tc, gts[gt].t);
            double reF = rotErrDeg(m.R, gts[gt].R), teF = transErr(m.t, gts[gt].t);
            std::printf("[匹配] 簇质心(%.1f,%.1f,%.1f) → 实例%d%s | 场景覆盖%.1f%% 模型覆盖%.1f%% 残差%.3fmm\n",
                        m.centroid.x, m.centroid.y, m.centroid.z, gt + 1, gts[gt].occluded ? "(遮挡)" : "",
                        m.sceneScore, m.score, m.resid);
            std::printf("       粗匹配(PCA): 旋转误差 %.2f° 平移误差 %.2fmm (残差 %.3fmm)\n", reC, teC, m.residCoarse);
            std::printf("       ICP 精配准 : 旋转误差 %.2f° 平移误差 %.2fmm (残差 %.3fmm)\n", reF, teF, m.resid);
            std::printf("       ——两阶段降幅: 旋转 %.2f°→%.2f° (×%.1f), 平移 %.2f→%.2fmm (×%.1f)\n",
                        reC, reF, reC / std::max(1e-3, reF), teC, teF, teC / std::max(1e-3, teF));
        } else {
            std::printf("[匹配] 簇质心(%.1f,%.1f,%.1f) 场景覆盖%.1f%% 残差%.3fmm → 拒绝(非模型/干扰物)\n",
                        m.centroid.x, m.centroid.y, m.centroid.z, m.sceneScore, m.resid);
        }
    }

    // ---------- 5. 遮挡鲁棒性：比较干净 vs 遮挡实例各指标 ----------
    Match* mClean = nullptr; Match* mOcc = nullptr;
    for (auto& f : founds) if (f.gt >= 0) { if (gts[f.gt].occluded) mOcc = &f.m; else mClean = &f.m; }
    if (mClean && mOcc)
        std::printf("[遮挡] 干净 vs 遮挡: 模型覆盖 %.1f%%→%.1f%%, 场景覆盖 %.1f%%→%.1f%%, 残差 %.3f→%.3fmm\n"
                    "       ——遮挡删去约1/3表面: 模型覆盖近乎减半(遮挡判据), 残差略升; 但场景覆盖仍高、定位成功\n"
                    "       故接受判据用'场景解释覆盖率'(对遮挡不敏感), 遮挡程度用'模型覆盖率'度量(需更低阈值)\n",
                    mClean->score, mOcc->score, mClean->sceneScore, mOcc->sceneScore, mClean->resid, mOcc->resid);

    // ---------- 6. 渲染匹配结果 + 粗/精误差条形图 ----------
    {
        double mnx, mxx, mny, mxy, mnz, mxz; bounds(scene, mnx, mxx, mny, mxy, mnz, mxz);
        Renderer R(mnx, mxx, mny, mxy, 900);
        for (auto& p : scene) R.px(p.x, p.y, -1, 210, 210, 210, 1); // 场景灰底
        int ov[2][3] = { {220,40,40},{200,40,200} };
        for (auto& f : founds) if (f.gt >= 0) { int* c = ov[f.gt % 2]; for (auto& m : model) { V3 q = applyRt(f.m.R, f.m.t, m); R.px(q.x, q.y, 50, c[0], c[1], c[2], 1); } }
        if (!R.save("match_result")) return 1;
    }
    {
        // ICP 收敛曲线：从各自粗位姿出发跟踪每次迭代残差（y 取 log10, 0.1~10mm）
        // 横轴=迭代次数, 纵轴=残差; 橙=遮挡实例(从粗位姿 ~4mm 降到 ~0.4mm), 蓝=干净实例(始终~噪声)
        const int N = 60; const double X0 = 60, X1 = 880, Y0 = 360, Y1 = 30; // 像素框
        Renderer R(0, 900, 0, 400, 900); for (auto& b : R.buf) b = 250;
        auto mapx = [&](double it) { return X0 + (X1 - X0) * it / (N - 1); };
        auto mapy = [&](double r) { double l = std::log10(std::max(0.05, std::min(10.0, r))); return Y0 + (Y1 - Y0) * (l + 1.0) / 2.0; }; // log 0.1..10
        // 网格线 0.1 / 1 / 10 mm
        for (double gv = 0.1; gv <= 10.001; gv *= 10) { double y = mapy(gv); for (double x = X0; x <= X1; x += 2) R.px(x, 400 - y, 1, 200, 200, 200, 0); }
        for (double x = X0; x <= X1; x += 1) { R.px(x, 400 - Y0, 1, 120, 120, 120, 0); }
        for (double y = Y1; y <= Y0; y += 1) { R.px(X0, 400 - y, 1, 120, 120, 120, 0); }
        int col[2][3] = { {60,130,220},{230,150,60} }; // 0=干净(蓝) 1=遮挡(橙)
        std::vector<V3> md; for (size_t i = 0; i < model.size(); i += 7) md.push_back(model[i]);
        for (int fi = 0; fi < (int)founds.size(); ++fi) {
            Found& f = founds[fi]; if (f.gt < 0) continue;
            std::vector<V3> clu; for (int idx : clusters[fi]) clu.push_back(rest[idx]);
            std::vector<double> hist; double Rt[9]; std::memcpy(Rt, f.m.Rc, sizeof Rt); double tt[3]; std::memcpy(tt, f.m.tc, sizeof tt);
            icp(md, clu, Rt, tt, N, 10.0, 0.8, &hist);
            int* c = col[gts[f.gt].occluded ? 1 : 0]; double px = -1, py = -1;
            for (int i = 0; i < (int)hist.size(); ++i) {
                double x = mapx(i), y = 400 - mapy(hist[i]);
                if (px >= 0) { for (double a = 0; a <= 1; a += 0.05) R.px(px + (x - px) * a, py + (y - py) * a, 2, c[0], c[1], c[2], 1); }
                R.px(x, y, 2, c[0], c[1], c[2], 1); px = x; py = y;
            }
        }
        if (!R.save("icp_convergence")) return 1;
    }
    std::printf("[图  ] segmentation.png / match_result.png / icp_convergence.png\n");

    int accepted = 0; for (auto& f : founds) if (f.gt >= 0) ++accepted;
    std::printf("CH40 EXAMPLE OK  (accepted=%d/2 instances, clusters=%d)\n", accepted, (int)clusters.size());
    return 0;
}
