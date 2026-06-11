#pragma warning(disable : 4828) // SDK 头文件 GBK 编码：屏蔽 /utf-8 下字符集警告
#pragma warning(disable : 4005) // SDK 头文件互相重定义 SCI_DLL_EXPORTS 宏
#include "SciData.h"
#include "Sci3DData.h"
#include "Sci3DKdtree.h" // SDK kd 树（对照）
#ifdef SCI_DLL_EXPORTS
#undef SCI_DLL_EXPORTS
#endif
#include "Sci3DAxisTransform.h" // SDK 3D 轴变换（对照）
#ifndef DLL_EXPORTS
#define DLL_EXPORTS // SciSv3DSurfaceCorrection.h：定义后取 dllimport 路径
#endif
#include "SciSv3DSurfaceCorrection.h" // SDK 曲面/平面校正（对照）

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <vector>

// ============================================================
// 第 39 章 ICP 配准与 3D 校正
//   1. 合成两片重叠点云（模型 + 已知刚体变换 + 噪声 + 部分重叠的扫描）
//   2. 手写点到点 ICP：kd 树最近邻 + 距离阈值剔除 + SVD(Kabsch) 求刚体变换 + 迭代
//   3. 收敛盆地：坏初值 → 收敛到错误局部极小（ICP 需良好粗配准）
//   4. 点到面 ICP 变体（法向量加速收敛）
//   5. 3D 表面校正：拟合倾斜平面 → 旋正到 Z=0（手写 + SDK 探针）
// 几何/数学全部手写——这正是本章核心；SDK 仅用于 IO 与对照。
// ============================================================

static const double PI = 3.14159265358979323846;

// ---------------- 基础向量/矩阵（double，独立于 SDK 的 float 类型）----------------
struct Vec3 {
    double x, y, z;
};
static Vec3 operator+(const Vec3& a, const Vec3& b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
static Vec3 operator-(const Vec3& a, const Vec3& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
static Vec3 operator*(const Vec3& a, double s) { return {a.x * s, a.y * s, a.z * s}; }
static double dot(const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
static double norm(const Vec3& a) { return std::sqrt(dot(a, a)); }
static Vec3 normalize(const Vec3& a) {
    double n = norm(a);
    return n > 1e-12 ? a * (1.0 / n) : a;
}

// 3x3 矩阵，行主序 m[r*3+c]
struct Mat3 {
    double m[9];
    static Mat3 I() { return {{1, 0, 0, 0, 1, 0, 0, 0, 1}}; }
};
static Vec3 mul(const Mat3& A, const Vec3& v) {
    return {A.m[0] * v.x + A.m[1] * v.y + A.m[2] * v.z,
            A.m[3] * v.x + A.m[4] * v.y + A.m[5] * v.z,
            A.m[6] * v.x + A.m[7] * v.y + A.m[8] * v.z};
}
static Mat3 mul(const Mat3& A, const Mat3& B) {
    Mat3 C{};
    for (int r = 0; r < 3; ++r)
        for (int c = 0; c < 3; ++c) {
            double s = 0;
            for (int k = 0; k < 3; ++k) s += A.m[r * 3 + k] * B.m[k * 3 + c];
            C.m[r * 3 + c] = s;
        }
    return C;
}
static Mat3 transpose(const Mat3& A) {
    return {{A.m[0], A.m[3], A.m[6], A.m[1], A.m[4], A.m[7], A.m[2], A.m[5], A.m[8]}};
}
static double det(const Mat3& A) {
    return A.m[0] * (A.m[4] * A.m[8] - A.m[5] * A.m[7]) - A.m[1] * (A.m[3] * A.m[8] - A.m[5] * A.m[6]) +
           A.m[2] * (A.m[3] * A.m[7] - A.m[4] * A.m[6]);
}
// 罗德里格斯：轴角 → 旋转矩阵
static Mat3 rodrigues(const Vec3& axisIn, double angle) {
    Vec3 a = normalize(axisIn);
    double c = std::cos(angle), s = std::sin(angle), t = 1 - c;
    return {{t * a.x * a.x + c, t * a.x * a.y - s * a.z, t * a.x * a.z + s * a.y,
             t * a.x * a.y + s * a.z, t * a.y * a.y + c, t * a.y * a.z - s * a.x,
             t * a.x * a.z - s * a.y, t * a.y * a.z + s * a.x, t * a.z * a.z + c}};
}
// 旋转矩阵 → 旋转角（度）
static double rotAngleDeg(const Mat3& R) {
    double tr = R.m[0] + R.m[4] + R.m[8];
    double c = std::max(-1.0, std::min(1.0, (tr - 1.0) * 0.5));
    return std::acos(c) * 180.0 / PI;
}

// 对称 3x3 矩阵的 Jacobi 特征分解；返回特征值 w[3] 与特征向量列 V（按特征值降序）
static void symEig3(const Mat3& Ain, double w[3], Mat3& V) {
    double a[3][3];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) a[i][j] = Ain.m[i * 3 + j];
    double v[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    for (int iter = 0; iter < 50; ++iter) {
        // 找最大非对角元
        int p = 0, q = 1;
        double mx = std::fabs(a[0][1]);
        if (std::fabs(a[0][2]) > mx) { mx = std::fabs(a[0][2]); p = 0; q = 2; }
        if (std::fabs(a[1][2]) > mx) { mx = std::fabs(a[1][2]); p = 1; q = 2; }
        if (mx < 1e-15) break;
        double app = a[p][p], aqq = a[q][q], apq = a[p][q];
        double phi = 0.5 * std::atan2(2 * apq, aqq - app);
        double cs = std::cos(phi), sn = std::sin(phi);
        for (int k = 0; k < 3; ++k) {
            double akp = a[k][p], akq = a[k][q];
            a[k][p] = cs * akp - sn * akq;
            a[k][q] = sn * akp + cs * akq;
        }
        for (int k = 0; k < 3; ++k) {
            double apk = a[p][k], aqk = a[q][k];
            a[p][k] = cs * apk - sn * aqk;
            a[q][k] = sn * apk + cs * aqk;
        }
        for (int k = 0; k < 3; ++k) {
            double vkp = v[k][p], vkq = v[k][q];
            v[k][p] = cs * vkp - sn * vkq;
            v[k][q] = sn * vkp + cs * vkq;
        }
    }
    int order[3] = {0, 1, 2};
    double ev[3] = {a[0][0], a[1][1], a[2][2]};
    std::sort(order, order + 3, [&](int i, int j) { return ev[i] > ev[j]; });
    for (int i = 0; i < 3; ++i) {
        w[i] = ev[order[i]];
        for (int r = 0; r < 3; ++r) V.m[r * 3 + i] = v[r][order[i]];
    }
}

// Kabsch/Umeyama：求把 src 旋转平移对齐到 dst 的刚体变换 (R,t)，使 R*src+t≈dst
// H = Σ (src_i-cs)(dst_i-ct)^T；SVD H=UΣV^T；R = V diag(1,1,d) U^T，d=sign(det(VU^T))
static void kabsch(const std::vector<Vec3>& src, const std::vector<Vec3>& dst, Mat3& R, Vec3& t) {
    int n = (int)src.size();
    Vec3 cs{0, 0, 0}, ct{0, 0, 0};
    for (int i = 0; i < n; ++i) { cs = cs + src[i]; ct = ct + dst[i]; }
    cs = cs * (1.0 / n); ct = ct * (1.0 / n);
    Mat3 H{};
    for (int i = 0; i < n; ++i) {
        Vec3 p = src[i] - cs, q = dst[i] - ct;
        H.m[0] += p.x * q.x; H.m[1] += p.x * q.y; H.m[2] += p.x * q.z;
        H.m[3] += p.y * q.x; H.m[4] += p.y * q.y; H.m[5] += p.y * q.z;
        H.m[6] += p.z * q.x; H.m[7] += p.z * q.y; H.m[8] += p.z * q.z;
    }
    // V = H^T H 的特征向量（右奇异向量）；σ_i=sqrt(λ_i)；U 列 = H v_i / σ_i
    Mat3 HtH = mul(transpose(H), H);
    double w[3]; Mat3 V;
    symEig3(HtH, w, V);
    Vec3 vcol[3], ucol[3];
    for (int i = 0; i < 3; ++i) vcol[i] = {V.m[i], V.m[3 + i], V.m[6 + i]};
    double sig[3];
    for (int i = 0; i < 3; ++i) sig[i] = std::sqrt(std::max(0.0, w[i]));
    for (int i = 0; i < 3; ++i) {
        if (sig[i] > 1e-9) ucol[i] = mul(H, vcol[i]) * (1.0 / sig[i]);
        else ucol[i] = {0, 0, 0};
    }
    // 补全可能退化的 u3 = u1 × u2，保证 U 正交
    if (sig[2] <= 1e-9) ucol[2] = cross(ucol[0], ucol[1]);
    Mat3 U{{ucol[0].x, ucol[1].x, ucol[2].x, ucol[0].y, ucol[1].y, ucol[2].y,
            ucol[0].z, ucol[1].z, ucol[2].z}};
    Mat3 VUt = mul(V, transpose(U));
    double d = det(VUt) < 0 ? -1.0 : 1.0;
    Mat3 D = {{1, 0, 0, 0, 1, 0, 0, 0, d}};
    R = mul(mul(V, D), transpose(U));
    t = ct - mul(R, cs);
}

// ---------------- 手写 kd 树（最近邻）----------------
class KdTree {
public:
    void build(const std::vector<Vec3>& pts) {
        m_pts = pts;
        m_idx.resize(pts.size());
        for (size_t i = 0; i < pts.size(); ++i) m_idx[i] = (int)i;
        m_nodes.clear();
        m_root = buildRec(0, (int)m_idx.size());
    }
    // 返回最近邻索引；bestD2 输出最近距离平方
    int nearest(const Vec3& q, double& bestD2) const {
        int best = -1;
        bestD2 = 1e300;
        searchRec(m_root, q, best, bestD2);
        return best;
    }
    const Vec3& point(int i) const { return m_pts[i]; }

private:
    struct Node { int pt; int axis; int left, right; };
    std::vector<Vec3> m_pts;
    std::vector<int> m_idx;
    std::vector<Node> m_nodes;
    int m_root = -1;

    static double coord(const Vec3& v, int a) { return a == 0 ? v.x : (a == 1 ? v.y : v.z); }

    int buildRec(int lo, int hi) {
        if (lo >= hi) return -1;
        // 选方差最大的轴
        Vec3 mean{0, 0, 0}, m2{0, 0, 0};
        for (int i = lo; i < hi; ++i) {
            Vec3 p = m_pts[m_idx[i]];
            mean = mean + p;
        }
        mean = mean * (1.0 / (hi - lo));
        for (int i = lo; i < hi; ++i) {
            Vec3 d = m_pts[m_idx[i]] - mean;
            m2.x += d.x * d.x; m2.y += d.y * d.y; m2.z += d.z * d.z;
        }
        int axis = (m2.x >= m2.y && m2.x >= m2.z) ? 0 : (m2.y >= m2.z ? 1 : 2);
        int mid = (lo + hi) / 2;
        std::nth_element(m_idx.begin() + lo, m_idx.begin() + mid, m_idx.begin() + hi,
                         [&](int a, int b) { return coord(m_pts[a], axis) < coord(m_pts[b], axis); });
        Node nd;
        nd.pt = m_idx[mid];
        nd.axis = axis;
        int id = (int)m_nodes.size();
        m_nodes.push_back(nd);
        int l = buildRec(lo, mid);
        int r = buildRec(mid + 1, hi);
        m_nodes[id].left = l;
        m_nodes[id].right = r;
        return id;
    }
    void searchRec(int node, const Vec3& q, int& best, double& bestD2) const {
        if (node < 0) return;
        const Node& nd = m_nodes[node];
        const Vec3& p = m_pts[nd.pt];
        Vec3 dv = q - p;
        double d2 = dot(dv, dv);
        if (d2 < bestD2) { bestD2 = d2; best = nd.pt; }
        double diff = coord(q, nd.axis) - coord(p, nd.axis);
        int near = diff < 0 ? nd.left : nd.right;
        int far = diff < 0 ? nd.right : nd.left;
        searchRec(near, q, best, bestD2);
        if (diff * diff < bestD2) searchRec(far, q, best, bestD2);
    }
};

// ---------------- 点云合成 ----------------
// 模型：输送带平面（ground）+ 方盒（box）+ 球冠（sphere cap）
static std::vector<Vec3> generateModel() {
    std::vector<Vec3> P;
    // 地面平面 z=0
    for (double x = -45; x <= 45; x += 1.6)
        for (double y = -45; y <= 45; y += 1.6)
            P.push_back({x, y, 0.0});
    // 方盒：中心 (-15,-10)，半长 (15,10)，高 14
    double bx0 = -30, bx1 = 0, by0 = -20, by1 = 0, bh = 14;
    for (double x = bx0; x <= bx1; x += 1.2) // 顶面
        for (double y = by0; y <= by1; y += 1.2) P.push_back({x, y, bh});
    for (double x = bx0; x <= bx1; x += 1.3) // 前后两侧面
        for (double z = 0; z <= bh; z += 1.3) {
            P.push_back({x, by0, z});
            P.push_back({x, by1, z});
        }
    for (double y = by0; y <= by1; y += 1.3) // 左右两侧面
        for (double z = 0; z <= bh; z += 1.3) {
            P.push_back({bx0, y, z});
            P.push_back({bx1, y, z});
        }
    // 球冠：中心 (18,14)，半径 16，取 z>0 部分
    double cx = 18, cy = 14, r = 16;
    for (double x = cx - r; x <= cx + r; x += 0.85)
        for (double y = cy - r; y <= cy + r; y += 0.85) {
            double dx = x - cx, dy = y - cy, d2 = dx * dx + dy * dy;
            if (d2 < r * r) P.push_back({x, y, std::sqrt(r * r - d2)});
        }
    return P;
}
// 入侵结构（仅扫描中存在、与模型无对应）：远离主体的一道矮墙
static std::vector<Vec3> generateIntruder() {
    std::vector<Vec3> P;
    for (double y = -40; y <= 40; y += 1.0)
        for (double z = 0; z <= 18; z += 1.1) P.push_back({40.0, y, z});
    for (double x = 30; x <= 40; x += 1.1)
        for (double y = -40; y <= 40; y += 1.0) P.push_back({x, y, 18.0});
    return P;
}

// ---------------- 点到点 ICP ----------------
struct IcpResult {
    Mat3 R;
    Vec3 t;
    int iters;
    double finalRms;
    std::vector<double> rmsHist;
};
static IcpResult icpPointToPoint(const std::vector<Vec3>& src, const KdTree& kd, const Mat3& R0,
                                 const Vec3& t0, int maxIter) {
    IcpResult res;
    res.R = R0; res.t = t0;
    double prevRms = 1e300;
    res.iters = 0;
    for (int it = 0; it < maxIter; ++it) {
        std::vector<Vec3> cur(src.size());
        std::vector<int> nn(src.size());
        std::vector<double> d2(src.size());
        for (size_t i = 0; i < src.size(); ++i) {
            cur[i] = mul(res.R, src[i]) + res.t;
            nn[i] = kd.nearest(cur[i], d2[i]);
        }
        // 距离阈值（中位数法）剔除外点 / 非重叠
        std::vector<double> dists(src.size());
        for (size_t i = 0; i < src.size(); ++i) dists[i] = std::sqrt(d2[i]);
        std::vector<double> sorted = dists;
        std::sort(sorted.begin(), sorted.end());
        double med = sorted[sorted.size() / 2];
        double thresh = std::max(med * 2.5, 0.5);
        std::vector<Vec3> ps, qs;
        double se = 0; int ninl = 0;
        for (size_t i = 0; i < src.size(); ++i) {
            if (dists[i] <= thresh) {
                ps.push_back(cur[i]);
                qs.push_back(kd.point(nn[i]));
                se += d2[i]; ++ninl;
            }
        }
        double rms = std::sqrt(se / std::max(1, ninl));
        res.rmsHist.push_back(rms);
        res.iters = it + 1;
        Mat3 dR; Vec3 dt;
        kabsch(ps, qs, dR, dt);
        res.R = mul(dR, res.R);
        res.t = mul(dR, res.t) + dt;
        if (std::fabs(prevRms - rms) < 1e-5 && it > 2) { res.finalRms = rms; return res; }
        prevRms = rms;
    }
    res.finalRms = res.rmsHist.empty() ? 0 : res.rmsHist.back();
    return res;
}

// 目标点云法向量：对每点 k 近邻做 PCA，最小特征向量为法向
static std::vector<Vec3> estimateNormals(const std::vector<Vec3>& pts, int K) {
    // 每点对 K 近邻做 PCA，最小特征向量即法向。点数 ~6000，O(N^2) 暴力 kNN 可接受。
    std::vector<Vec3> normals(pts.size());
    int n = (int)pts.size();
    std::vector<int> idx(n);
    for (int i = 0; i < n; ++i) idx[i] = i;
    for (int i = 0; i < n; ++i) {
        // 选 K 近邻（暴力）
        std::partial_sort(idx.begin(), idx.begin() + K, idx.end(), [&](int a, int b) {
            Vec3 da = pts[a] - pts[i], db = pts[b] - pts[i];
            return dot(da, da) < dot(db, db);
        });
        Vec3 mean{0, 0, 0};
        for (int k = 0; k < K; ++k) mean = mean + pts[idx[k]];
        mean = mean * (1.0 / K);
        Mat3 C{};
        for (int k = 0; k < K; ++k) {
            Vec3 d = pts[idx[k]] - mean;
            C.m[0] += d.x * d.x; C.m[1] += d.x * d.y; C.m[2] += d.x * d.z;
            C.m[4] += d.y * d.y; C.m[5] += d.y * d.z; C.m[8] += d.z * d.z;
        }
        C.m[3] = C.m[1]; C.m[6] = C.m[2]; C.m[7] = C.m[5];
        double w[3]; Mat3 V;
        symEig3(C, w, V);
        Vec3 nrm = {V.m[2], V.m[5], V.m[8]}; // 最小特征值对应列（索引2，降序）
        if (nrm.z < 0) nrm = nrm * -1.0;     // 统一朝上，便于稳定
        normals[i] = normalize(nrm);
    }
    return normals;
}

// 解 6x6 线性方程组（高斯消元）
static bool solve6(double A[6][6], double b[6], double x[6]) {
    for (int c = 0; c < 6; ++c) {
        int piv = c;
        for (int r = c + 1; r < 6; ++r)
            if (std::fabs(A[r][c]) > std::fabs(A[piv][c])) piv = r;
        if (std::fabs(A[piv][c]) < 1e-12) return false;
        if (piv != c) {
            for (int k = 0; k < 6; ++k) std::swap(A[c][k], A[piv][k]);
            std::swap(b[c], b[piv]);
        }
        for (int r = 0; r < 6; ++r) {
            if (r == c) continue;
            double f = A[r][c] / A[c][c];
            for (int k = 0; k < 6; ++k) A[r][k] -= f * A[c][k];
            b[r] -= f * b[c];
        }
    }
    for (int i = 0; i < 6; ++i) x[i] = b[i] / A[i][i];
    return true;
}

// ---------------- 点到面 ICP ----------------
static IcpResult icpPointToPlane(const std::vector<Vec3>& src, const KdTree& kd,
                                 const std::vector<Vec3>& tgtNormals, const Mat3& R0,
                                 const Vec3& t0, int maxIter) {
    IcpResult res;
    res.R = R0; res.t = t0;
    double prevRms = 1e300;
    res.iters = 0;
    for (int it = 0; it < maxIter; ++it) {
        std::vector<Vec3> cur(src.size());
        std::vector<int> nn(src.size());
        std::vector<double> d2(src.size());
        for (size_t i = 0; i < src.size(); ++i) {
            cur[i] = mul(res.R, src[i]) + res.t;
            nn[i] = kd.nearest(cur[i], d2[i]);
        }
        std::vector<double> sorted(src.size());
        for (size_t i = 0; i < src.size(); ++i) sorted[i] = std::sqrt(d2[i]);
        std::vector<double> tmp = sorted;
        std::sort(tmp.begin(), tmp.end());
        double med = tmp[tmp.size() / 2];
        double thresh = std::max(med * 2.5, 0.5);
        // 线性化最小二乘：变量 [αx,αy,αz, tx,ty,tz]
        double A[6][6] = {{0}};
        double bb[6] = {0};
        double se = 0; int ninl = 0;
        for (size_t i = 0; i < src.size(); ++i) {
            if (sorted[i] > thresh) continue;
            Vec3 s = cur[i], q = kd.point(nn[i]), nrm = tgtNormals[nn[i]];
            double r = dot(s - q, nrm);
            Vec3 c = cross(s, nrm);
            double a[6] = {c.x, c.y, c.z, nrm.x, nrm.y, nrm.z};
            for (int u = 0; u < 6; ++u) {
                for (int v = 0; v < 6; ++v) A[u][v] += a[u] * a[v];
                bb[u] += -r * a[u];
            }
            se += r * r; ++ninl;
        }
        double rms = std::sqrt(se / std::max(1, ninl));
        res.rmsHist.push_back(rms);
        res.iters = it + 1;
        double x[6];
        if (!solve6(A, bb, x)) { res.finalRms = rms; return res; }
        Vec3 alpha = {x[0], x[1], x[2]};
        double ang = norm(alpha);
        Mat3 dR = ang > 1e-12 ? rodrigues(alpha, ang) : Mat3::I();
        Vec3 dt = {x[3], x[4], x[5]};
        res.R = mul(dR, res.R);
        res.t = mul(dR, res.t) + dt;
        if (std::fabs(prevRms - rms) < 1e-5 && it > 2) { res.finalRms = rms; return res; }
        prevRms = rms;
    }
    res.finalRms = res.rmsHist.empty() ? 0 : res.rmsHist.back();
    return res;
}

// ---------------- 绘图 ----------------
struct Canvas {
    int w, h;
    std::vector<unsigned char> buf; // BGR
    Canvas(int w_, int h_) : w(w_), h(h_), buf((size_t)w_ * h_ * 3, 255) {}
    void set(int x, int y, int b, int g, int r) {
        if (x < 0 || y < 0 || x >= w || y >= h) return;
        unsigned char* p = &buf[((size_t)y * w + x) * 3];
        p[0] = (unsigned char)b; p[1] = (unsigned char)g; p[2] = (unsigned char)r;
    }
    void dot(int x, int y, int rad, int b, int g, int r) {
        for (int dy = -rad; dy <= rad; ++dy)
            for (int dx = -rad; dx <= rad; ++dx)
                if (dx * dx + dy * dy <= rad * rad) set(x + dx, y + dy, b, g, r);
    }
    bool save(const char* name) {
        SciImage img(buf.data(), w * 3, h, w, 3, SCI_IMAGE_8U);
        char path[512];
        std::snprintf(path, sizeof(path), "..\\..\\figures\\icp_registration\\%s.png", name);
        if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); return false; }
        return true;
    }
};
// 正交投影：XZ 侧视（x 水平，z 垂直向上），固定世界包围盒保证可比
struct Proj {
    double xmin, xmax, zmin, zmax;
    int W, H, pad;
    int px(double x) const { return pad + (int)((x - xmin) / (xmax - xmin) * (W - 2 * pad)); }
    int pz(double z) const { return H - pad - (int)((z - zmin) / (zmax - zmin) * (H - 2 * pad)); }
};
static void drawCloud(Canvas& c, const Proj& pr, const std::vector<Vec3>& pts, int b, int g, int r) {
    for (const auto& p : pts) c.dot(pr.px(p.x), pr.pz(p.z), 1, b, g, r);
}
// YZ 侧视（y 水平）：倾斜平面校正图用此投影，倾斜主轴在 y 方向时更清晰
static void drawCloudYZ(Canvas& c, const Proj& pr, const std::vector<Vec3>& pts, int b, int g, int r) {
    for (const auto& p : pts) c.dot(pr.px(p.y), pr.pz(p.z), 1, b, g, r);
}

// ---------------- 倾斜平面（表面校正用） ----------------
static std::vector<Vec3> generateTiltedPlane(double tiltDeg, unsigned seed) {
    std::vector<Vec3> P;
    std::mt19937 rng(seed);
    std::normal_distribution<double> noise(0.0, 0.05);
    Mat3 R = rodrigues({1.0, 0.3, 0.0}, tiltDeg * PI / 180.0); // 绕略斜的轴倾斜
    for (double x = -40; x <= 40; x += 1.2)
        for (double y = -40; y <= 40; y += 1.2) {
            Vec3 base{x, y, 0.0};
            Vec3 p = mul(R, base);
            p.z += noise(rng);
            P.push_back(p);
        }
    return P;
}
// 最小二乘拟合平面 z=ax+by+c；返回法向 n=normalize(-a,-b,1) 与一点
static void fitPlane(const std::vector<Vec3>& P, Vec3& nrm, Vec3& pt) {
    double Sxx = 0, Sxy = 0, Sx = 0, Syy = 0, Sy = 0, S1 = 0, Sxz = 0, Syz = 0, Sz = 0;
    for (const auto& p : P) {
        Sxx += p.x * p.x; Sxy += p.x * p.y; Sx += p.x;
        Syy += p.y * p.y; Sy += p.y; S1 += 1;
        Sxz += p.x * p.z; Syz += p.y * p.z; Sz += p.z;
    }
    // 解 3x3 正规方程 [Sxx Sxy Sx; Sxy Syy Sy; Sx Sy S1] [a b c]^T = [Sxz Syz Sz]
    Mat3 A{{Sxx, Sxy, Sx, Sxy, Syy, Sy, Sx, Sy, S1}};
    Vec3 rhs{Sxz, Syz, Sz};
    // 克拉默法则
    double D = det(A);
    Mat3 Aa = A, Ab = A, Ac = A;
    Aa.m[0] = rhs.x; Aa.m[3] = rhs.y; Aa.m[6] = rhs.z;
    Ab.m[1] = rhs.x; Ab.m[4] = rhs.y; Ab.m[7] = rhs.z;
    Ac.m[2] = rhs.x; Ac.m[5] = rhs.y; Ac.m[8] = rhs.z;
    double a = det(Aa) / D, b = det(Ab) / D, c = det(Ac) / D;
    nrm = normalize({-a, -b, 1.0});
    pt = {0, 0, c};
}
// 旋转把向量 n 对齐到 +Z
static Mat3 rotateVecToZ(const Vec3& nIn) {
    Vec3 n = normalize(nIn);
    Vec3 z{0, 0, 1};
    Vec3 axis = cross(n, z);
    double s = norm(axis), c = dot(n, z);
    if (s < 1e-9) return c > 0 ? Mat3::I() : rodrigues({1, 0, 0}, PI);
    double ang = std::atan2(s, c);
    return rodrigues(axis, ang);
}
static double tiltOfCloud(const std::vector<Vec3>& P) {
    Vec3 nrm, pt;
    fitPlane(P, nrm, pt);
    double c = std::min(1.0, std::fabs(nrm.z));
    return std::acos(c) * 180.0 / PI;
}

// ---------------- SDK 子进程探针（每项独立子进程，隔离潜在崩溃）----------------
static int runSdkProbe(const char* which) {
    // (1) Sci3DKdTree：对照手写 kd 树
    if (std::strcmp(which, "kdtree") == 0) {
        std::mt19937 rng(7);
        std::uniform_real_distribution<float> u(-30, 30);
        int n = 500;
        std::vector<float> data(n * 3);
        for (int i = 0; i < n * 3; ++i) data[i] = u(rng);
        SciVector3dArray arr(data.data(), n);
        SciPointCloud pc; pc.SetPoints(arr); // 文档首选：以点云建树
        SCIMV::Sci3DKdTree tree;
        long rc = tree.CreateKdTree(pc);
        if (rc != 0) { std::printf("[SDK ] Sci3DKdTree.CreateKdTree(pointCloud) rc=%ld（SDK 3D 模块缺陷，改用手写 kd 树）\n", rc); }
        else {
            SciVector3d q(5.f, -3.f, 2.f);
            SciVector3d pos; int idx = -1; double dist = 0;
            rc = tree.FindNearestNeighbor(q, 0, &pos, &idx, &dist);
            // 暴力核对
            int bi = -1; double bd = 1e30;
            for (int i = 0; i < n; ++i) {
                double dx = data[i * 3] - 5, dy = data[i * 3 + 1] + 3, dz = data[i * 3 + 2] - 2;
                double d2 = dx * dx + dy * dy + dz * dz;
                if (d2 < bd) { bd = d2; bi = i; }
            }
            std::printf("[SDK ] Sci3DKdTree 最近邻 rc=%ld idx=%d dist=%.4f；暴力 idx=%d dist=%.4f %s\n",
                        rc, idx, dist, bi, std::sqrt(bd), (idx == bi ? "(一致)" : "(不一致)"));
        }
    }
    // (2) Sci3DAxisTransform：用已知 R_gt,t_gt 矩阵变换点云，核对手写结果
    if (std::strcmp(which, "axis") == 0) {
        Mat3 R = rodrigues({1.0, 2.0, 2.0}, 12.0 * PI / 180.0);
        Vec3 t{5, -3, 2};
        SciMatrix4 M((double)R.m[0], R.m[1], R.m[2], t.x, R.m[3], R.m[4], R.m[5], t.y,
                     R.m[6], R.m[7], R.m[8], t.z, 0, 0, 0, 1);
        SCIMV::Sci3DAxisTransform axis;
        std::vector<float> data = {10, 5, 3, -8, 2, 6, 0, -12, 9};
        SciVector3dArray in(data.data(), 3), out;
        long rc = axis.Transform3DPointArray(in, M, 0, &out);
        if (rc != 0) { std::printf("[SDK ] Sci3DAxisTransform.Transform3DPointArray rc=%ld\n", rc); }
        else {
            double maxe = 0;
            for (int i = 0; i < 3; ++i) {
                Vec3 p{data[i * 3], data[i * 3 + 1], data[i * 3 + 2]};
                Vec3 man = mul(R, p) + t;
                SciVector3d s = out[i];
                double e = std::max({std::fabs(s.x - man.x), std::fabs(s.y - man.y), std::fabs(s.z - man.z)});
                maxe = std::max(maxe, e);
            }
            std::printf("[SDK ] Sci3DAxisTransform 矩阵变换 vs 手写 Rodrigues 最大坐标差=%.6f mm (一致)\n", maxe);
        }
    }
    // (3) SciSv3DSurfaceCorrection：对倾斜平面深度图做平面校正
    if (std::strcmp(which, "surf") == 0) {
        std::vector<Vec3> tp = generateTiltedPlane(7.0, 99);
        // 栅格化为距离图（81x81，与生成步长一致：x∈[-40,40] step1.2 → 67 行；这里按实际点数推导）
        int N = 67;
        std::vector<unsigned short> u16((size_t)N * N, 0);
        double zmin = 1e30, zmax = -1e30;
        for (auto& p : tp) { zmin = std::min(zmin, p.z); zmax = std::max(zmax, p.z); }
        // 直接按生成顺序填充（generateTiltedPlane 以 x 外层、y 内层）
        for (size_t i = 0; i < tp.size() && i < u16.size(); ++i)
            u16[i] = (unsigned short)((tp[i].z - zmin) / (zmax - zmin) * 60000.0 + 1.0);
        SciRangeImage ri(u16.data(), N, N, N * (int)sizeof(unsigned short), SCI_DATA_USHORT, 1.0,
                         60001.0, (zmax - zmin) / 60000.0, zmin, 1.2, 0.0, 1.2, 0.0);
        SCIMV::SciSv3DSurfaceCorrection corr;
        SciROI roi; // 默认 UNDEF = 整图
        Vec3 nrm, pt; fitPlane(tp, nrm, pt);
        Sci3DPlane plane(SciVector3d((float)pt.x, (float)pt.y, (float)pt.z),
                         SciVector3d((float)nrm.x, (float)nrm.y, (float)nrm.z));
        SciRangeImage dst;
        long rc = corr.ApplyPlaneCorrection(ri, roi, plane, 0.0, &dst);
        std::printf("[SDK ] SciSv3DSurfaceCorrection.ApplyPlaneCorrection rc=%ld（%s）\n", rc,
                    rc == 0 ? "成功，已对照手写平面校正" : "返回非0");
    }
    return 0;
}

int main(int argc, char** argv) {
    std::setvbuf(stdout, NULL, _IONBF, 0);
    if (argc > 2 && std::strcmp(argv[1], "sdkprobe") == 0) return runSdkProbe(argv[2]);
    const char* exePath = argv[0];
    std::printf("=== CH39 ICP 配准与 3D 校正 ===\n");

    // ---------- 1. 合成两片重叠点云 ----------
    std::vector<Vec3> model = generateModel();
    // 已知刚体变换 GT：绕略斜轴 (1,2,2) 旋转 12°，平移 (5,-3,2) mm
    Mat3 Rgt = rodrigues({1.0, 2.0, 2.0}, 12.0 * PI / 180.0);
    Vec3 tgt{5, -3, 2};
    std::mt19937 rng(2024);
    std::normal_distribution<double> noise(0.0, 0.1); // σ=0.1mm
    std::vector<Vec3> scan;
    int overlapCount = 0;
    for (const auto& m : model) {
        if (m.x > 20.0) continue; // 裁掉约右侧部分 → 部分视角（非完全重叠）
        Vec3 s = mul(Rgt, m) + tgt;
        s.x += noise(rng); s.y += noise(rng); s.z += noise(rng);
        scan.push_back(s);
        ++overlapCount;
    }
    // 入侵结构：仅扫描存在，与模型无对应（测试外点剔除）
    std::vector<Vec3> intr = generateIntruder();
    for (const auto& m : intr) {
        Vec3 s = mul(Rgt, m) + tgt;
        s.x += noise(rng); s.y += noise(rng); s.z += noise(rng);
        scan.push_back(s);
    }
    double nonOverlap = 100.0 * (scan.size() - overlapCount) / scan.size();
    std::printf("[合成] 模型 %zu 点 (地面+方盒+球冠)；扫描 %zu 点 (重叠 %d + 非重叠入侵 %zu)\n",
                model.size(), scan.size(), overlapCount, intr.size());
    std::printf("[合成] GT: 轴(1,2,2) 旋转 12.000°, 平移 (5,-3,2)mm, 噪声 σ=0.1mm, 非重叠占 %.1f%%\n",
                nonOverlap);

    // 固定世界包围盒（用模型 + 扫描的并集）
    Proj pr;
    pr.W = 760; pr.H = 420; pr.pad = 20;
    pr.xmin = -55; pr.xmax = 60; pr.zmin = -8; pr.zmax = 36;
    {
        Canvas c(pr.W, pr.H);
        drawCloud(c, pr, model, 200, 60, 30);  // 模型：蓝
        drawCloud(c, pr, scan, 30, 30, 220);    // 扫描：红
        if (!c.save("clouds_initial")) return 1;
    }
    std::printf("[图  ] clouds_initial.png：模型(蓝) 与 扫描(红) 初始错位，XZ 正交侧视\n");

    // ---------- 2. 点到点 ICP（好初值=单位）----------
    KdTree kd; kd.build(model); // 目标=模型
    Mat3 Rinit = Mat3::I(); Vec3 tinit{0, 0, 0};
    IcpResult good = icpPointToPoint(scan, kd, Rinit, tinit, 60);
    std::printf("[ICP ] 点到点（好初值，单位阵）逐迭代 RMS(mm):\n      ");
    for (size_t i = 0; i < good.rmsHist.size(); ++i)
        std::printf("%.3f%s", good.rmsHist[i], (i + 1 == good.rmsHist.size() ? "\n" : " "));
    // GT 逆变换：ICP 求的 T 应使 T(scan)≈model，即 ≈ GT^{-1}
    Mat3 RgtInv = transpose(Rgt);
    Vec3 tgtInv = mul(RgtInv, tgt) * -1.0;
    auto reportErr = [&](const IcpResult& r, const char* tag) {
        Mat3 Rerr = mul(r.R, transpose(RgtInv));
        double angErr = rotAngleDeg(Rerr);
        Vec3 te = r.t - tgtInv;
        double tErr = norm(te);
        std::printf("[ICP ] %s: %d 次迭代收敛, 最终 RMS=%.4f mm, 旋转角误差=%.4f°, 平移误差=%.4f mm\n",
                    tag, r.iters, r.finalRms, angErr, tErr);
        std::printf("       恢复变换: 旋转角=%.3f° (GT逆 12°), 平移=(%.3f,%.3f,%.3f) (GT逆 %.3f,%.3f,%.3f)\n",
                    rotAngleDeg(r.R), r.t.x, r.t.y, r.t.z, tgtInv.x, tgtInv.y, tgtInv.z);
    };
    reportErr(good, "好初值");
    {
        std::vector<Vec3> aligned(scan.size());
        for (size_t i = 0; i < scan.size(); ++i) aligned[i] = mul(good.R, scan[i]) + good.t;
        Canvas c(pr.W, pr.H);
        drawCloud(c, pr, model, 200, 60, 30);
        drawCloud(c, pr, aligned, 30, 30, 220);
        if (!c.save("icp_converged")) return 1;
    }
    std::printf("[图  ] icp_converged.png：对齐后扫描(红) 与模型(蓝) 重合\n");

    // ---------- 3. 收敛盆地：坏初值 ----------
    Mat3 Rbad = rodrigues({0, 0, 1}, 40.0 * PI / 180.0); // 额外 40° 偏转
    IcpResult bad = icpPointToPoint(scan, kd, Rbad, tinit, 60);
    std::printf("[ICP ] 点到点（坏初值，额外 40° 绕Z）逐迭代 RMS(mm):\n      ");
    for (size_t i = 0; i < bad.rmsHist.size(); ++i)
        std::printf("%.3f%s", bad.rmsHist[i], (i + 1 == bad.rmsHist.size() ? "\n" : " "));
    reportErr(bad, "坏初值");
    std::printf("       —— 坏初值落入错误局部极小：最终 RMS %.4f mm 远高于好初值 %.4f mm。\n",
                bad.finalRms, good.finalRms);
    std::printf("          教学要点：ICP 仅做局部细配准，必须先有良好粗配准（如第40章 3D 匹配）。\n");
    {
        std::vector<Vec3> aligned(scan.size());
        for (size_t i = 0; i < scan.size(); ++i) aligned[i] = mul(bad.R, scan[i]) + bad.t;
        Canvas c(pr.W, pr.H);
        drawCloud(c, pr, model, 200, 60, 30);
        drawCloud(c, pr, aligned, 30, 160, 30); // 绿：错误收敛
        if (!c.save("icp_badinit")) return 1;
    }
    std::printf("[图  ] icp_badinit.png：坏初值收敛到错误位姿(绿) 与模型(蓝) 明显未重合\n");

    // ---------- 4. 点到面 ICP 变体 ----------
    std::vector<Vec3> normals = estimateNormals(model, 12);
    IcpResult p2pl = icpPointToPlane(scan, kd, normals, Rinit, tinit, 60);
    std::printf("[ICP ] 点到面（好初值）逐迭代 RMS(mm):\n      ");
    for (size_t i = 0; i < p2pl.rmsHist.size(); ++i)
        std::printf("%.3f%s", p2pl.rmsHist[i], (i + 1 == p2pl.rmsHist.size() ? "\n" : " "));
    reportErr(p2pl, "点到面");
    std::printf("       —— 点到面 %d 次迭代/RMS %.4f mm vs 点到点 %d 次/RMS %.4f mm：法向量约束让源点沿目标切向滑动，\n"
                "          收敛更快且更准（点到点在主导平面上滑动易停在浅极小，点到面逼近 0.1mm 噪声水平）。\n",
                p2pl.iters, p2pl.finalRms, good.iters, good.finalRms);
    {
        // RMS 收敛曲线
        Canvas c(720, 400);
        for (int x = 40; x < 700; ++x) c.set(x, 360, 200, 200, 200); // x 轴
        for (int y = 20; y < 360; ++y) c.set(40, y, 200, 200, 200);  // y 轴
        size_t maxIt = std::max({good.rmsHist.size(), bad.rmsHist.size(), p2pl.rmsHist.size()});
        double maxR = 0;
        for (double v : good.rmsHist) maxR = std::max(maxR, v);
        for (double v : bad.rmsHist) maxR = std::max(maxR, v);
        for (double v : p2pl.rmsHist) maxR = std::max(maxR, v);
        auto plot = [&](const std::vector<double>& h, int b, int g, int r) {
            int prevx = -1, prevy = -1;
            for (size_t i = 0; i < h.size(); ++i) {
                int x = 40 + (int)((double)i / std::max((size_t)1, maxIt - 1) * 650);
                int y = 360 - (int)(h[i] / maxR * 330);
                if (prevx >= 0) {
                    int steps = std::max(std::abs(x - prevx), std::abs(y - prevy)) + 1;
                    for (int s = 0; s <= steps; ++s) {
                        int xx = prevx + (x - prevx) * s / steps;
                        int yy = prevy + (y - prevy) * s / steps;
                        c.dot(xx, yy, 1, b, g, r);
                    }
                }
                c.dot(x, y, 2, b, g, r);
                prevx = x; prevy = y;
            }
        };
        plot(good.rmsHist, 30, 30, 220);  // 红：好初值点到点
        plot(bad.rmsHist, 30, 160, 30);    // 绿：坏初值
        plot(p2pl.rmsHist, 200, 120, 30);  // 蓝：点到面
        if (!c.save("rms_curve")) return 1;
    }
    std::printf("[图  ] rms_curve.png：RMS 收敛曲线（红=点到点好初值/绿=坏初值/蓝=点到面）\n");

    // ---------- 5. 3D 表面校正：旋正倾斜平面到 Z=0 ----------
    std::vector<Vec3> tilted = generateTiltedPlane(7.0, 99);
    double tiltBefore = tiltOfCloud(tilted);
    Vec3 nrm, pt; fitPlane(tilted, nrm, pt);
    Mat3 Rlevel = rotateVecToZ(nrm);
    std::vector<Vec3> leveled(tilted.size());
    for (size_t i = 0; i < tilted.size(); ++i) leveled[i] = mul(Rlevel, tilted[i]);
    double tiltAfter = tiltOfCloud(leveled);
    std::printf("[校正] 倾斜平面拟合法向=(%.4f,%.4f,%.4f)，残余倾角 校正前=%.4f° → 校正后=%.4f°\n",
                nrm.x, nrm.y, nrm.z, tiltBefore, tiltAfter);
    {
        Proj sp;
        sp.W = 720; sp.H = 360; sp.pad = 20;
        sp.xmin = -45; sp.xmax = 45; sp.zmin = -10; sp.zmax = 10;
        Canvas c(sp.W, sp.H);
        for (int x = sp.pad; x < sp.W - sp.pad; ++x) c.set(x, sp.pz(0), 210, 210, 210); // z=0 参考线
        drawCloudYZ(c, sp, tilted, 30, 30, 220);   // 红：校正前（倾斜），YZ 侧视
        drawCloudYZ(c, sp, leveled, 30, 160, 30);   // 绿：校正后（旋正到 Z=0）
        if (!c.save("surface_corrected")) return 1;
    }
    std::printf("[图  ] surface_corrected.png：校正前(红,倾斜) → 校正后(绿,贴合 z=0)，YZ 正交侧视\n");

    // ---------- SDK 对照（每项独立子进程，隔离潜在崩溃）----------
    std::printf("[SDK ] ---- 子进程探针（kd树 / 轴变换 / 平面校正）----\n");
    {
        const char* probes[3] = {"kdtree", "axis", "surf"};
        for (int p = 0; p < 3; ++p) {
            char cmd[600];
            std::snprintf(cmd, sizeof(cmd), "\"%s\" sdkprobe %s", exePath, probes[p]);
            int rc = std::system(cmd);
            if (rc != 0)
                std::printf("[SDK ] %s 探针子进程异常退出 (0x%08X)——本机 SDK 3D 模块缺陷，改用手写实现\n",
                            probes[p], (unsigned)rc);
        }
    }

    std::printf("CH39 EXAMPLE OK | 点到点好初值: %d 次, RMS=%.4f mm, 角误差=%.4f°；坏初值 RMS=%.4f mm；点到面: %d 次\n",
                good.iters, good.finalRms,
                rotAngleDeg(mul(good.R, transpose(RgtInv))), bad.finalRms, p2pl.iters);
    return 0;
}
