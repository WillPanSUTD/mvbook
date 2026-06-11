#pragma warning(disable : 4828) // SDK 头文件为 GBK 编码，屏蔽 /utf-8 下的字符集警告
#include "SciData.h"
#include "Sci3DData.h"
#include "Sci3DKdtree.h" // 默认 dllimport（无 KDTREE_BUILD_DLL）
#ifndef DLL_EXPORTS
#define DLL_EXPORTS // SciSv3DDataConvert / SciSv3DClean：定义后取 dllimport 路径
#endif
#include "SciSv3DClean.h"
#include "SciSv3DDataConvert.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <queue>
#include <random>
#include <vector>

// ============================================================
// 第 37 章 点云基础：3D 数据表示 / KdTree 最近邻 / 统计离群点清理
//   场景：地面 + 立方体 + 球冠，采样为 ~20000 个含噪 3D 点 + ~200 飞点
//   1) 合成点云 → SciPointCloud，渲染高度编码顶视/侧视
//   2) 点云 ⇄ 距离图像（2.5D）互转，量化单视图丢失
//   3) KdTree k-NN / 半径搜索 / 批量计时（对照暴力）
//   4) 统计离群点剔除（SOR）
// 几何约定：x,y 平面 [0,100]mm，z 朝上；尺寸单位 mm。
// ============================================================

static const double WX = 100.0, WY = 100.0; // 工作区 mm
static const double SIGMA_N = 0.1;           // 沿法向测量噪声 σ=0.1mm
// 立方体
static const double BX0 = 20, BX1 = 45, BY0 = 25, BY1 = 50, BZ = 18.0;
// 球冠：球心 (CX,CY,CZ0)，半径 R，取 z>=0 的冠
static const double CX = 72, CY = 68, CZ0 = -4.0, R = 16.0; // 顶 z=12

struct Scene {
    std::vector<float> xyz;        // 3N
    std::vector<unsigned char> rgb; // 3N (BGR? 用 RGB 存色，渲染时另算)
    std::vector<char> outlier;      // N
    int n() const { return (int)outlier.size(); }
};

// jet 色图：t in [0,1] -> r,g,b（0..255）
static void jet(double t, int& r, int& g, int& b) {
    if (t < 0) t = 0; if (t > 1) t = 1;
    auto cl = [](double v) { return (int)(255.0 * std::min(1.0, std::max(0.0, v)) + 0.5); };
    r = cl(1.5 - std::fabs(4 * t - 3));
    g = cl(1.5 - std::fabs(4 * t - 2));
    b = cl(1.5 - std::fabs(4 * t - 1));
}

// ---------- 场景合成（确定性，固定种子） ----------
static Scene buildScene() {
    Scene s;
    std::mt19937 rng(20240137u);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::normal_distribution<double> N01(0.0, 1.0);
    auto push = [&](double x, double y, double z, bool out) {
        s.xyz.push_back((float)x); s.xyz.push_back((float)y); s.xyz.push_back((float)z);
        s.outlier.push_back(out ? 1 : 0);
    };
    // 地面 z=0（全幅，含立方体/球下方——制造同 XY 多 Z，便于演示 2.5D 丢失）
    for (int i = 0; i < 11000; ++i) {
        double x = U(rng) * WX, y = U(rng) * WY;
        push(x, y, 0.0 + SIGMA_N * N01(rng), false);
    }
    // 立方体顶面 z=BZ
    for (int i = 0; i < 2600; ++i) {
        double x = BX0 + U(rng) * (BX1 - BX0), y = BY0 + U(rng) * (BY1 - BY0);
        push(x, y, BZ + SIGMA_N * N01(rng), false);
    }
    // 立方体四个竖直侧面（噪声沿外法向）
    for (int i = 0; i < 3600; ++i) {
        double z = U(rng) * BZ;
        int face = i & 3; double x, y, nx = 0, ny = 0;
        if (face == 0) { x = BX0; y = BY0 + U(rng) * (BY1 - BY0); nx = -1; }
        else if (face == 1) { x = BX1; y = BY0 + U(rng) * (BY1 - BY0); nx = 1; }
        else if (face == 2) { y = BY0; x = BX0 + U(rng) * (BX1 - BX0); ny = -1; }
        else { y = BY1; x = BX0 + U(rng) * (BX1 - BX0); ny = 1; }
        double e = SIGMA_N * N01(rng);
        push(x + nx * e, y + ny * e, z, false);
    }
    // 球冠（z>=0），噪声沿径向
    for (int i = 0; i < 2800;) {
        double u = U(rng) * 2 - 1, phi = U(rng) * 2 * SCI_PI; // 球面均匀
        double st = std::sqrt(1 - u * u);
        double nx = st * std::cos(phi), ny = st * std::sin(phi), nz = u;
        double z = CZ0 + R * nz;
        if (z < 0.0) continue; // 仅取冠
        double e = SIGMA_N * N01(rng);
        push(CX + (R + e) * nx, CY + (R + e) * ny, CZ0 + (R + e) * nz, false);
        ++i;
    }
    // ~200 飞点（多路径/镜面伪影）：随机悬空，远离任何表面
    for (int i = 0; i < 200; ++i) {
        double x = U(rng) * WX, y = U(rng) * WY, z = 6.0 + U(rng) * 38.0;
        push(x, y, z, true);
    }
    // 颜色按 z 编码（jet），写入 RGB
    double zmin = 1e9, zmax = -1e9;
    for (int i = 0; i < s.n(); ++i) { double z = s.xyz[3 * i + 2]; zmin = std::min(zmin, z); zmax = std::max(zmax, z); }
    s.rgb.resize((size_t)s.n() * 3);
    for (int i = 0; i < s.n(); ++i) {
        int r, g, b; jet((s.xyz[3 * i + 2] - zmin) / (zmax - zmin), r, g, b);
        s.rgb[3 * i + 0] = (unsigned char)r; s.rgb[3 * i + 1] = (unsigned char)g; s.rgb[3 * i + 2] = (unsigned char)b;
    }
    return s;
}

// 从场景填充 SciPointCloud（数据类，安全）。逐点 Append——float* 构造器在本机不填充。
static void fillPointCloud(Scene& s, SciPointCloud* pc) {
    SciVector3dArray pts;
    for (int i = 0; i < s.n(); ++i) {
        SciVector3d v(s.xyz[3 * i], s.xyz[3 * i + 1], s.xyz[3 * i + 2]);
        pts.Append(v);
    }
    pc->SetPoints(pts);
    SciColorArray cols(s.rgb.data(), s.n(), 3, 0);
    if (cols.Length() == s.n()) pc->SetColors(cols);
}

// ============================================================
//  手写 3D KdTree（隐式数组型：nth_element 中位分裂，轴 x/y/z 轮换）
//  ——本章的核心数据结构；不依赖任何 SDK 算法模块
// ============================================================
struct KdTree {
    const float* P; int n;
    std::vector<int> idx;
    void build(const float* pts, int npts) {
        P = pts; n = npts; idx.resize(n);
        for (int i = 0; i < n; ++i) idx[i] = i;
        buildRange(0, n, 0);
    }
    void buildRange(int lo, int hi, int depth) {
        if (hi - lo <= 1) return;
        int ax = depth % 3, mid = (lo + hi) / 2;
        std::nth_element(idx.begin() + lo, idx.begin() + mid, idx.begin() + hi,
                         [&](int a, int b) { return P[3 * a + ax] < P[3 * b + ax]; });
        buildRange(lo, mid, depth + 1);
        buildRange(mid + 1, hi, depth + 1);
    }
    static double d2(const float* a, const float* b) {
        double dx = a[0] - b[0], dy = a[1] - b[1], dz = a[2] - b[2];
        return dx * dx + dy * dy + dz * dz;
    }
    // k 近邻：最大堆维护 k 个最近 (dist2, idx)
    void knn(const float* q, int k, std::vector<std::pair<double, int>>* out) const {
        std::priority_queue<std::pair<double, int>> heap; // max-heap by dist2
        knnRange(q, k, 0, n, 0, heap);
        out->clear();
        while (!heap.empty()) { out->push_back(heap.top()); heap.pop(); }
        std::sort(out->begin(), out->end());
    }
    void knnRange(const float* q, int k, int lo, int hi, int depth,
                  std::priority_queue<std::pair<double, int>>& heap) const {
        if (hi - lo <= 0) return;
        int ax = depth % 3, mid = (lo + hi) / 2, pi = idx[mid];
        double dd = d2(q, &P[3 * pi]);
        if ((int)heap.size() < k) heap.push({ dd, pi });
        else if (dd < heap.top().first) { heap.pop(); heap.push({ dd, pi }); }
        double diff = q[ax] - P[3 * pi + ax];
        int nearLo, nearHi, farLo, farHi;
        if (diff < 0) { nearLo = lo; nearHi = mid; farLo = mid + 1; farHi = hi; }
        else { nearLo = mid + 1; nearHi = hi; farLo = lo; farHi = mid; }
        knnRange(q, k, nearLo, nearHi, depth + 1, heap);
        if ((int)heap.size() < k || diff * diff < heap.top().first)
            knnRange(q, k, farLo, farHi, depth + 1, heap);
    }
    // 半径搜索：收集 dist<=r 的全部点
    void radius(const float* q, double r, std::vector<int>* out) const {
        out->clear(); radiusRange(q, r * r, 0, n, 0, out);
    }
    void radiusRange(const float* q, double r2, int lo, int hi, int depth, std::vector<int>* out) const {
        if (hi - lo <= 0) return;
        int ax = depth % 3, mid = (lo + hi) / 2, pi = idx[mid];
        if (d2(q, &P[3 * pi]) <= r2) out->push_back(pi);
        double diff = q[ax] - P[3 * pi + ax];
        int nearLo, nearHi, farLo, farHi;
        if (diff < 0) { nearLo = lo; nearHi = mid; farLo = mid + 1; farHi = hi; }
        else { nearLo = mid + 1; nearHi = hi; farLo = lo; farHi = mid; }
        radiusRange(q, r2, nearLo, nearHi, depth + 1, out);
        if (diff * diff <= r2) radiusRange(q, r2, farLo, farHi, depth + 1, out);
    }
};

// ---------- 渲染工具 ----------
struct Canvas {
    int w, h; std::vector<unsigned char> buf; // BGR
    Canvas(int w_, int h_, int bg = 20) : w(w_), h(h_), buf((size_t)w_ * h_ * 3, (unsigned char)bg) {}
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
        std::snprintf(path, sizeof(path), "..\\..\\figures\\point_cloud_basics\\%s.png", name);
        if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); return false; }
        return true;
    }
};

// 顶视图（XY，z 缓冲取最高点，jet 编色），可选只画某子集
static bool renderTop(const Scene& s, const std::vector<char>& keep, double zmin, double zmax,
                      const char* name, const std::vector<int>* highlight) {
    const int W = 500, H = 500; const double sc = (double)W / WX;
    Canvas c(W, H);
    std::vector<double> zbuf((size_t)W * H, -1e9);
    std::vector<int> ord((size_t)W * H, -1);
    for (int i = 0; i < s.n(); ++i) {
        if (!keep.empty() && !keep[i]) continue;
        int px = (int)(s.xyz[3 * i] * sc), py = H - 1 - (int)(s.xyz[3 * i + 1] * sc);
        if (px < 0 || py < 0 || px >= W || py >= H) continue;
        double z = s.xyz[3 * i + 2];
        size_t k = (size_t)py * W + px;
        if (z > zbuf[k]) { zbuf[k] = z; ord[k] = i; }
    }
    for (size_t k = 0; k < ord.size(); ++k) {
        if (ord[k] < 0) continue;
        int r, g, b; jet((zbuf[k] - zmin) / (zmax - zmin), r, g, b);
        c.buf[k * 3] = (unsigned char)b; c.buf[k * 3 + 1] = (unsigned char)g; c.buf[k * 3 + 2] = (unsigned char)r;
    }
    if (highlight)
        for (int i : *highlight) {
            int px = (int)(s.xyz[3 * i] * sc), py = H - 1 - (int)(s.xyz[3 * i + 1] * sc);
            c.dot(px, py, 2, 0, 0, 255); // 红：被剔除的飞点
        }
    return c.save(name);
}

// 侧视图（XZ，按 z 编色）
static bool renderSide(const Scene& s, double zmin, double zmax, const char* name) {
    const int W = 500, H = 240; const double sx = (double)W / WX;
    const double z0 = -2.0, z1 = 14.0, sz = (double)(H - 20) / (z1 - z0);
    Canvas c(W, H);
    // 飞点 z 可达 44，超出视窗者钳到顶部
    for (int i = 0; i < s.n(); ++i) {
        int px = (int)(s.xyz[3 * i] * sx);
        double z = s.xyz[3 * i + 2];
        int py = H - 10 - (int)((std::min(z, 50.0) - z0) * sz);
        if (z > z1) py = 4; // 高飞点贴顶
        int r, g, b; jet((z - zmin) / (zmax - zmin), r, g, b);
        c.set(px, py, b, g, r);
    }
    return c.save(name);
}

// ============================================================
//  SDK 探针（独立子进程：3D 算法模块在本机常崩溃/静默，隔离以免拖垮主流程）
// ============================================================
static int probeKdtree() {
    Scene s = buildScene();
    SciPointCloud pc; fillPointCloud(s, &pc);
    SCIMV::Sci3DKdTree kt;
    long rc = kt.CreateKdTree(pc);
    std::printf("[SDK ] Sci3DKdTree::CreateKdTree rc=%ld (Length=%d)\n", rc, pc.Length());
    if (rc != 0) return 0;
    SciVector3d q(s.xyz[0], s.xyz[1], s.xyz[2]);
    int num = 0; SciVector3dArray pos; SciIntArray ind; SciFloatArray dist;
    long rc2 = kt.FindKNearestNeighbors(q, 8, &num, &pos, &ind, &dist);
    std::printf("[SDK ] FindKNearestNeighbors rc=%ld num=%d", rc2, num);
    if (rc2 == 0 && num > 0) {
        std::printf(" dists=");
        for (int i = 0; i < num && i < 4; ++i) std::printf("%.3f ", (double)dist[i]);
    }
    std::printf("\n");
    return 0;
}

static int probeConvert() {
    Scene s = buildScene();
    SciPointCloud pc; fillPointCloud(s, &pc);
    SCIMV::SciSv3DDataConvert cv;
    SciRangeImage ri; SciVector3d zUp(0, 0, 1);
    long rc = cv.ConvertPointCloudToRangeImage(pc, zUp, 0, 0.5, 0.5, &ri);
    std::printf("[SDK ] ConvertPointCloudToRangeImage rc=%ld -> %dx%d\n", rc, ri.Width(), ri.Height());
    if (rc != 0) return 0;
    SciPointCloud pc2;
    long rc2 = cv.ConvertRangeImageToPointCloud(ri, &pc2);
    std::printf("[SDK ] ConvertRangeImageToPointCloud rc=%ld 存活=%d (原 %d)\n",
                rc2, pc2.NumValidPoints(), s.n());
    return 0;
}

static int probeClean() {
    Scene s = buildScene();
    SciPointCloud pc; fillPointCloud(s, &pc);
    SCIMV::SciSv3DClean clean;
    SciPointCloud dst; Sci3DROI roi3d; // UNDEF = 全部点
    SciVarArray type, vmin, vmax;
    for (int i = 0; i < 15; ++i) { type.Append(SciVar(0)); vmin.Append(SciVar(0.0f)); vmax.Append(SciVar(0.0f)); }
    type.Replace(14, SciVar(1));    // SCI_3D_CLEAN_Feature_SORFILTER 开
    vmax.Replace(14, SciVar(2.0f)); // 阈值 = mean + 2.0*std
    int cleared = 0;
    long rc = clean.CleanPointsByFeatures(pc, roi3d, &dst, type, vmin, vmax, 8.0, 0, NULL, &cleared, NULL);
    std::printf("[SDK ] SciSv3DClean SORFILTER rc=%ld 剔除=%d\n", rc, cleared);
    return 0;
}

static int runProbe(const char* exe, const char* tag) {
    char cmd[600];
    std::snprintf(cmd, sizeof(cmd), "\"%s\" %s", exe, tag);
    return std::system(cmd);
}

int main(int argc, char** argv) {
    std::setvbuf(stdout, NULL, _IONBF, 0);
    if (argc > 1 && std::strcmp(argv[1], "probe_kdtree") == 0) return probeKdtree();
    if (argc > 1 && std::strcmp(argv[1], "probe_convert") == 0) return probeConvert();
    if (argc > 1 && std::strcmp(argv[1], "probe_clean") == 0) return probeClean();
    const char* exe = argv[0];
    std::printf("=== CH37 点云基础 ===\n");

    // ---------- 1. 合成点云 → SciPointCloud ----------
    Scene s = buildScene();
    int N = s.n(), nOut = 0;
    for (int i = 0; i < N; ++i) nOut += s.outlier[i];
    double zmin = 1e9, zmax = -1e9, zminSurf = 1e9, zmaxSurf = -1e9;
    for (int i = 0; i < N; ++i) {
        double z = s.xyz[3 * i + 2];
        zmin = std::min(zmin, z); zmax = std::max(zmax, z);
        if (!s.outlier[i]) { zminSurf = std::min(zminSurf, z); zmaxSurf = std::max(zmaxSurf, z); }
    }
    SciPointCloud pc; fillPointCloud(s, &pc);
    std::printf("[合成] %d 点 = 地面+立方体(顶/侧)+球冠, 含 %d 飞点; SciPointCloud.Length=%d, 有效=%d\n",
                N, nOut, pc.Length(), pc.NumValidPoints());
    std::printf("[合成] z 范围 [%.2f, %.2f]mm（表面 [%.2f, %.2f]）, 法向噪声 σ=%.2fmm\n",
                zmin, zmax, zminSurf, zmaxSurf, SIGMA_N);
    // 存 PLY（带色），数据类 I/O
    if (pc.Save("out\\cloud_raw.ply", false, true))
        std::printf("[合成] SciPointCloud 已存 PLY: out\\cloud_raw.ply\n");
    else
        std::printf("[合成] SciPointCloud.Save PLY 失败（不影响结果）\n");
    {
        std::vector<char> all; // 空 = 全画
        if (!renderTop(s, all, zminSurf, zmaxSurf, "cloud_raw", NULL)) return 1;
        if (!renderSide(s, zminSurf, zmaxSurf, "cloud_side")) return 1;
    }
    std::printf("[图  ] cloud_raw.png（顶视高度编码）, cloud_side.png（侧视 XZ）\n");

    // ---------- 2. 点云 ⇄ 距离图像（2.5D）：手写分箱（确定性） ----------
    const int GW = 200, GH = 200; const double gx = WX / GW, gy = WY / GH;
    std::vector<double> grid((size_t)GW * GH, std::nan(""));
    for (int i = 0; i < N; ++i) {
        int cx = (int)(s.xyz[3 * i] / gx), cy = (int)(s.xyz[3 * i + 1] / gy);
        if (cx < 0 || cy < 0 || cx >= GW || cy >= GH) continue;
        double z = s.xyz[3 * i + 2]; size_t k = (size_t)cy * GW + cx;
        if (std::isnan(grid[k]) || z > grid[k]) grid[k] = z; // 顶视取最高（单视图 2.5D）
    }
    int occupied = 0;
    for (size_t k = 0; k < grid.size(); ++k) if (!std::isnan(grid[k])) ++occupied;
    std::printf("[2.5D] 距离图像 %dx%d: 占用栅格(=回转点云存活点) %d, 原始 %d 点 -> 丢失 %d (%.1f%%)\n",
                GW, GH, occupied, N, N - occupied, 100.0 * (N - occupied) / N);
    std::printf("       —— 单视图 2.5D 每个 XY 仅留最高 Z: 立方体竖直侧面、被遮挡的地面/球下方均丢失（3D vs 2.5D）\n");
    {
        const int W = 500, H = 500; const double scc = (double)W / GW;
        Canvas c(W, H);
        for (int cy = 0; cy < GH; ++cy)
            for (int cx = 0; cx < GW; ++cx) {
                double z = grid[(size_t)cy * GW + cx];
                if (std::isnan(z)) continue;
                int r, g, b; jet((z - zminSurf) / (zmaxSurf - zminSurf), r, g, b);
                int px0 = (int)(cx * scc), py0 = H - 1 - (int)(cy * scc);
                for (int dy = 0; dy < (int)scc + 1; ++dy)
                    for (int dx = 0; dx < (int)scc + 1; ++dx) c.set(px0 + dx, py0 - dy, b, g, r);
            }
        if (!c.save("range_from_cloud")) return 1;
    }
    std::printf("[图  ] range_from_cloud.png（点云分箱回投的 2.5D 距离图像）\n");

    // ---------- 3. KdTree：k-NN / 半径搜索 / 批量计时 vs 暴力 ----------
    KdTree kd; kd.build(s.xyz.data(), N);
    // 选 3 个代表点：地面点、立方体顶点、飞点
    int qGround = 0, qTop = -1, qFlyer = -1;
    for (int i = 0; i < N && (qTop < 0 || qFlyer < 0); ++i) {
        if (qTop < 0 && !s.outlier[i] && s.xyz[3 * i + 2] > BZ - 0.5 &&
            s.xyz[3 * i] > BX0 && s.xyz[3 * i] < BX1 && s.xyz[3 * i + 1] > BY0 && s.xyz[3 * i + 1] < BY1)
            qTop = i;
        if (qFlyer < 0 && s.outlier[i]) qFlyer = i;
    }
    int qs[3] = { qGround, qTop, qFlyer }; const char* qn[3] = { "地面点", "立方体顶点", "飞点" };
    std::vector<std::pair<double, int>> nb;
    for (int t = 0; t < 3; ++t) {
        kd.knn(&s.xyz[3 * qs[t]], 6, &nb); // 含自身，取 5 个邻居
        std::printf("[kNN ] %s #%d (%.1f,%.1f,%.1f): 最近 5 邻距离=",
                    qn[t], qs[t], s.xyz[3 * qs[t]], s.xyz[3 * qs[t] + 1], s.xyz[3 * qs[t] + 2]);
        int shown = 0;
        for (auto& pr : nb) { if (pr.second == qs[t]) continue; std::printf("%.3f ", std::sqrt(pr.first)); if (++shown == 5) break; }
        std::printf("mm\n");
    }
    // 半径搜索
    double rad = 1.5; std::vector<int> rs;
    for (int t = 0; t < 3; ++t) {
        kd.radius(&s.xyz[3 * qs[t]], rad, &rs);
        std::printf("[半径] %s 半径 %.1fmm 内点数 = %d\n", qn[t], rad, (int)rs.size() - 1);
    }
    // 批量 10000 次 8-NN 计时：kd 树 vs 暴力
    const int NQ = 10000, K = 8;
    std::mt19937 qr(7); std::uniform_int_distribution<int> pick(0, N - 1);
    std::vector<int> qidx(NQ); for (int i = 0; i < NQ; ++i) qidx[i] = pick(qr);
    double checkKd = 0, checkBf = 0;
    auto t0 = std::chrono::high_resolution_clock::now();
    for (int i = 0; i < NQ; ++i) { kd.knn(&s.xyz[3 * qidx[i]], K + 1, &nb); for (auto& p : nb) checkKd += p.first; }
    auto t1 = std::chrono::high_resolution_clock::now();
    std::vector<std::pair<double, int>> top;
    for (int i = 0; i < NQ; ++i) {
        const float* q = &s.xyz[3 * qidx[i]];
        std::priority_queue<std::pair<double, int>> heap;
        for (int j = 0; j < N; ++j) {
            double dd = KdTree::d2(q, &s.xyz[3 * j]);
            if ((int)heap.size() < K + 1) heap.push({ dd, j });
            else if (dd < heap.top().first) { heap.pop(); heap.push({ dd, j }); }
        }
        while (!heap.empty()) { checkBf += heap.top().first; heap.pop(); }
    }
    auto t2 = std::chrono::high_resolution_clock::now();
    double msKd = std::chrono::duration<double, std::milli>(t1 - t0).count();
    double msBf = std::chrono::duration<double, std::milli>(t2 - t1).count();
    std::printf("[计时] %d 次 %d-NN: KdTree %.1f ms, 暴力 %.1f ms, 加速 %.1fx (结果校验 %s)\n",
                NQ, K, msKd, msBf, msBf / msKd, std::fabs(checkKd - checkBf) < 1e-3 ? "一致" : "不一致");

    // ---------- 4. 统计离群点剔除（SOR, k=8, μ+2σ） ----------
    std::vector<double> meanD(N);
    double sum = 0, sum2 = 0;
    for (int i = 0; i < N; ++i) {
        kd.knn(&s.xyz[3 * i], K + 1, &nb);
        double sd = 0; int c = 0;
        for (auto& p : nb) { if (p.second == i) continue; sd += std::sqrt(p.first); if (++c == K) break; }
        meanD[i] = sd / c; sum += meanD[i]; sum2 += meanD[i] * meanD[i];
    }
    double mu = sum / N, sigma = std::sqrt(std::max(0.0, sum2 / N - mu * mu));
    double thr = mu + 2.0 * sigma;
    std::vector<char> keep(N, 1); std::vector<int> removed;
    int caught = 0;
    for (int i = 0; i < N; ++i)
        if (meanD[i] > thr) { keep[i] = 0; removed.push_back(i); if (s.outlier[i]) ++caught; }
    std::printf("[SOR ] k=%d 邻均距 μ=%.4f σ=%.4f, 阈值 μ+2σ=%.4fmm\n", K, mu, sigma, thr);
    std::printf("[SOR ] 剔除 %d 点, 其中真飞点 %d/%d (查全 %.1f%%), 误剔表面 %d\n",
                (int)removed.size(), caught, nOut, 100.0 * caught / nOut, (int)removed.size() - caught);
    if (!renderTop(s, keep, zminSurf, zmaxSurf, "cloud_cleaned", &removed)) return 1;
    std::printf("[图  ] cloud_cleaned.png（清理后顶视，红点=被剔除飞点）\n");

    // ---------- SDK 对照（子进程探针） ----------
    std::printf("---- SDK 3D 模块探针（独立子进程，崩溃不影响以上手写结果）----\n");
    struct { const char* tag; const char* name; } probes[3] = {
        { "probe_kdtree", "Sci3DKdTree" }, { "probe_convert", "SciSv3DDataConvert" }, { "probe_clean", "SciSv3DClean" } };
    for (auto& p : probes) {
        int rc = runProbe(exe, p.tag);
        if (rc != 0) std::printf("[SDK ] %s 探针异常退出 (0x%08X)——本机模块缺陷\n", p.name, (unsigned)rc);
    }

    std::printf("CH37 EXAMPLE OK  N=%d 飞点=%d 2.5D存活=%d KdTree加速=%.1fx SOR剔除=%d(真飞点%d)\n",
                N, nOut, occupied, msBf / msKd, (int)removed.size(), caught);
    return 0;
}
