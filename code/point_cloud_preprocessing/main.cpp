#pragma warning(disable : 4828) // SDK 头文件为 GBK 编码，屏蔽 /utf-8 下的字符集警告
#pragma warning(disable : 4005) // 多个 3D 模块头各自重定义 SCI_DLL_EXPORTS
#include "SciData.h"
#include "Sci3DData.h"
#include "SciSv3DFilter.h"
#include "SciSv3DMorphology.h"
#include "SciSv3DSampling.h"
#include "SciSv3DThreshold.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <random>
#include <vector>

// ============================================================
// 第 38 章 点云预处理：以 2.5D 距离图像（高度图）为载体
//   合成含噪表面 → 3D 滤波(中值 vs 高斯) → 3D 形态学补洞
//   → 3D 体素下采样 → 3D 高度阈值分割。
// 多数 SciSv 3D 模块在 SciRangeImage（深度图）上工作，故主线
// 用手写、NaN 感知的确定性实现产出全部图与数字；SDK 各 3D 模块
// 放进子进程探针记录其返回码/可用性（本机偶发 0xC0000005）。
// 高度以微米(μm)编码，深度图计数 0 表示无效点(掉点/空洞)。
// ============================================================

static const int W = 320, H = 240;        // 距离图尺寸（76800 像素）
static const double RESXY = 0.1;           // 横向分辨率 mm/px
static const double HOLE_RATE = 0.05;      // 掉点率（无效像素）
static const double SPIKE_RATE = 0.003;    // 尖刺伪影率（叠加在掉点之后）
static const double NOISE_SIGMA = 5.0;     // 高度高斯噪声 σ(μm)
static const double SEG_THRESH = 1200.0;   // 分割高度阈值(μm)：分离凸台与基面
static const double VOXEL = 0.4;           // 体素边长(mm)
static const double NaNv = -1e9;           // 无效高度哨兵

// ---------- 真实表面（无噪，μm）：带坡度基面 + 凸台 + 凹槽 ----------
static bool inPad(int x, int y)   { return y >= 60 && y < 140 && x >= 80  && x < 170; }
static bool inGroove(int x, int y){ return y >= 40 && y < 200 && x >= 210 && x < 245; }
static double trueH(int x, int y) {
    double h = 1000.0 + 0.15 * x; // 基面 + 沿 x 的缓坡（0..~48μm）
    if (inPad(x, y)) h += 400.0;  // 凸台 +400μm
    if (inGroove(x, y)) h -= 300.0; // 凹槽 -300μm
    return h;
}

// ---------- 距离图渲染工具：高度图 → 8U 灰度可视化 ----------
static bool saveHeight(const std::vector<double>& h, const char* name) {
    std::vector<unsigned char> g((size_t)W * H);
    for (size_t i = 0; i < h.size(); ++i) {
        if (h[i] <= NaNv / 2) { g[i] = 0; continue; } // 无效：黑
        double t = (h[i] - 650.0) / (1500.0 - 650.0);  // [650,1500]μm -> [40,255]
        g[i] = (unsigned char)std::min(255.0, std::max(40.0, 40.0 + t * 215.0));
    }
    SciImage img(g.data(), W, H, W, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\point_cloud_preprocessing\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); return false; }
    return true;
}

struct Canvas {
    int w, h; std::vector<unsigned char> buf; // BGR
    Canvas(int w_, int h_) : w(w_), h(h_), buf((size_t)w_ * h_ * 3, 255) {}
    void set(int x, int y, int b, int g, int r) {
        if (x < 0 || y < 0 || x >= w || y >= h) return;
        unsigned char* p = &buf[((size_t)y * w + x) * 3];
        p[0] = (unsigned char)b; p[1] = (unsigned char)g; p[2] = (unsigned char)r;
    }
    bool save(const char* name) {
        SciImage img(buf.data(), w * 3, h, w, 3, SCI_IMAGE_8U);
        char path[512];
        std::snprintf(path, sizeof(path), "..\\..\\figures\\point_cloud_preprocessing\\%s.png", name);
        if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); return false; }
        return true;
    }
};
// 把高度图画成灰度底（无效=深蓝），可叠加彩色掩膜
static Canvas heightCanvas(const std::vector<double>& h) {
    Canvas c(W, H);
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
            double v = h[(size_t)y * W + x];
            if (v <= NaNv / 2) { c.set(x, y, 90, 30, 20); continue; } // 无效：暗蓝
            double t = (v - 650.0) / (1500.0 - 650.0);
            int g = (int)std::min(255.0, std::max(40.0, 40.0 + t * 215.0));
            c.set(x, y, g, g, g);
        }
    return c;
}

// ---------- 合成距离图（μm 高度 + 噪声 + 掉点 + 尖刺） ----------
// 返回 ushort 计数(=μm，0 表示无效)；同时回填 double 高度与有效掩膜。
static std::vector<unsigned short> synth(std::vector<double>& h, int& nHole, int& nSpike) {
    std::vector<unsigned short> buf((size_t)W * H, 0);
    h.assign((size_t)W * H, NaNv);
    nHole = 0; nSpike = 0;
    std::mt19937 rng(7);
    std::normal_distribution<double> g(0.0, NOISE_SIGMA);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
            double val = trueH(x, y) + g(rng);
            double r = u(rng);
            unsigned short c;
            if (r < HOLE_RATE) { c = 0; ++nHole; }                    // 掉点：无效
            else if (r < HOLE_RATE + SPIKE_RATE) {                    // 尖刺：+600μm
                val += 600.0; c = (unsigned short)(val + 0.5); ++nSpike;
            } else c = (unsigned short)(val + 0.5);
            buf[(size_t)y * W + x] = c;
            h[(size_t)y * W + x] = (c == 0) ? NaNv : (double)c;
        }
    return buf;
}

static bool valid(double v) { return v > NaNv / 2; }

// 平坦基面子区(行[200,230)×列[20,70))内相对真值平面的高度 RMS（μm）
static double flatRMS(const std::vector<double>& h, int* nOut = nullptr) {
    double s = 0; int n = 0;
    for (int y = 200; y < 230; ++y)
        for (int x = 20; x < 70; ++x) {
            double v = h[(size_t)y * W + x];
            if (!valid(v)) continue;
            double e = v - trueH(x, y); s += e * e; ++n;
        }
    if (nOut) *nOut = n;
    return n ? std::sqrt(s / n) : -1.0;
}
// 尖刺残留计数：有效像素中 |测得-真值| > 200μm
static int spikeCount(const std::vector<double>& h) {
    int n = 0;
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
            double v = h[(size_t)y * W + x];
            if (valid(v) && std::fabs(v - trueH(x, y)) > 200.0) ++n;
        }
    return n;
}
static int invalidCount(const std::vector<double>& h) {
    int n = 0; for (double v : h) if (!valid(v)) ++n; return n;
}

// ---------- 手写 NaN 感知滤波 ----------
// 中值：中心无效则保持无效；中心有效则取 3x3 内有效值中位数（压尖刺、保边）
static std::vector<double> medianNaN(const std::vector<double>& h, int K) {
    std::vector<double> out(h.size(), NaNv);
    int r = K / 2;
    std::vector<double> w; w.reserve((size_t)K * K);
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
            if (!valid(h[(size_t)y * W + x])) continue;
            w.clear();
            for (int dy = -r; dy <= r; ++dy)
                for (int dx = -r; dx <= r; ++dx) {
                    int xx = x + dx, yy = y + dy;
                    if (xx < 0 || yy < 0 || xx >= W || yy >= H) continue;
                    double v = h[(size_t)yy * W + xx];
                    if (valid(v)) w.push_back(v);
                }
            std::sort(w.begin(), w.end());
            out[(size_t)y * W + x] = w[w.size() / 2];
        }
    return out;
}
// 高斯：3x3 二项核 [1 2 1;2 4 2;1 2 1]，仅对有效邻点加权并归一（平滑随机噪声）
static std::vector<double> gaussNaN(const std::vector<double>& h) {
    static const double k[3][3] = { {1, 2, 1}, {2, 4, 2}, {1, 2, 1} };
    std::vector<double> out(h.size(), NaNv);
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
            if (!valid(h[(size_t)y * W + x])) continue;
            double sw = 0, sv = 0;
            for (int dy = -1; dy <= 1; ++dy)
                for (int dx = -1; dx <= 1; ++dx) {
                    int xx = x + dx, yy = y + dy;
                    if (xx < 0 || yy < 0 || xx >= W || yy >= H) continue;
                    double v = h[(size_t)yy * W + xx];
                    if (!valid(v)) continue;
                    double wt = k[dy + 1][dx + 1]; sw += wt; sv += wt * v;
                }
            out[(size_t)y * W + x] = sv / sw;
        }
    return out;
}

// ---------- 手写形态学闭运算补洞（NaN 填充，膨胀型） ----------
// 迭代：对无效像素，若 8 邻域有效点 >=minN，则填为有效邻点中位数；
// 等价对有效区先膨胀再约束，填掉孤立小洞而保留大面积缺失。返回填充数。
static std::vector<double> closeHoles(const std::vector<double>& h, int iters, int minN, int& filled) {
    std::vector<double> cur = h; filled = 0;
    std::vector<double> w;
    for (int it = 0; it < iters; ++it) {
        std::vector<double> nxt = cur;
        for (int y = 0; y < H; ++y)
            for (int x = 0; x < W; ++x) {
                if (valid(cur[(size_t)y * W + x])) continue;
                w.clear();
                for (int dy = -1; dy <= 1; ++dy)
                    for (int dx = -1; dx <= 1; ++dx) {
                        if (!dx && !dy) continue;
                        int xx = x + dx, yy = y + dy;
                        if (xx < 0 || yy < 0 || xx >= W || yy >= H) continue;
                        double v = cur[(size_t)yy * W + xx];
                        if (valid(v)) w.push_back(v);
                    }
                if ((int)w.size() >= minN) {
                    std::sort(w.begin(), w.end());
                    nxt[(size_t)y * W + x] = w[w.size() / 2]; ++filled;
                }
            }
        cur.swap(nxt);
    }
    return cur;
}

// ---------- 手写 3D 体素栅格下采样 ----------
// 每个有效像素映射为 3D 点 (x*resXY, y*resXY, h*0.001) mm；按体素键保留质心。
struct Vox { double sx, sy, sz; int n; int rx, ry; };
static int voxelDownsample(const std::vector<double>& h, double L,
                           std::vector<std::pair<int,int>>& keepPix, int& inCount) {
    std::map<long long, Vox> grid;
    inCount = 0;
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
            double v = h[(size_t)y * W + x];
            if (!valid(v)) continue;
            ++inCount;
            double X = x * RESXY, Y = y * RESXY, Z = v * 0.001;
            long long ix = (long long)std::floor(X / L);
            long long iy = (long long)std::floor(Y / L);
            long long iz = (long long)std::floor(Z / L);
            long long key = (ix * 100003LL + iy) * 100003LL + iz;
            Vox& g = grid[key];
            if (g.n == 0) { g.rx = x; g.ry = y; }
            g.sx += X; g.sy += Y; g.sz += Z; ++g.n;
        }
    keepPix.clear();
    for (auto& kv : grid) keepPix.push_back({ kv.second.rx, kv.second.ry });
    return (int)grid.size();
}

// ============================================================
// 子进程探针：在隔离进程中调用 4 个 SDK 3D 模块，记录返回码/可用性。
// 本机 3D 模块偶发 0xC0000005（堆布局相关），隔离以免拖垮主示例。
// ============================================================
static int countRegion(SciRegion& reg) {
    SciVarArray rows, cb, ce; reg.GetRegionRuns(&rows, &cb, &ce);
    int n = 0;
    for (int i = 0; i < cb.Length(); ++i) n += ce[i].I() - cb[i].I() + 1;
    return n;
}
static int runSdkProbe() {
    std::setvbuf(stdout, NULL, _IONBF, 0);
    std::vector<double> h; int nHole, nSpike;
    std::vector<unsigned short> buf = synth(h, nHole, nSpike); // 与主进程同种子，逐字节一致
    SciRangeImage src(buf.data(), W, H, W * (int)sizeof(unsigned short), SCI_DATA_USHORT,
                      1.0, 65000.0, 0.001, 0.0, RESXY, 0.0, RESXY, 0.0);
    SciROI roi; SciPoint tl(0, 0), br(W, H); roi.GenRect1(tl, br);

    SCIMV::SciSv3DFilter f;
    SciRangeImage med; long rcM = f.Median(src, roi, &med, 3, 3);
    std::printf("[SDK FILTER ] Median  rc=%ld out=%dx%d\n", rcM, med.Width(), med.Height());
    SciRangeImage gau; long rcG = f.Gaussian(src, roi, &gau, 3, 3);
    std::printf("[SDK FILTER ] Gaussian rc=%ld out=%dx%d\n", rcG, gau.Width(), gau.Height());

    SCIMV::SciSv3DMorphology m;
    SciRangeImage cl; long rcC = m.Close((rcM == 0 ? med : src), roi, 3, 3, 1, -1, -1, &cl);
    int invAfter = 0;
    if (rcC == 0) for (int y = 0; y < H; ++y) for (int x = 0; x < W; ++x) if (cl.GetValue(y, x) <= 0) ++invAfter;
    std::printf("[SDK MORPH  ] Close   rc=%ld out=%dx%d invalidAfter=%d\n", rcC, cl.Width(), cl.Height(), invAfter);

    SCIMV::SciSv3DThreshold t;
    SciImage dimg; SciRegion dreg;
    long rcT = t.ManualThreshold((rcC == 0 ? cl : src), roi, 0, SEG_THRESH, 65000.0, true, &dimg, &dreg);
    int regCnt = (rcT == 0) ? countRegion(dreg) : -1;
    std::printf("[SDK THRESH ] Manual  rc=%ld regionArea=%d\n", rcT, regCnt);

    // 点云体素采样（深度图 Sampling 重载本机返回 123403001，改走点云 VoxelSampling）
    SCIMV::SciSv3DSampling s;
    SciVector3dArray pts;
    for (int y = 0; y < H; ++y) for (int x = 0; x < W; ++x) {
        double v = (rcC == 0) ? cl.GetValue(y, x) : (double)buf[(size_t)y * W + x];
        if (v <= 0) continue;
        SciVector3d vv((float)(x * RESXY), (float)(y * RESXY), (float)(v * 0.001));
        pts.Append(vv);
    }
    SciColorArray nc; SciVector3dArray nn; SciPointCloud pc(pts, nc, nn);
    Sci3DROI roi3d; SciPointCloud dpc;
    long rcS = s.VoxelSampling(pc, roi3d, VOXEL, 0, 1, &dpc);
    std::printf("[SDK SAMPLE ] VoxelSampling rc=%ld in=%d out=%d\n", rcS, pc.Length(), rcS == 0 ? dpc.Length() : -1);
    std::printf("PROBE OK\n");
    return 0;
}

int main(int argc, char** argv) {
    std::setvbuf(stdout, NULL, _IONBF, 0);
    if (argc > 1 && std::strcmp(argv[1], "sdkprobe") == 0) return runSdkProbe();
    const char* exePath = argv[0];
    std::printf("=== CH38 点云预处理（距离图/2.5D 高度图） ===\n");

    // ---------- 1. 合成含噪距离图 ----------
    std::vector<double> h0; int nHole, nSpike;
    std::vector<unsigned short> buf = synth(h0, nHole, nSpike);
    if (!saveHeight(h0, "range_raw")) return 1;
    std::printf("[合成] %dx%d=%d 像素, 基面1000μm+坡度+凸台(+400)+凹槽(-300)\n", W, H, W * H);
    std::printf("       高度噪声 σ=%.0fμm, 掉点 %d (%.1f%%, 无效), 尖刺 %d\n",
                NOISE_SIGMA, nHole, 100.0 * nHole / (W * H), nSpike);
    {
        int n; double rms = flatRMS(h0, &n);
        std::printf("[合成] 平坦区(%d 有效) 相对真值 RMS=%.3fμm（尖刺污染抬高）, 尖刺残留=%d\n",
                    n, rms, spikeCount(h0));
    }
    // 同一数据装入 SDK 的 SciRangeImage 并存 16bit PNG（演示 3D 数据载体）
    {
        SciRangeImage ri(buf.data(), W, H, W * (int)sizeof(unsigned short), SCI_DATA_USHORT,
                         1.0, 65000.0, 0.001, 0.0, RESXY, 0.0, RESXY, 0.0);
        if (ri.Save("out\\range_raw_sci.png"))
            std::printf("[合成] SciRangeImage(%dx%d, resZ=%.3fmm) 已存 out\\range_raw_sci.png\n",
                        ri.Width(), ri.Height(), ri.ResolutionZ());
    }

    // ---------- 2. 3D 滤波：中值(压尖刺) vs 高斯(平噪声) ----------
    std::vector<double> hMed = medianNaN(h0, 3);
    std::vector<double> hGau = gaussNaN(h0);
    std::vector<double> hMG = gaussNaN(hMed);
    int nf;
    double rmsRaw = flatRMS(h0, &nf), rmsMed = flatRMS(hMed), rmsGau = flatRMS(hGau), rmsMG = flatRMS(hMG);
    std::printf("[滤波] 平坦区高度 RMS(μm): 原始 %.3f -> 中值 %.3f, 高斯 %.3f, 中值+高斯 %.3f\n",
                rmsRaw, rmsMed, rmsGau, rmsMG);
    std::printf("[滤波] 尖刺残留: 原始 %d -> 中值 %d, 高斯 %d  —— 中值剔除尖刺, 高斯把尖刺抹成鼓包\n",
                spikeCount(h0), spikeCount(hMed), spikeCount(hGau));
    if (!saveHeight(hMG, "range_filtered")) return 1;
    // 三联对比图：原始 | 中值 | 高斯（横向拼接）
    {
        Canvas c(W * 3 + 4, H);
        for (int i = 0; i < c.w * c.h * 3; ++i) c.buf[i] = 60;
        auto blit = [&](const std::vector<double>& hh, int ox) {
            for (int y = 0; y < H; ++y) for (int x = 0; x < W; ++x) {
                double v = hh[(size_t)y * W + x];
                int g = (v <= NaNv / 2) ? 0 : (int)std::min(255.0, std::max(40.0, 40.0 + (v - 650.0) / 850.0 * 215.0));
                c.set(ox + x, y, g, g, g);
            }
        };
        blit(h0, 0); blit(hMed, W + 2); blit(hGau, W * 2 + 4);
        if (!c.save("range_filter_compare")) return 1;
    }

    // ---------- 3. 3D 形态学：闭运算补无效小洞 ----------
    int filled; std::vector<double> hClose = closeHoles(hMed, 2, 4, filled);
    int invBefore = invalidCount(hMed), invAfter = invalidCount(hClose);
    std::printf("[形态] 闭运算补洞: 无效像素 %d -> %d (填充 %d 个空洞, 残留多为大缺失/边缘)\n",
                invBefore, invAfter, invBefore - invAfter);
    if (!saveHeight(hClose, "range_morph")) return 1;

    // ---------- 4. 3D 采样：体素栅格下采样 ----------
    std::vector<std::pair<int,int>> keep; int inCount;
    int outCount = voxelDownsample(hClose, VOXEL, keep, inCount);
    std::printf("[采样] 体素下采样(边长 %.1fmm): %d 点 -> %d 点 (压缩 %.1fx)\n",
                VOXEL, inCount, outCount, inCount / (double)outCount);
    std::printf("       平坦区每体素塌缩为 1 点(几乎不丢信息); 凸台/凹槽跨 Z 体素故结构保留\n");
    {
        Canvas c(W, H);
        for (int i = 0; i < c.w * c.h * 3; ++i) c.buf[i] = 245; // 浅灰底
        for (auto& p : keep) {
            double v = hClose[(size_t)p.second * W + p.first];
            int g = (int)std::min(255.0, std::max(0.0, (v - 650.0) / 850.0 * 255.0));
            c.set(p.first, p.second, g, g, g);
        }
        if (!c.save("range_downsampled")) return 1;
    }

    // ---------- 5. 3D 阈值分割：按高度分离凸台与基面 ----------
    int seg = 0, gtPad = 0, inter = 0, falsePos = 0;
    std::vector<unsigned char> mask((size_t)W * H, 0);
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
            double v = hClose[(size_t)y * W + x];
            bool gt = inPad(x, y);
            if (gt) ++gtPad;
            if (valid(v) && v > SEG_THRESH) {
                mask[(size_t)y * W + x] = 1; ++seg;
                if (gt) ++inter; else ++falsePos;
            }
        }
    double iou = inter / (double)(seg + gtPad - inter);
    std::printf("[分割] 高度>%.0fμm 判为凸台: 分割 %d 像素 vs GT 凸台 %d 像素\n", SEG_THRESH, seg, gtPad);
    std::printf("       命中 %d, 误检 %d, 漏检 %d, IoU=%.4f\n", inter, falsePos, gtPad - inter, iou);
    {
        Canvas c = heightCanvas(hClose);
        for (int y = 0; y < H; ++y)
            for (int x = 0; x < W; ++x)
                if (mask[(size_t)y * W + x]) { // 凸台掩膜：绿色叠加
                    unsigned char* p = &c.buf[((size_t)y * W + x) * 3];
                    p[0] = (unsigned char)(p[0] / 3); p[1] = 230; p[2] = (unsigned char)(p[2] / 3);
                }
        if (!c.save("range_segmented")) return 1;
    }

    // ---------- 6. SDK 3D 模块子进程探针 ----------
    std::printf("---- SDK 3D 模块探针（子进程隔离）----\n");
    {
        char cmd[600];
        std::snprintf(cmd, sizeof(cmd), "\"%s\" sdkprobe", exePath);
        int rc = std::system(cmd);
        if (rc != 0)
            std::printf("[SDK] 探针子进程异常退出 (0x%08X)——3D 模块偶发访问违例, 主线结果取上面的手写实现\n",
                        (unsigned)rc);
    }

    std::printf("---- 汇总 ----\n");
    std::printf("滤波 RMS(μm): 原始 %.2f / 中值 %.2f / 高斯 %.2f / 中值+高斯 %.2f\n", rmsRaw, rmsMed, rmsGau, rmsMG);
    std::printf("补洞: %d->%d (填 %d); 下采样: %d->%d (%.1fx); 分割: %d vs GT %d (IoU %.3f)\n",
                invBefore, invAfter, invBefore - invAfter, inCount, outCount, inCount / (double)outCount,
                seg, gtPad, iou);
    std::printf("CH38 EXAMPLE OK\n");
    return 0;
}
