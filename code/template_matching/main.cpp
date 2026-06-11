#pragma warning(disable:4828) // SDK 头文件为 GBK 编码
#include "SciData.h"
#include "SciSvGreyMatch.h"
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>

static const int W = 480, H = 360;  // 搜索图尺寸
static const int T = 60;            // 模板边长
static const double PI = 3.14159265358979;

// ---- 模板形状：不对称 L 形支架（连续定义，旋转渲染无插值伪影）----
// 竖臂 + 横臂（亮 200，背景 70），竖臂带通孔（暗），横臂带定位柱（亮 245）
static double shapeVal(double u, double v) {
    if (u < 0 || u >= T || v < 0 || v >= T) return -1.0; // 模板外
    double g = 70.0;
    bool varm = (u >= 8 && u < 24 && v >= 6 && v < 54);   // 竖臂
    bool harm = (u >= 8 && u < 52 && v >= 38 && v < 54);  // 横臂
    if (varm || harm) g = 200.0;
    double dx = u - 16.0, dy = v - 18.0;
    if (dx * dx + dy * dy < 25.0) g = 70.0;               // 通孔 r=5
    dx = u - 42.0; dy = v - 46.0;
    if (dx * dx + dy * dy < 16.0) g = 245.0;              // 定位柱 r=4
    return g;
}

// 把模板按角度 angleDeg 旋转后渲染到场景（绕模板中心 (30,30) 旋转，中心落在 (cx,cy)）
static void renderInstance(std::vector<unsigned char>& img, double cx, double cy, double angleDeg) {
    double a = angleDeg * PI / 180.0, ca = std::cos(a), sa = std::sin(a);
    for (int y = (int)cy - 45; y <= (int)cy + 45; ++y)
        for (int x = (int)cx - 45; x <= (int)cx + 45; ++x) {
            if (x < 0 || x >= W || y < 0 || y >= H) continue;
            double dx = x - cx, dy = y - cy;
            double u = 30.0 + ca * dx + sa * dy;   // 逆旋转回模板坐标
            double v = 30.0 - sa * dx + ca * dy;
            double g = shapeVal(u, v);
            if (g >= 0) img[y * W + x] = (unsigned char)(g + 0.5);
        }
}

// 真值：三个实例（中心 x, y, 角度, 增益）
static const double GT[3][4] = {
    { 100.0, 100.0,  0.0, 1.0 },   // 0 原样
    { 340.0, 110.0, 10.0, 1.0 },   // 1 旋转 10 度
    { 170.0, 255.0,  0.0, 0.7 },   // 2 局部照度 70%（线性增益）
};

static std::vector<unsigned char> makeScene() {
    std::vector<unsigned char> img(W * H, 70);
    for (int i = 0; i < 3; ++i) renderInstance(img, GT[i][0], GT[i][1], GT[i][2]);
    // 实例 2 周围 80x80 区域整体乘 0.7：窗口内是纯线性照度变化（NCC 不变性条件）
    for (int y = (int)GT[2][1] - 40; y < (int)GT[2][1] + 40; ++y)
        for (int x = (int)GT[2][0] - 40; x < (int)GT[2][0] + 40; ++x)
            img[y * W + x] = (unsigned char)(img[y * W + x] * 0.7 + 0.5);
    // 干扰形状（亮度与零件相同，但形状不同）
    for (int y = 268; y < 292; ++y)
        for (int x = 370; x < 410; ++x) img[y * W + x] = 200;           // 矩形块
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
            double dx = x - 70.0, dy = y - 290.0;
            if (dx * dx + dy * dy < 18.0 * 18.0) img[y * W + x] = 200;  // 圆盘
            dx = x - 220.0; dy = y - 40.0;
            if (dx * dx + dy * dy < 10.0 * 10.0) img[y * W + x] = 245;  // 亮斑
        }
    for (int y = 190; y < 330; ++y)
        for (int x = 240; x < 248; ++x) img[y * W + x] = 200;           // 竖条
    // 高斯噪声 sigma=6（固定种子保证可复现）
    std::mt19937 rng(7);
    std::normal_distribution<double> noise(0.0, 6.0);
    for (auto& p : img) {
        int v = (int)(p + noise(rng) + 0.5);
        p = (unsigned char)(v < 0 ? 0 : (v > 255 ? 255 : v));
    }
    return img;
}

static void saveImg(const std::vector<unsigned char>& buf, int w, int h, const char* name) {
    SciImage img(const_cast<unsigned char*>(buf.data()), w, h, w, 1, SCI_IMAGE_8U);
    char path[512];
    // 假定从 code/<章名>/ 运行：向上两级到仓库根
    std::snprintf(path, sizeof(path), "..\\..\\figures\\template_matching\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

static void drawCross(std::vector<unsigned char>& buf, double x, double y, unsigned char val) {
    int cx = (int)(x + 0.5), cy = (int)(y + 0.5);
    for (int d = -5; d <= 5; ++d) {
        if (cx + d >= 0 && cx + d < W && cy >= 0 && cy < H) buf[cy * W + cx + d] = val;
        if (cy + d >= 0 && cy + d < H && cx >= 0 && cx < W) buf[(cy + d) * W + cx] = val;
    }
}

// 在 (cx,cy) 处画按 angleDeg 旋转的 60x60 方框（与渲染同一旋转约定）
static void drawBox(std::vector<unsigned char>& buf, double cx, double cy, double angleDeg, unsigned char val) {
    double a = angleDeg * PI / 180.0, ca = std::cos(a), sa = std::sin(a);
    const double cor[4][2] = { {-30,-30}, {30,-30}, {30,30}, {-30,30} };
    for (int e = 0; e < 4; ++e) {
        double x0 = cor[e][0], y0 = cor[e][1], x1 = cor[(e + 1) % 4][0], y1 = cor[(e + 1) % 4][1];
        for (int t = 0; t <= 240; ++t) {
            double u = x0 + (x1 - x0) * t / 240.0, v = y0 + (y1 - y0) * t / 240.0;
            int x = (int)(cx + ca * u - sa * v + 0.5), y = (int)(cy + sa * u + ca * v + 0.5);
            if (x >= 0 && x < W && y >= 0 && y < H) buf[y * W + x] = val;
        }
    }
}

// ---- 手写 NCC / SSD（模板匹配的数学本体）----
struct Templ {
    int tw, th;
    std::vector<double> tz; // 零均值模板
    double norm;            // sqrt(sum tz^2)
};

static Templ makeTempl(const std::vector<unsigned char>& t, int tw, int th) {
    Templ m; m.tw = tw; m.th = th; m.tz.resize((size_t)tw * th);
    double mean = 0;
    for (int i = 0; i < tw * th; ++i) mean += t[i];
    mean /= tw * th;
    double s2 = 0;
    for (int i = 0; i < tw * th; ++i) { m.tz[i] = t[i] - mean; s2 += m.tz[i] * m.tz[i]; }
    m.norm = std::sqrt(s2);
    return m;
}

// 窗口左上角 (x0,y0) 处的归一化互相关（窗口均值/方差在线计算）
static double nccAt(const std::vector<unsigned char>& img, int iw, int x0, int y0, const Templ& m) {
    double sum = 0, sum2 = 0, dot = 0;
    for (int v = 0; v < m.th; ++v)
        for (int u = 0; u < m.tw; ++u) {
            double p = img[(size_t)(y0 + v) * iw + x0 + u];
            sum += p; sum2 += p * p; dot += p * m.tz[(size_t)v * m.tw + u];
        }
    double n = (double)m.tw * m.th;
    double var = sum2 - sum * sum / n;
    if (var <= 1e-9 || m.norm <= 1e-9) return 0.0;
    return dot / (std::sqrt(var) * m.norm); // sum tz = 0，dot 即协方差*n
}

static double ssdAt(const std::vector<unsigned char>& img, int iw, int x0, int y0,
                    const std::vector<unsigned char>& t, int tw, int th) {
    double s = 0;
    for (int v = 0; v < th; ++v)
        for (int u = 0; u < tw; ++u) {
            double d = (double)img[(size_t)(y0 + v) * iw + x0 + u] - t[(size_t)v * tw + u];
            s += d * d;
        }
    return s;
}

struct Peak { int x, y; double s; };

// 从得分图取 k 个峰（非极大值抑制半径 radius）
static std::vector<Peak> topPeaks(std::vector<float> map, int mw, int mh, int k, int radius) {
    std::vector<Peak> peaks;
    for (int i = 0; i < k; ++i) {
        int best = -1; double bs = -1e30;
        for (int j = 0; j < mw * mh; ++j)
            if (map[j] > bs) { bs = map[j]; best = j; }
        if (best < 0) break;
        Peak p; p.x = best % mw; p.y = best / mw; p.s = bs;
        peaks.push_back(p);
        for (int y = p.y - radius; y <= p.y + radius; ++y)
            for (int x = p.x - radius; x <= p.x + radius; ++x)
                if (x >= 0 && x < mw && y >= 0 && y < mh) map[(size_t)y * mw + x] = -1e30f;
    }
    return peaks;
}

// 2x2 均值降采样（金字塔一层）
static std::vector<unsigned char> down2(const std::vector<unsigned char>& img, int w, int h) {
    int w2 = w / 2, h2 = h / 2;
    std::vector<unsigned char> out((size_t)w2 * h2);
    for (int y = 0; y < h2; ++y)
        for (int x = 0; x < w2; ++x) {
            int s = img[(size_t)2 * y * w + 2 * x] + img[(size_t)2 * y * w + 2 * x + 1]
                  + img[((size_t)2 * y + 1) * w + 2 * x] + img[((size_t)2 * y + 1) * w + 2 * x + 1];
            out[(size_t)y * w2 + x] = (unsigned char)((s + 2) / 4);
        }
    return out;
}

int main() {
    // ---- 1. 合成模板与场景 ----
    std::vector<unsigned char> tbuf((size_t)T * T);
    for (int v = 0; v < T; ++v)
        for (int u = 0; u < T; ++u)
            tbuf[(size_t)v * T + u] = (unsigned char)(shapeVal(u + 0.5, v + 0.5) + 0.5);
    saveImg(tbuf, T, T, "template");
    auto buf = makeScene();
    saveImg(buf, W, H, "scene");

    // ---- 2. SDK 灰度匹配：训练 + 搜索（角度范围 -20..+20，步长 1 度）----
    SciImage tmplImg(tbuf.data(), T, T, T, 1, SCI_IMAGE_8U);
    SciROI mask;
    SciPoint mtl(0, 0), mbr(T, T);          // GenRect1 右下角为排他端点
    mask.GenRect1(mtl, mbr);
    SCIMV::SciSvGreyMatch gm;
    int autoLevel = -1;
    long rc = gm.GetGreyAutoPyramidLevel(tmplImg, mask, &autoLevel);
    std::printf("GetGreyAutoPyramidLevel rc=%ld level=%d\n", rc, autoLevel);
    SciMatchModel model;
    rc = gm.CreateGreyImageModel(tmplImg, mask, /*pyramidLevel 自动*/ -1,
                                 /*startAngle*/ -20, /*angleExtent*/ 40, /*angleStep*/ 1, &model);
    std::printf("CreateGreyImageModel rc=%ld\n", rc);
    bool sdkOK = (rc == 0);
    SciPointArray centers; SciVarArray angles, scores;
    if (sdkOK) {
        SciImage sceneImg(buf.data(), W, H, W, 1, SCI_IMAGE_8U);
        SciROI searchROI;
        SciPoint stl(0, 0), sbr(W, H);
        searchROI.GenRect1(stl, sbr);
        rc = gm.FindGreyImageModel(sceneImg, searchROI, model,
                                   /*minScore*/ 50, /*matchCount*/ 3, /*overLapRatio*/ 50,
                                   /*startAngle*/ -20, /*angleExtent*/ 40,
                                   /*interpMethod 双线性*/ 1, /*polarity 使用极性*/ 0,
                                   /*endLevel 匹配到原图层*/ 0, /*clutter*/ 0.0f,
                                   &centers, &angles, &scores);
        std::printf("FindGreyImageModel rc=%ld found=%d\n", rc, centers.Length());
        sdkOK = (rc == 0 && centers.Length() > 0);
    }
    int sdkFound = 0;
    if (sdkOK) {
        auto draw = buf;
        sdkFound = centers.Length();
        for (int i = 0; i < centers.Length(); ++i) {
            double x = centers[i].x, y = centers[i].y;
            // SDK 角度为数学正方向（逆时针为正）；图像坐标系（y 向下）渲染角取反
            double angImg = -angles[i].D(), sc = scores[i].D();
            // 找最近真值实例做对照
            int g = 0; double bd = 1e30;
            for (int j = 0; j < 3; ++j) {
                double d = (x - GT[j][0]) * (x - GT[j][0]) + (y - GT[j][1]) * (y - GT[j][1]);
                if (d < bd) { bd = d; g = j; }
            }
            std::printf("SDK match %d: pos=(%.2f,%.2f) angle=%.2f score=%.1f | GT%d (%.0f,%.0f,%.0f deg gain=%.1f) err=(%.2f,%.2f,%.2f deg)\n",
                        i, x, y, angImg, sc, g, GT[g][0], GT[g][1], GT[g][2], GT[g][3],
                        x - GT[g][0], y - GT[g][1], angImg - GT[g][2]);
            drawCross(draw, x, y, 0);
            drawBox(draw, x, y, angImg, 255);
        }
        saveImg(draw, W, H, "matches");
    } else {
        std::printf("SDK GreyMatch unusable, manual NCC carries the chapter\n");
    }

    // ---- 3. 手写 NCC 全图扫描（步长 1）：得分图 + 计时基准 ----
    Templ tm = makeTempl(tbuf, T, T);
    int mw = W - T + 1, mh = H - T + 1;
    std::vector<float> nccMap((size_t)mw * mh);
    auto t0 = std::chrono::steady_clock::now();
    for (int y = 0; y < mh; ++y)
        for (int x = 0; x < mw; ++x)
            nccMap[(size_t)y * mw + x] = (float)nccAt(buf, W, x, y, tm);
    auto t1 = std::chrono::steady_clock::now();
    double msFull = std::chrono::duration<double, std::milli>(t1 - t0).count();

    std::vector<unsigned char> nccVis((size_t)mw * mh);
    for (size_t i = 0; i < nccMap.size(); ++i) {
        double v = nccMap[i] * 255.0;
        nccVis[i] = (unsigned char)(v < 0 ? 0 : (v > 255 ? 255 : v));
    }
    saveImg(nccVis, mw, mh, "score_map");

    auto peaks = topPeaks(nccMap, mw, mh, 3, 30);
    for (size_t i = 0; i < peaks.size(); ++i)
        std::printf("NCC peak %zu: center=(%d,%d) score=%.4f\n",
                    i, peaks[i].x + T / 2, peaks[i].y + T / 2, peaks[i].s);

    // 真值位置处的 NCC 得分（窗口左上角 = 中心 - 30）
    double nccPlain = nccMap[(size_t)((int)GT[0][1] - 30) * mw + ((int)GT[0][0] - 30)];
    double nccRot   = nccMap[(size_t)((int)GT[1][1] - 30) * mw + ((int)GT[1][0] - 30)];
    double nccDim   = nccMap[(size_t)((int)GT[2][1] - 30) * mw + ((int)GT[2][0] - 30)];
    std::printf("NCC at GT: plain=%.4f dim(70%% gain)=%.4f rot10(0-deg templ)=%.4f\n",
                nccPlain, nccDim, nccRot);

    // ---- 4. SSD 对照：同一模板全图扫描，照度变化下失效 ----
    std::vector<float> ssdMap((size_t)mw * mh);
    for (int y = 0; y < mh; ++y)
        for (int x = 0; x < mw; ++x)
            ssdMap[(size_t)y * mw + x] = (float)ssdAt(buf, W, x, y, tbuf, T, T);
    int ssdBest = 0;
    for (int j = 1; j < mw * mh; ++j)
        if (ssdMap[j] < ssdMap[ssdBest]) ssdBest = j;
    double rmsPlain = std::sqrt(ssdMap[(size_t)((int)GT[0][1] - 30) * mw + ((int)GT[0][0] - 30)] / (T * T));
    double rmsDim   = std::sqrt(ssdMap[(size_t)((int)GT[2][1] - 30) * mw + ((int)GT[2][0] - 30)] / (T * T));
    std::printf("SSD best match: center=(%d,%d) rms=%.1f  -> locks onto plain instance\n",
                ssdBest % mw + T / 2, ssdBest / mw + T / 2, std::sqrt(ssdMap[ssdBest] / (T * T)));
    std::printf("SSD rms at GT: plain=%.1f dim=%.1f (x%.1f worse)\n", rmsPlain, rmsDim, rmsDim / rmsPlain);
    // 以原样实例标定的检测阈值（rms<=15）下，SSD 漏检 70%% 亮度实例；NCC 阈值 0.9 两者都检出
    std::printf("Detection @ SSD rms<=15: plain=%s dim=%s | @ NCC>=0.90: plain=%s dim=%s\n",
                rmsPlain <= 15 ? "HIT" : "MISS", rmsDim <= 15 ? "HIT" : "MISS",
                nccPlain >= 0.90 ? "HIT" : "MISS", nccDim >= 0.90 ? "HIT" : "MISS");
    // SSD 得分图可视化（亮 = 误差小）
    std::vector<unsigned char> ssdVis((size_t)mw * mh);
    for (size_t i = 0; i < ssdMap.size(); ++i) {
        double rms = std::sqrt(ssdMap[i] / (T * T));
        double v = 255.0 - 4.0 * rms;
        ssdVis[i] = (unsigned char)(v < 0 ? 0 : (v > 255 ? 255 : v));
    }
    saveImg(ssdVis, mw, mh, "ssd_map");

    // ---- 5. 金字塔加速：2 级粗到精 vs 全分辨率扫描 ----
    t0 = std::chrono::steady_clock::now();
    auto scene1 = down2(buf, W, H);          // 240x180
    auto scene2 = down2(scene1, W / 2, H / 2); // 120x90
    auto tm1 = down2(tbuf, T, T);
    auto tm2 = down2(tm1, T / 2, T / 2);       // 15x15
    Templ tmc = makeTempl(tm2, T / 4, T / 4);
    int cw = W / 4 - T / 4 + 1, ch = H / 4 - T / 4 + 1;
    std::vector<float> coarse((size_t)cw * ch);
    for (int y = 0; y < ch; ++y)
        for (int x = 0; x < cw; ++x)
            coarse[(size_t)y * cw + x] = (float)nccAt(scene2, W / 4, x, y, tmc);
    // 保留 3 个粗候选，各自在原分辨率 ±8 像素窗口内精化，取最高分
    auto cand = topPeaks(coarse, cw, ch, 3, 10);
    int bx = -1, by = -1; double bscore = -2;
    for (auto& c : cand) {
        for (int y = c.y * 4 - 8; y <= c.y * 4 + 8; ++y)
            for (int x = c.x * 4 - 8; x <= c.x * 4 + 8; ++x) {
                if (x < 0 || x >= mw || y < 0 || y >= mh) continue;
                double s = nccAt(buf, W, x, y, tm);
                if (s > bscore) { bscore = s; bx = x; by = y; }
            }
    }
    t1 = std::chrono::steady_clock::now();
    double msPyr = std::chrono::duration<double, std::milli>(t1 - t0).count();
    std::printf("Pyramid: coarse(120x90) top-%zu candidates + refine -> center=(%d,%d) score=%.4f\n",
                cand.size(), bx + T / 2, by + T / 2, bscore);
    std::printf("Timing: full NCC scan=%.0f ms, 2-level pyramid=%.0f ms, speedup=%.0fx, position %s\n",
                msFull, msPyr, msFull / msPyr,
                (bx == peaks[0].x && by == peaks[0].y) ? "identical" : "DIFFERENT");

    std::printf("CH16 EXAMPLE OK (SDK found=%d, NCC plain=%.3f dim=%.3f, SSD rms plain=%.1f dim=%.1f, pyramid %.0fx)\n",
                sdkFound, nccPlain, nccDim, rmsPlain, rmsDim, msFull / msPyr);
    return 0;
}
