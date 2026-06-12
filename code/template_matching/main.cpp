#pragma warning(disable:4828) // SDK 头文件为 GBK 编码
#include "SciData.h"
#include "SciSvGreyMatch.h"
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <string>

static const double PI = 3.14159265358979;

// ---- 真实样图：SMD 铝电解电容（470uF 35V RVT），黑底单通道灰度 1280x960 ----
// 模型图 001（cap_model.jpg）左上角一颗电容（正立姿态）；以其圆形顶面为模板。
// 模板中心与边长（由 001 中该电容亮顶外接框 x[337,551] y[24,238] 量得）。
static const int MCX = 444, MCY = 131;   // 模板中心（模型图坐标）
static const int TS  = 230;              // 模板边长（圆顶直径约 214 px + 黑边）

// 从 SDK 读入的图像取出紧致单通道灰度缓冲
static std::vector<unsigned char> loadGrey(const char* path, int* w, int* h) {
    SciImage img;
    if (!img.ReadImage(path)) { std::printf("ReadImage %s FAILED\n", path); std::exit(2); }
    int iw = img.Width(), ih = img.Height(), step = img.Step(), ch = img.Channels();
    unsigned char* p = img.ImageData();
    std::vector<unsigned char> out((size_t)iw * ih);
    for (int y = 0; y < ih; ++y)
        for (int x = 0; x < iw; ++x) {
            const unsigned char* px = p + (size_t)y * step + (size_t)x * ch;
            out[(size_t)y * iw + x] = (ch == 1) ? px[0]
                : (unsigned char)((px[0] * 76 + px[1] * 150 + px[2] * 30) >> 8); // BGR→Y
        }
    *w = iw; *h = ih;
    std::printf("loaded %s  %dx%d  channels=%d\n", path, iw, ih, ch);
    return out;
}

static void saveImg(const std::vector<unsigned char>& buf, int w, int h, const char* name) {
    SciImage img(const_cast<unsigned char*>(buf.data()), w, h, w, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\template_matching\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

// 裁剪 (cx,cy) 处 ts*ts 的方形模板
static std::vector<unsigned char> crop(const std::vector<unsigned char>& src, int sw, int sh,
                                       int cx, int cy, int ts) {
    std::vector<unsigned char> t((size_t)ts * ts, 0);
    int x0 = cx - ts / 2, y0 = cy - ts / 2;
    for (int v = 0; v < ts; ++v)
        for (int u = 0; u < ts; ++u) {
            int x = x0 + u, y = y0 + v;
            if (x >= 0 && x < sw && y >= 0 && y < sh) t[(size_t)v * ts + u] = src[(size_t)y * sw + x];
        }
    return t;
}

static void drawCross(std::vector<unsigned char>& buf, int w, int h, double x, double y,
                      unsigned char val, int arm) {
    int cx = (int)(x + 0.5), cy = (int)(y + 0.5);
    for (int d = -arm; d <= arm; ++d) {
        if (cx + d >= 0 && cx + d < w && cy >= 0 && cy < h) buf[(size_t)cy * w + cx + d] = val;
        if (cy + d >= 0 && cy + d < h && cx >= 0 && cx < w) buf[(size_t)(cy + d) * w + cx] = val;
    }
}

// 在 (cx,cy) 处画按 angleDeg 旋转的 side*side 方框（图像坐标，y 向下）
static void drawBox(std::vector<unsigned char>& buf, int w, int h, double cx, double cy,
                    double angleDeg, int side, unsigned char val) {
    double a = angleDeg * PI / 180.0, ca = std::cos(a), sa = std::sin(a);
    double hs = side / 2.0;
    const double cor[4][2] = { {-hs,-hs}, {hs,-hs}, {hs,hs}, {-hs,hs} };
    for (int e = 0; e < 4; ++e) {
        double x0 = cor[e][0], y0 = cor[e][1], x1 = cor[(e + 1) % 4][0], y1 = cor[(e + 1) % 4][1];
        int N = side * 2;
        for (int t = 0; t <= N; ++t) {
            double u = x0 + (x1 - x0) * t / N, v = y0 + (y1 - y0) * t / N;
            int x = (int)(cx + ca * u - sa * v + 0.5), y = (int)(cy + sa * u + ca * v + 0.5);
            for (int oy = -1; oy <= 1; ++oy)        // 加粗一像素，便于在大图上看清
                for (int ox = -1; ox <= 1; ++ox) {
                    int xx = x + ox, yy = y + oy;
                    if (xx >= 0 && xx < w && yy >= 0 && yy < h) buf[(size_t)yy * w + xx] = val;
                }
        }
    }
}

// ---- 手写 NCC / SSD（模板匹配的数学本体）----
struct Templ { int tw, th; std::vector<double> tz; double norm; };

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
    return dot / (std::sqrt(var) * m.norm);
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

// 2x2 均值降采样（盒式预滤波 + 抽取，防混叠）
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

// 对一张已找到的实例集合做 SDK 匹配并打印；可选把框/十字画到 draw 上
static int sdkFind(SCIMV::SciSvGreyMatch& gm, SciMatchModel& model,
                   const std::vector<unsigned char>& scene, int w, int h, const char* tag,
                   std::vector<unsigned char>* draw, int boxSide) {
    SciImage sceneImg(const_cast<unsigned char*>(scene.data()), w, h, w, 1, SCI_IMAGE_8U);
    SciROI roi; SciPoint tl(0, 0), br(w, h); roi.GenRect1(tl, br);
    SciPointArray centers; SciVarArray angles, scores;
    long rc = gm.FindGreyImageModel(sceneImg, roi, model,
                                    /*minScore*/ 60, /*matchCount*/ 5, /*overLapRatio*/ 50,
                                    /*startAngle*/ -180, /*angleExtent*/ 360,
                                    /*interpMethod 双线性*/ 1, /*polarity 区分极性*/ 0,
                                    /*endLevel 精化到原图层*/ 0, /*clutter*/ 0.0f,
                                    &centers, &angles, &scores);
    std::printf("[%s] FindGreyImageModel rc=%ld found=%d\n", tag, rc, centers.Length());
    int n = (rc == 0) ? centers.Length() : 0;
    for (int i = 0; i < n; ++i) {
        double x = centers[i].x, y = centers[i].y, ang = angles[i].D(), sc = scores[i].D();
        std::printf("  [%s] match %d: pos=(%.2f,%.2f) angle=%+.2f (SDK CCW+) score=%.2f\n",
                    tag, i, x, y, ang, sc);
        if (draw) {
            drawCross(*draw, w, h, x, y, 255, 14);
            drawBox(*draw, w, h, x, y, -ang, boxSide, 255); // 图像 y 向下，渲染角取反
        }
    }
    return n;
}

int main() {
    // ---- 1. 读模型图，裁剪模板 ----
    int mw = 0, mh = 0;
    auto modelImg = loadGrey("sample\\cap_model.jpg", &mw, &mh);
    auto tbuf = crop(modelImg, mw, mh, MCX, MCY, TS);
    saveImg(tbuf, TS, TS, "template");

    int w = 0, h = 0;
    auto scene = loadGrey("sample\\cap_scene_a.jpg", &w, &h);   // 003：五颗、姿态各异
    saveImg(scene, w, h, "scene");

    // ---- 2. SDK 灰度匹配：训练（全角度 -180..180，步长 1）+ 在三张图上搜索 ----
    SciImage tmplImg(tbuf.data(), TS, TS, TS, 1, SCI_IMAGE_8U);
    SciROI mask; SciPoint mtl(0, 0), mbr(TS, TS);   // GenRect1 右下角为排他端点
    mask.GenRect1(mtl, mbr);
    SCIMV::SciSvGreyMatch gm;
    int autoLevel = -1;
    long rc = gm.GetGreyAutoPyramidLevel(tmplImg, mask, &autoLevel);
    std::printf("GetGreyAutoPyramidLevel rc=%ld level=%d\n", rc, autoLevel);
    SciMatchModel model;
    rc = gm.CreateGreyImageModel(tmplImg, mask, /*pyramidLevel 自动*/ -1,
                                 /*startAngle*/ -180, /*angleExtent*/ 360, /*angleStep*/ 1, &model);
    std::printf("CreateGreyImageModel rc=%ld\n", rc);
    if (rc != 0) { std::printf("model creation failed\n"); return 2; }

    auto draw = scene;
    int nA = sdkFind(gm, model, scene, w, h, "003", &draw, TS);
    saveImg(draw, w, h, "matches");

    int wb = 0, hb = 0, wc = 0, hc = 0;
    auto sceneB = loadGrey("sample\\cap_scene_b.jpg", &wb, &hb);  // 004
    auto sceneC = loadGrey("sample\\cap_scene_c.jpg", &wc, &hc);  // 005
    int nB = sdkFind(gm, model, sceneB, wb, hb, "004", nullptr, TS);
    int nC = sdkFind(gm, model, sceneC, wc, hc, "005", nullptr, TS);

    // ---- 3. 手写 NCC（在 1/2 分辨率上做教学演示；全分辨率全图扫描代价过大）----
    auto scene2 = down2(scene, w, h);   int sw = w / 2, sh = h / 2;   // 640x480
    auto tmpl2  = down2(tbuf, TS, TS);  int ts = TS / 2;              // 115x115
    Templ tm = makeTempl(tmpl2, ts, ts);
    int nmw = sw - ts + 1, nmh = sh - ts + 1;
    std::vector<float> nccMap((size_t)nmw * nmh);
    auto t0 = std::chrono::steady_clock::now();
    for (int y = 0; y < nmh; ++y)
        for (int x = 0; x < nmw; ++x)
            nccMap[(size_t)y * nmw + x] = (float)nccAt(scene2, sw, x, y, tm);
    auto t1 = std::chrono::steady_clock::now();
    double msFull = std::chrono::duration<double, std::milli>(t1 - t0).count();

    std::vector<unsigned char> nccVis((size_t)nmw * nmh);
    for (size_t i = 0; i < nccMap.size(); ++i) {
        double v = nccMap[i] * 255.0;
        nccVis[i] = (unsigned char)(v < 0 ? 0 : (v > 255 ? 255 : v));
    }
    saveImg(nccVis, nmw, nmh, "score_map");

    auto peaks = topPeaks(nccMap, nmw, nmh, 5, ts / 2);
    std::printf("-- manual NCC (0-deg template, 1/2 res %dx%d) top peaks --\n", sw, sh);
    for (size_t i = 0; i < peaks.size(); ++i)
        std::printf("  NCC peak %zu: center(1/2res)=(%d,%d) -> full=(%d,%d) score=%.4f\n",
                    i, peaks[i].x + ts / 2, peaks[i].y + ts / 2,
                    2 * (peaks[i].x + ts / 2), 2 * (peaks[i].y + ts / 2), peaks[i].s);

    // 一致性：手写 NCC 顶峰（升采样）应与某个 SDK 实例位置吻合
    if (!peaks.empty() && nA > 0) {
        double fx = 2.0 * (peaks[0].x + ts / 2), fy = 2.0 * (peaks[0].y + ts / 2);
        std::printf("  NCC top peak (full)=(%.0f,%.0f), score=%.4f\n", fx, fy, peaks[0].s);
    }

    // ---- 4. 照明不变性对照：在真实图上人为给一颗正立实例的邻域施加 0.7 线性增益 ----
    // （这是对真实像素的一次受控、披露的扰动，用以隔离“线性照度变化”这一单一变量）
    int px = peaks[0].x, py = peaks[0].y;             // 顶峰窗口左上角（1/2 res）
    int icx = px + ts / 2, icy = py + ts / 2;         // 实例中心
    double nccBright = nccMap[(size_t)py * nmw + px];
    double ssdBright = std::sqrt(ssdAt(scene2, sw, px, py, tmpl2, ts, ts) / ((double)ts * ts));
    const double GAIN = 0.5;                          // 模拟该实例处照度降到 50%
    auto dim = scene2;
    int half = ts / 2 + 6;
    for (int y = icy - half; y <= icy + half; ++y)
        for (int x = icx - half; x <= icx + half; ++x)
            if (x >= 0 && x < sw && y >= 0 && y < sh)
                dim[(size_t)y * sw + x] = (unsigned char)(dim[(size_t)y * sw + x] * GAIN + 0.5);
    double nccDim = nccAt(dim, sw, px, py, tm);
    double ssdDim = std::sqrt(ssdAt(dim, sw, px, py, tmpl2, ts, ts) / ((double)ts * ts));
    double ssdThr = std::ceil(ssdBright * 1.4);       // 以亮实例标定、留 40% 裕量的检测阈值
    const double nccThr = 0.80;                        // NCC 阈值（低于亮实例分数）
    std::printf("-- illumination invariance (top NCC instance, neighbourhood x%.1f) --\n", GAIN);
    std::printf("  NCC: bright=%.4f  dim=%.4f  (delta=%.4f)\n", nccBright, nccDim, nccBright - nccDim);
    std::printf("  SSD rms: bright=%.1f  dim=%.1f  (x%.2f worse)\n", ssdBright, ssdDim, ssdDim / ssdBright);
    std::printf("  Detect @SSD rms<=%.0f: bright=%s dim=%s | @NCC>=%.2f: bright=%s dim=%s\n",
                ssdThr, ssdBright <= ssdThr ? "HIT" : "MISS", ssdDim <= ssdThr ? "HIT" : "MISS",
                nccThr, nccBright >= nccThr ? "HIT" : "MISS", nccDim >= nccThr ? "HIT" : "MISS");

    // ---- 5. SSD 全图扫描（同一 1/2 res 模板）：得分图 ----
    std::vector<float> ssdMap((size_t)nmw * nmh);
    for (int y = 0; y < nmh; ++y)
        for (int x = 0; x < nmw; ++x)
            ssdMap[(size_t)y * nmw + x] = (float)ssdAt(scene2, sw, x, y, tmpl2, ts, ts);
    std::vector<unsigned char> ssdVis((size_t)nmw * nmh);
    for (size_t i = 0; i < ssdMap.size(); ++i) {
        double rms = std::sqrt(ssdMap[i] / ((double)ts * ts));
        double v = 255.0 - 2.2 * rms;
        ssdVis[i] = (unsigned char)(v < 0 ? 0 : (v > 255 ? 255 : v));
    }
    saveImg(ssdVis, nmw, nmh, "ssd_map");

    // ---- 6. 金字塔加速：在 1/2 res 基准上再降两层，粗到精 vs 全分辨率扫描 ----
    t0 = std::chrono::steady_clock::now();
    auto s1 = down2(scene2, sw, sh);            int w1 = sw / 2, h1 = sh / 2;   // 320x240
    auto s2 = down2(s1, w1, h1);                int w2 = w1 / 2, h2 = h1 / 2;   // 160x120
    auto tA = down2(tmpl2, ts, ts);
    auto tB = down2(tA, ts / 2, ts / 2);        int tcs = ts / 4;               // ~28
    Templ tmc = makeTempl(tB, tcs, tcs);
    int cw = w2 - tcs + 1, ch = h2 - tcs + 1;
    std::vector<float> coarse((size_t)cw * ch);
    for (int y = 0; y < ch; ++y)
        for (int x = 0; x < cw; ++x)
            coarse[(size_t)y * cw + x] = (float)nccAt(s2, w2, x, y, tmc);
    auto cand = topPeaks(coarse, cw, ch, 3, 6);
    int bx = -1, by = -1; double bscore = -2;
    for (auto& c : cand)
        for (int y = c.y * 4 - 8; y <= c.y * 4 + 8; ++y)
            for (int x = c.x * 4 - 8; x <= c.x * 4 + 8; ++x) {
                if (x < 0 || x >= nmw || y < 0 || y >= nmh) continue;
                double s = nccAt(scene2, sw, x, y, tm);
                if (s > bscore) { bscore = s; bx = x; by = y; }
            }
    t1 = std::chrono::steady_clock::now();
    double msPyr = std::chrono::duration<double, std::milli>(t1 - t0).count();
    std::printf("-- pyramid coarse-to-fine (1/2res base, 2 more levels: top %dx%d, T=%d) --\n",
                w2, h2, tcs);
    std::printf("  pyramid -> center(1/2res)=(%d,%d) score=%.4f\n", bx + ts / 2, by + ts / 2, bscore);
    std::printf("  Timing: full NCC scan(%dx%d)=%.0f ms, 2-level pyramid=%.0f ms, speedup=%.0fx, position %s\n",
                sw, sh, msFull, msPyr, msFull / msPyr,
                (bx == peaks[0].x && by == peaks[0].y) ? "identical" : "DIFFERENT");

    std::printf("CH16 EXAMPLE OK (SDK found 003=%d 004=%d 005=%d; NCC top=%.3f; illum NCC %.3f->%.3f; pyramid %.0fx)\n",
                nA, nB, nC, peaks[0].s, nccBright, nccDim, msFull / msPyr);
    return 0;
}
