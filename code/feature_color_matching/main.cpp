#pragma warning(disable:4828) // SDK 头文件为 GBK 编码
#include "SciData.h"
#include "SciSvFeatureMatch.h"  // 必须先于 SciSvColorMatch.h（其内部定义 DLL_EXPORTS 宏）
#include "SciSvColorMatch.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>

static const double PI = 3.14159265358979;

static unsigned char clamp8(double v) {
    return (unsigned char)(v < 0 ? 0 : (v > 255 ? 255 : v + 0.5));
}

// 统一保存：channels=1 灰度 / channels=3 BGR 交错
static void saveImg(const std::vector<unsigned char>& buf, int w, int h, int ch, const char* name) {
    SciImage img(const_cast<unsigned char*>(buf.data()), w * ch, h, w, ch, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\feature_color_matching\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

// ============================================================
// 第一部分：特征匹配（SciSvFeatureMatch，关键点 + 描述子）
// ============================================================
static const int W = 640, H = 480;  // 场景尺寸
static const int T = 120;           // 模板边长

// 模板形状（连续定义，旋转渲染无插值伪影）：
// 亮托板 + 切角（不对称）+ 棋盘格纹理区 + 通孔 + 定位柱 + 暗槽——角点丰富
static double shapeVal(double u, double v) {
    if (u < 0 || u >= T || v < 0 || v >= T) return -1.0; // 模板外
    double g = 80.0;                                      // 与场景背景同灰度
    if (u < 10 || u >= 110 || v < 10 || v >= 110) return g;
    if (u + v < 50) return g;                             // 左上切角（破坏对称性）
    g = 190.0;                                            // 托板
    if (u >= 20 && u < 68 && v >= 64 && v < 104) {        // 棋盘格区（4x3 格，角点密集）
        int iu = (int)((u - 20) / 12), iv = (int)((v - 64) / 12);
        g = ((iu + iv) & 1) ? 240.0 : 140.0;
    }
    double dx = u - 88.0, dy = v - 32.0;
    if (dx * dx + dy * dy < 81.0) g = 50.0;               // 通孔 r=9
    dx = u - 40.0; dy = v - 36.0;
    if (dx * dx + dy * dy < 36.0) g = 245.0;              // 定位柱 r=6
    if (u >= 76 && u < 104 && v >= 70 && v < 84) g = 50.0;// 暗槽
    return g;
}

// 把模板绕其中心 (60,60) 旋转 angleDeg（图像坐标系）后渲染到场景，中心落在 (cx,cy)
static void renderInstance(std::vector<unsigned char>& img, double cx, double cy, double angleDeg) {
    double a = angleDeg * PI / 180.0, ca = std::cos(a), sa = std::sin(a);
    for (int y = (int)cy - 90; y <= (int)cy + 90; ++y)
        for (int x = (int)cx - 90; x <= (int)cx + 90; ++x) {
            if (x < 0 || x >= W || y < 0 || y >= H) continue;
            double dx = x - cx, dy = y - cy;
            double u = 60.0 + ca * dx + sa * dy;   // 逆旋转回模板坐标
            double v = 60.0 - sa * dx + ca * dy;
            double g = shapeVal(u, v);
            if (g >= 0) img[(size_t)y * W + x] = clamp8(g);
        }
}

// 真值：两个实例（中心 x, y, 图像坐标系角度）
static const double GT[2][3] = {
    { 160.0, 150.0,  0.0 },   // 0 原样
    { 450.0, 300.0, 30.0 },   // 1 旋转 30 度
};

static std::vector<unsigned char> makeScene() {
    std::vector<unsigned char> img((size_t)W * H, 80);
    renderInstance(img, GT[0][0], GT[0][1], GT[0][2]);
    renderInstance(img, GT[1][0], GT[1][1], GT[1][2]);
    // 干扰：同亮度的"光板"（只有 4 个外角，无内部特征）与圆盘
    for (int y = 70; y < 170; ++y)
        for (int x = 290; x < 390; ++x) img[(size_t)y * W + x] = 190;
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
            double dx = x - 120.0, dy = y - 390.0;
            if (dx * dx + dy * dy < 28.0 * 28.0) img[(size_t)y * W + x] = 190;
        }
    // 高斯噪声 sigma=4（固定种子保证可复现）
    std::mt19937 rng(7);
    std::normal_distribution<double> noise(0.0, 4.0);
    for (auto& p : img) p = clamp8(p + noise(rng));
    return img;
}

static void drawCross(std::vector<unsigned char>& buf, int w, int h, double x, double y, unsigned char val) {
    int cx = (int)(x + 0.5), cy = (int)(y + 0.5);
    for (int d = -6; d <= 6; ++d) {
        if (cx + d >= 0 && cx + d < w && cy >= 0 && cy < h) buf[(size_t)cy * w + cx + d] = val;
        if (cy + d >= 0 && cy + d < h && cx >= 0 && cx < w) buf[(size_t)(cy + d) * w + cx] = val;
    }
}

// 在 (cx,cy) 处画按 angleDeg（图像坐标系）旋转的 T x T 方框
static void drawBox(std::vector<unsigned char>& buf, int w, int h, double cx, double cy,
                    double angleDeg, unsigned char val) {
    double a = angleDeg * PI / 180.0, ca = std::cos(a), sa = std::sin(a);
    const double cor[4][2] = { {-60,-60}, {60,-60}, {60,60}, {-60,60} };
    for (int e = 0; e < 4; ++e) {
        double x0 = cor[e][0], y0 = cor[e][1], x1 = cor[(e + 1) % 4][0], y1 = cor[(e + 1) % 4][1];
        for (int t = 0; t <= 480; ++t) {
            double u = x0 + (x1 - x0) * t / 480.0, v = y0 + (y1 - y0) * t / 480.0;
            int x = (int)(cx + ca * u - sa * v + 0.5), y = (int)(cy + sa * u + ca * v + 0.5);
            if (x >= 0 && x < w && y >= 0 && y < h) buf[(size_t)y * w + x] = val;
        }
    }
}

// 关键点标记：3x3 黑块 + 白心（亮暗背景上均可见）
static void drawDot(std::vector<unsigned char>& buf, int w, int h, float fx, float fy) {
    int cx = (int)(fx + 0.5f), cy = (int)(fy + 0.5f);
    for (int dy = -1; dy <= 1; ++dy)
        for (int dx = -1; dx <= 1; ++dx) {
            int x = cx + dx, y = cy + dy;
            if (x >= 0 && x < w && y >= 0 && y < h) buf[(size_t)y * w + x] = 0;
        }
    if (cx >= 0 && cx < w && cy >= 0 && cy < h) buf[(size_t)cy * w + cx] = 255;
}

// ============================================================
// 第二部分：颜色匹配（SciSvColorMatch，按参考色分类瓶盖色块）
// ============================================================
static const int P = 48;             // 色块图尺寸
static const int CELL = 80;          // 测试网格单元
static const int GC = 4, GR = 3;     // 4 列（颜色）x 3 行（亮度）
static const int GW = GC * CELL, GH = GR * CELL;
// 参考色（BGR）：四种产品瓶盖
static const unsigned char REF[4][3] = {
    { 40,  40, 200 },   // red
    { 50, 180,  60 },   // green
    { 200, 80,  40 },   // blue
    { 40, 200, 210 },   // yellow
};
static const char* CNAME[4] = { "red", "green", "blue", "yellow" };
static const double BRIGHT[GR] = { 0.8, 1.0, 1.2 };  // 亮度 ±20%

// 渲染一个 48x48 BGR 色块：灰底 + 圆形瓶盖（参考色 x 亮度 + 每像素每通道 ±10 均匀噪声）
// 仅瓶盖变亮/变暗，背景不变——模拟零件自身反射率/照度的局部变化
static std::vector<unsigned char> makePatch(int colorIdx, double bright, std::mt19937& rng) {
    std::vector<unsigned char> buf((size_t)P * P * 3, 170);
    std::uniform_int_distribution<int> noise(-10, 10);
    for (int y = 0; y < P; ++y)
        for (int x = 0; x < P; ++x) {
            double dx = x - 23.5, dy = y - 23.5;
            if (dx * dx + dy * dy >= 19.0 * 19.0) continue;
            for (int c = 0; c < 3; ++c)
                buf[((size_t)y * P + x) * 3 + c] = clamp8(REF[colorIdx][c] * bright + noise(rng));
        }
    return buf;
}

// 色块圆盘内的 BGR 均值（手写基线用）
static void diskMean(const std::vector<unsigned char>& img, int imgW, int x0, int y0, double mean[3]) {
    double s[3] = { 0, 0, 0 }; int n = 0;
    for (int y = 0; y < P; ++y)
        for (int x = 0; x < P; ++x) {
            double dx = x - 23.5, dy = y - 23.5;
            if (dx * dx + dy * dy >= 19.0 * 19.0) continue;
            for (int c = 0; c < 3; ++c) s[c] += img[((size_t)(y0 + y) * imgW + x0 + x) * 3 + c];
            ++n;
        }
    for (int c = 0; c < 3; ++c) mean[c] = s[c] / n;
}

static void drawBorder(std::vector<unsigned char>& buf, int w, int x0, int y0, int x1, int y1,
                       const unsigned char bgr[3]) {
    for (int t = 0; t < 3; ++t)
        for (int x = x0 + t; x < x1 - t; ++x) {
            for (int c = 0; c < 3; ++c) {
                buf[((size_t)(y0 + t) * w + x) * 3 + c] = bgr[c];
                buf[((size_t)(y1 - 1 - t) * w + x) * 3 + c] = bgr[c];
            }
        }
    for (int t = 0; t < 3; ++t)
        for (int y = y0 + t; y < y1 - t; ++y) {
            for (int c = 0; c < 3; ++c) {
                buf[((size_t)y * w + x0 + t) * 3 + c] = bgr[c];
                buf[((size_t)y * w + x1 - 1 - t) * 3 + c] = bgr[c];
            }
        }
}

int main() {
    // ======== 1. 特征匹配：合成模板与场景 ========
    std::vector<unsigned char> tbuf((size_t)T * T);
    for (int v = 0; v < T; ++v)
        for (int u = 0; u < T; ++u)
            tbuf[(size_t)v * T + u] = clamp8(shapeVal(u + 0.5, v + 0.5));
    saveImg(tbuf, T, T, 1, "template");
    auto scene = makeScene();
    saveImg(scene, W, H, 1, "scene");

    // ---- 训练特征模型（detector/descriptor STABLE，原始分辨率，尺度 [1,1]）----
    // SDK 怪癖（实测）：Create*Model 的 mask 必须传默认构造的 UNDEF ROI 表示整图；
    // 传 GenRect1 全图矩形会导致"特征点不足"(122406005) / 颜色匹配失败(122407002)
    SCIMV::SciSvFeatureMatch fm;
    SciImage tmplImg(tbuf.data(), T, T, T, 1, SCI_IMAGE_8U);
    SciROI tmask;                            // UNDEF = 整图

    SciMatchModel fmodel;
    SciFeaturePointArray modelPts;
    bool featOK = false;
    int usedDet = -1, usedThr = -1;
    const int detTry[3] = { SCI_FEATUREMATCH_DETECTOR_STABLE,
                            SCI_FEATUREMATCH_DETECTOR_FAST,
                            SCI_FEATUREMATCH_DETECTOR_EDGEPOINT };
    const int thrTry[3] = { 20, 10, 40 };
    for (int di = 0; di < 3 && !featOK; ++di)
        for (int ti = 0; ti < 3 && !featOK; ++ti) {
            SciMatchModel m;
            long rc = fm.CreateFeatureImageModel(tmplImg, tmask, detTry[di],
                                                 SCI_FEATUREMATCH_DESCRIPTOR_STABLE,
                                                 /*sampleStep*/ 1, /*scaleRange [1,1]*/ 0,
                                                 thrTry[ti], &m);
            if (rc != 0) {
                std::printf("CreateFeatureImageModel det=%d thr=%d rc=%ld\n", detTry[di], thrTry[ti], rc);
                continue;
            }
            SciFeaturePointArray pts;
            long rc2 = fm.GetFeatureModelPoints(m, &pts);
            std::printf("CreateFeatureImageModel det=%d thr=%d rc=0, model points=%d (GetFeatureModelPoints rc=%ld)\n",
                        detTry[di], thrTry[ti], pts.Length(), rc2);
            if (rc2 == 0 && pts.Length() >= 8) {
                fmodel = m; modelPts = pts;
                usedDet = detTry[di]; usedThr = thrTry[ti];
                featOK = true;
            }
        }

    int featFound = 0;
    double featErrMax[3] = { 0, 0, 0 };  // 最大 |dx|,|dy|,|dAngle|
    if (featOK) {
        // 模板关键点可视化
        auto tvis = tbuf;
        for (int i = 0; i < modelPts.Length(); ++i)
            drawDot(tvis, T, T, modelPts[i].x, modelPts[i].y);
        saveImg(tvis, T, T, 1, "template_points");

        // ---- 匹配：matcher STABLE ----
        // SDK 怪癖（实测）：FindFeatureImageModel 即使 matchCount=2 也只返回 1 个实例
        //（RANSAC 单实例定位语义）。多实例需"找到一个→抹除→再找"迭代。
        // 旋转实例的内点率较低：matcherThreshold 实测需降到 10 才能命中。
        auto work = scene;                   // 工作副本，逐个抹除已找到的实例
        std::printf("--- feature match results (model: det=%d thr=%d) ---\n", usedDet, usedThr);
        for (int pass = 0; pass < 2; ++pass) {
            SciImage workImg(work.data(), W, H, W, 1, SCI_IMAGE_8U);
            SciROI sroi;                     // UNDEF = 整图搜索
            SciPointArray c; SciVarArray a, s;
            long rc = -1; int usedMthr = -1;
            for (int mthr : { 60, 40, 20, 10, 5 }) {
                SciPointArray cc; SciVarArray aa, ss;
                rc = fm.FindFeatureImageModel(workImg, sroi, fmodel,
                                              SCI_FEATUREMATCH_MATCHER_STABLE,
                                              /*matcherThreshold*/ mthr, /*matchCount*/ 2,
                                              &cc, &aa, &ss);
                if (rc == 0 && cc.Length() > 0) { c = cc; a = aa; s = ss; usedMthr = mthr; break; }
            }
            if (usedMthr < 0) { std::printf("pass %d: no more instances (rc=%ld)\n", pass, rc); break; }
            for (int i = 0; i < c.Length(); ++i) {
                double x = c[i].x, y = c[i].y;
                // SDK 角度为数学正方向（逆时针为正）；图像坐标系（y 向下）渲染角取反
                double angImg = -a[i].D(), sc = s[i].D();
                int g = 0; double bd = 1e30;
                for (int j = 0; j < 2; ++j) {
                    double d = (x - GT[j][0]) * (x - GT[j][0]) + (y - GT[j][1]) * (y - GT[j][1]);
                    if (d < bd) { bd = d; g = j; }
                }
                double ea = angImg - GT[g][2];
                while (ea > 180) ea -= 360; while (ea < -180) ea += 360;
                std::printf("pass %d (matcherThr=%d): pos=(%.2f,%.2f) angle=%.2f scale=%.3f | GT%d (%.0f,%.0f,%.0f deg) err=(%.2f,%.2f,%.2f deg)\n",
                            pass, usedMthr, x, y, angImg, sc, g, GT[g][0], GT[g][1], GT[g][2],
                            x - GT[g][0], y - GT[g][1], ea);
                if (std::fabs(x - GT[g][0]) > featErrMax[0]) featErrMax[0] = std::fabs(x - GT[g][0]);
                if (std::fabs(y - GT[g][1]) > featErrMax[1]) featErrMax[1] = std::fabs(y - GT[g][1]);
                if (std::fabs(ea) > featErrMax[2]) featErrMax[2] = std::fabs(ea);
                drawCross(scene, W, H, x, y, 0);          // 结果画回原场景副本用于出图
                drawBox(scene, W, H, x, y, angImg, 255);
                // 抹除该实例（覆盖为背景灰），让下一轮能找到其余实例
                for (int yy = (int)y - 90; yy <= (int)y + 90; ++yy)
                    for (int xx = (int)x - 90; xx <= (int)x + 90; ++xx)
                        if (xx >= 0 && xx < W && yy >= 0 && yy < H)
                            work[(size_t)yy * W + xx] = 80;
                ++featFound;
            }
        }

        // 场景关键点（注意：GetFeatureImagePoints 需要矩形 ROI，UNDEF ROI 报 122406101）
        std::vector<unsigned char> sceneOrig = makeScene();   // 干净场景（确定性重建）
        SciImage sceneImg(sceneOrig.data(), W, H, W, 1, SCI_IMAGE_8U);
        SciROI proi;
        SciPoint ptl(0, 0), pbr(W, H);
        proi.GenRect1(ptl, pbr);
        SciFeaturePointArray scenePts;
        long rcp = fm.GetFeatureImagePoints(sceneImg, proi, fmodel, &scenePts);
        std::printf("GetFeatureImagePoints (rect ROI) rc=%ld scene points=%d\n", rcp, scenePts.Length());
        if (rcp == 0)
            for (int i = 0; i < scenePts.Length(); ++i)
                drawDot(scene, W, H, scenePts[i].x, scenePts[i].y);
        saveImg(scene, W, H, 1, "feature_matches");
    } else {
        std::printf("SciSvFeatureMatch unusable: no parameter combo yielded a model with >=8 points\n");
    }

    // ======== 2. 颜色匹配：参考色训练 + 12 色块分类 ========
    std::mt19937 crng(11);  // 颜色部分固定种子
    // 参考色块（每色一张）并保存条带图
    std::vector<std::vector<unsigned char>> refPatch(4);
    std::vector<unsigned char> refStrip((size_t)GW * CELL * 3, 120);
    for (int k = 0; k < 4; ++k) {
        refPatch[k] = makePatch(k, 1.0, crng);
        int x0 = k * CELL + 16, y0 = 16;
        for (int y = 0; y < P; ++y)
            for (int x = 0; x < P; ++x)
                for (int c = 0; c < 3; ++c)
                    refStrip[((size_t)(y0 + y) * GW + x0 + x) * 3 + c] = refPatch[k][((size_t)y * P + x) * 3 + c];
    }
    saveImg(refStrip, GW, CELL, 3, "color_refs");

    // 训练 4 个颜色模型（自动金字塔，灵敏度 HIGH）
    SCIMV::SciSvColorMatch cm;
    SciMatchModel cmodel[4];
    bool colorOK = true;
    for (int k = 0; k < 4; ++k) {
        SciImage img(refPatch[k].data(), P * 3, P, P, 3, SCI_IMAGE_8U);
        SciROI mask;                         // UNDEF = 整图（GenRect1 全图矩形会导致匹配失败）
        long rc = cm.CreateColorImageModel(img, mask, /*pyramidLevel 自动*/ -1,
                                           SCI_COLOR_SENSITIVITY_HIGH, &cmodel[k]);
        std::printf("CreateColorImageModel[%s] rc=%ld\n", CNAME[k], rc);
        if (rc != 0) colorOK = false;
    }

    // 测试网格：行 = 亮度 0.8/1.0/1.2，列 = 颜色 red/green/blue/yellow
    std::vector<unsigned char> grid((size_t)GW * GH * 3, 120);
    for (int r = 0; r < GR; ++r)
        for (int c = 0; c < GC; ++c) {
            auto patch = makePatch(c, BRIGHT[r], crng);
            int x0 = c * CELL + 16, y0 = r * CELL + 16;
            for (int y = 0; y < P; ++y)
                for (int x = 0; x < P; ++x)
                    for (int ch = 0; ch < 3; ++ch)
                        grid[((size_t)(y0 + y) * GW + x0 + x) * 3 + ch] = patch[((size_t)y * P + x) * 3 + ch];
        }

    int sdkCorrect = 0, rawCorrect = 0, chromaCorrect = 0;
    double trueScoreSum[GR] = { 0, 0, 0 };   // 各亮度行真类得分均值
    double marginSum[GR] = { 0, 0, 0 };      // 各亮度行（真类得分-最强他类得分）
    // 色块无旋转，但实测 angleExtent=0 会间歇性返回"匹配失败"(122407002)——统一用 10
    const int angleExtent = 10;
    if (colorOK) {
        // 参考色均值（手写基线）
        double refMean[4][3];
        for (int k = 0; k < 4; ++k) diskMean(refPatch[k], P, 0, 0, refMean[k]);

        SciImage gridImg(grid.data(), GW * 3, GH, GW, 3, SCI_IMAGE_8U);
        auto annotated = grid;
        std::printf("--- color match results (sensitivity=HIGH, pyramid=auto, minScore=1) ---\n");
        std::printf("%-4s %-7s %-6s | %7s %7s %7s %7s | %-7s %s\n",
                    "cell", "true", "bright", "S_red", "S_grn", "S_blu", "S_yel", "pred", "ok");
        for (int r = 0; r < GR; ++r)
            for (int c = 0; c < GC; ++c) {
                SciROI roi;
                SciPoint tl(c * CELL, r * CELL), br((c + 1) * CELL, (r + 1) * CELL); // 排他端点
                roi.GenRect1(tl, br);
                double score[4] = { 0, 0, 0, 0 };
                for (int k = 0; k < 4; ++k) {
                    SciPointArray ctr; SciVarArray ang, sc;
                    long rc = cm.FindColorImageModel(gridImg, roi, cmodel[k], /*minScore*/ 1,
                                                     /*matchCount*/ 1, /*overlapRatio*/ 50,
                                                     /*startAngle*/ 0, angleExtent, /*angleStep*/ 1,
                                                     &ctr, &ang, &sc);
                    // rc=122407002（无匹配）按得分 0 处理——他类模型在异色色块上属正常现象
                    if (rc == 0 && sc.Length() > 0) score[k] = sc[0].D();
                }
                int pred = 0;
                for (int k = 1; k < 4; ++k) if (score[k] > score[pred]) pred = k;
                bool ok = (pred == c);
                if (ok) ++sdkCorrect;
                double other = -1e30;
                for (int k = 0; k < 4; ++k) if (k != c && score[k] > other) other = score[k];
                trueScoreSum[r] += score[c];
                marginSum[r] += score[c] - other;

                // 手写基线：圆盘均值 -> 原始 RGB 距离 / 色度（亮度归一化）距离
                double m[3];
                diskMean(grid, GW, c * CELL + 16, r * CELL + 16, m);
                int rawPred = 0, chPred = 0; double rawBest = 1e30, chBest = 1e30;
                double msum = m[0] + m[1] + m[2];
                for (int k = 0; k < 4; ++k) {
                    double rsum = refMean[k][0] + refMean[k][1] + refMean[k][2];
                    double dRaw = 0, dCh = 0;
                    for (int ch = 0; ch < 3; ++ch) {
                        double d = m[ch] - refMean[k][ch];
                        dRaw += d * d;
                        double dc = m[ch] / msum - refMean[k][ch] / rsum;
                        dCh += dc * dc;
                    }
                    if (dRaw < rawBest) { rawBest = dRaw; rawPred = k; }
                    if (dCh < chBest) { chBest = dCh; chPred = k; }
                }
                if (rawPred == c) ++rawCorrect;
                if (chPred == c) ++chromaCorrect;

                std::printf("(%d,%d) %-7s %.1f    | %7.2f %7.2f %7.2f %7.2f | %-7s %s  (raw=%s chroma=%s)\n",
                            r, c, CNAME[c], BRIGHT[r], score[0], score[1], score[2], score[3],
                            CNAME[pred], ok ? "OK" : "NG", CNAME[rawPred], CNAME[chPred]);

                // 标注：预测类参考色描边；判错再画黑色对角线
                drawBorder(annotated, GW, c * CELL, r * CELL, (c + 1) * CELL, (r + 1) * CELL, REF[pred]);
                if (!ok)
                    for (int t = 0; t < CELL; ++t)
                        for (int ch = 0; ch < 3; ++ch)
                            annotated[((size_t)(r * CELL + t) * GW + c * CELL + t) * 3 + ch] = 0;
            }
        saveImg(annotated, GW, GH, 3, "color_matches");

        std::printf("--- brightness robustness (true-class score, margin = true - best other) ---\n");
        for (int r = 0; r < GR; ++r)
            std::printf("bright=%.1f: mean true score=%.2f, mean margin=%.2f\n",
                        BRIGHT[r], trueScoreSum[r] / GC, marginSum[r] / GC);
        double drop = trueScoreSum[1] / GC - std::fmin(trueScoreSum[0], trueScoreSum[2]) / GC;
        std::printf("score drop at +-20%% brightness vs 1.0: %.2f -> SDK color match is %s\n",
                    drop, drop <= 10.0 ? "brightness-robust (chromaticity-like behavior)"
                                       : "brightness-sensitive (raw-RGB-like behavior)");
        std::printf("classification accuracy: SDK=%d/12, raw-RGB-distance=%d/12, chromaticity-distance=%d/12\n",
                    sdkCorrect, rawCorrect, chromaCorrect);
    } else {
        std::printf("SciSvColorMatch unusable: model creation failed\n");
    }

    std::printf("CH18 EXAMPLE OK (feature: modelPts=%d found=%d/2 errMax=(%.2f,%.2f,%.2f deg); "
                "color: SDK acc=%d/12 raw=%d/12 chroma=%d/12)\n",
                featOK ? modelPts.Length() : 0, featFound,
                featErrMax[0], featErrMax[1], featErrMax[2],
                sdkCorrect, rawCorrect, chromaCorrect);
    return 0;
}
