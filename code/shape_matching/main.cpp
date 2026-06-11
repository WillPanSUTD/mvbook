#pragma warning(disable:4828) // SDK 头文件为 GBK 编码
#include "SciData.h"
#include "SciSvScaleShapeMatch.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>

static const int W = 480, H = 360;  // 主场景尺寸
static const int T = 70;            // 模板边长
static const double PI = 3.14159265358979;

// ---- 模板形状：D 形键槽法兰盘（连续定义，旋转渲染无插值伪影）----
// 圆盘 r=30（亮 200），右侧 D 形平边 + 顶部键槽缺口 + 偏心通孔（均剔透到背景）
// 平边与缺口让轮廓强烈非旋转对称（纯圆环会让任意角度都得高分）
static bool partAt(double u, double v) {
    double dx = u - 35.0, dy = v - 35.0;
    if (dx * dx + dy * dy >= 30.0 * 30.0) return false;          // 圆盘外
    if (u >= 53.0) return false;                                 // D 形平边（弦距中心 18）
    if (u >= 30 && u < 40 && v >= 2 && v < 20) return false;     // 键槽缺口
    dx = u - 23.0; dy = v - 45.0;
    if (dx * dx + dy * dy < 36.0) return false;                  // 通孔 r=6
    return true;
}

// 渲染一个实例：中心 (cx,cy)、角度 angleDeg、尺度 s
// nonlinear=true 时零件内部沿模板 u 轴线性渐变 240->60（局部背景 150，极性翻转）
static void renderInstance(std::vector<unsigned char>& img, int w, int h,
                           double cx, double cy, double angleDeg, double s, bool nonlinear) {
    double a = angleDeg * PI / 180.0, ca = std::cos(a), sa = std::sin(a);
    int r = (int)(50.0 * s + 1.0);
    for (int y = (int)cy - r; y <= (int)cy + r; ++y)
        for (int x = (int)cx - r; x <= (int)cx + r; ++x) {
            if (x < 0 || x >= w || y < 0 || y >= h) continue;
            double dx = x - cx, dy = y - cy;
            double u = 35.0 + (ca * dx + sa * dy) / s;   // 逆旋转缩放回模板坐标
            double v = 35.0 + (-sa * dx + ca * dy) / s;
            if (!partAt(u, v)) continue;                 // 只画零件本体（孔/缺口剔透）
            double g = nonlinear ? 240.0 - 180.0 * u / T : 200.0;
            img[(size_t)y * w + x] = (unsigned char)(g + 0.5);
        }
}

static void addNoise(std::vector<unsigned char>& img, unsigned seed) {
    std::mt19937 rng(seed);
    std::normal_distribution<double> noise(0.0, 6.0);
    for (auto& p : img) {
        int v = (int)(p + noise(rng) + 0.5);
        p = (unsigned char)(v < 0 ? 0 : (v > 255 ? 255 : v));
    }
}

// 真值：四个实例（中心 x, y, 角度）
static const double GT[4][3] = {
    {  90.0,  90.0,  0.0 },   // 0 原样
    { 340.0, 100.0, 25.0 },   // 1 旋转 25 度
    { 120.0, 265.0,  0.0 },   // 2 杂乱纹理背景上
    { 350.0, 265.0,-90.0 },   // 3 被横条遮挡约 33%（D 形平边/键槽朝上、朝左，留在可见区）
};

static std::vector<unsigned char> makeScene() {
    std::vector<unsigned char> img((size_t)W * H, 70);
    // 实例 2 的杂乱纹理底板 100x100：低频明暗斑 + 硬边小方块
    for (int y = 215; y < 315; ++y)
        for (int x = 70; x < 170; ++x)
            img[(size_t)y * W + x] = (unsigned char)(128.0 + 55.0 * std::sin(0.55 * x) * std::cos(0.5 * y));
    static const int sq[6][2] = { {78,222},{148,230},{86,292},{150,288},{112,222},{76,258} };
    for (int k = 0; k < 6; ++k)
        for (int y = sq[k][1]; y < sq[k][1] + 9; ++y)
            for (int x = sq[k][0]; x < sq[k][0] + 9; ++x)
                img[(size_t)y * W + x] = (k % 2) ? 40 : 215;
    for (int i = 0; i < 4; ++i) renderInstance(img, W, H, GT[i][0], GT[i][1], GT[i][2], 1.0, false);
    // 实例 3 遮挡横条（灰 135，盖住圆盘 y>=cy+8 的下段，约 33% 面积）
    for (int y = 273; y < 305; ++y)
        for (int x = 290; x < 420; ++x) img[(size_t)y * W + x] = 135;
    // 干扰形状（亮度与零件相同，但形状不同）
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
            double dx = x - 230.0, dy = y - 60.0;
            if (dx * dx + dy * dy < 16.0 * 16.0) img[(size_t)y * W + x] = 200;   // 圆盘（无缺口）
            dx = x - 430.0; dy = y - 50.0;
            double r2 = dx * dx + dy * dy;
            if (r2 < 18.0 * 18.0 && r2 >= 10.0 * 10.0) img[(size_t)y * W + x] = 200; // 圆环
        }
    for (int y = 150; y < 178; ++y)
        for (int x = 210; x < 238; ++x) img[(size_t)y * W + x] = 200;            // 方块
    addNoise(img, 7);
    return img;
}

static void saveImg(const std::vector<unsigned char>& buf, int w, int h, const char* name) {
    SciImage img(const_cast<unsigned char*>(buf.data()), w, h, w, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\shape_matching\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

static void drawCross(std::vector<unsigned char>& buf, int w, int h, double x, double y, unsigned char val) {
    int cx = (int)(x + 0.5), cy = (int)(y + 0.5);
    for (int d = -5; d <= 5; ++d) {
        if (cx + d >= 0 && cx + d < w && cy >= 0 && cy < h) buf[(size_t)cy * w + cx + d] = val;
        if (cy + d >= 0 && cy + d < h && cx >= 0 && cx < w) buf[(size_t)(cy + d) * w + cx] = val;
    }
}

// 把模板轮廓按位姿 (cx,cy,angImg,s) 画到图上（与渲染同一旋转约定）
static void drawContours(std::vector<unsigned char>& buf, int w, int h, SciContourArray& contours,
                         double cx, double cy, double angImg, double s, unsigned char val) {
    double a = angImg * PI / 180.0, ca = std::cos(a), sa = std::sin(a);
    for (int c = 0; c < contours.Length(); ++c) {
        SciContour ct = contours[c];
        SciPointArray pts;
        ct.ToPointArray(&pts);
        for (int i = 0; i < pts.Length(); ++i) {
            double u = pts[i].x - 35.0, v = pts[i].y - 35.0;
            int x = (int)(cx + s * (ca * u - sa * v) + 0.5);
            int y = (int)(cy + s * (sa * u + ca * v) + 0.5);
            if (x >= 0 && x < w && y >= 0 && y < h) buf[(size_t)y * w + x] = val;
        }
    }
}

// 手写 NCC：模板 70x70 在图 (x0,y0) 左上角处的归一化互相关（灰度匹配对照组）
static double nccAt(const std::vector<unsigned char>& img, int iw,
                    const std::vector<unsigned char>& tp, int x0, int y0) {
    double tmean = 0;
    for (int i = 0; i < T * T; ++i) tmean += tp[i];
    tmean /= T * T;
    double sum = 0, sum2 = 0, dot = 0, tnorm2 = 0;
    for (int v = 0; v < T; ++v)
        for (int u = 0; u < T; ++u) {
            double p = img[(size_t)(y0 + v) * iw + x0 + u], tz = tp[(size_t)v * T + u] - tmean;
            sum += p; sum2 += p * p; dot += p * tz; tnorm2 += tz * tz;
        }
    double n = (double)T * T, var = sum2 - sum * sum / n;
    if (var <= 1e-9 || tnorm2 <= 1e-9) return 0.0;
    return dot / (std::sqrt(var) * std::sqrt(tnorm2));
}

// 找到离 (x,y) 最近的真值实例编号
static int nearestGT(double x, double y) {
    int g = 0; double bd = 1e30;
    for (int j = 0; j < 4; ++j) {
        double d = (x - GT[j][0]) * (x - GT[j][0]) + (y - GT[j][1]) * (y - GT[j][1]);
        if (d < bd) { bd = d; g = j; }
    }
    return g;
}

int main() {
    // ---- 1. 合成模板与场景 ----
    std::vector<unsigned char> tbuf((size_t)T * T, 70);
    for (int v = 0; v < T; ++v)
        for (int u = 0; u < T; ++u)
            if (partAt(u + 0.5, v + 0.5)) tbuf[(size_t)v * T + u] = 200;
    saveImg(tbuf, T, T, "template");
    auto buf = makeScene();
    saveImg(buf, W, H, "scene");

    SciImage tmplImg(tbuf.data(), T, T, T, 1, SCI_IMAGE_8U);
    SciROI mask;                            // UNDEF ROI 表示整个模板（GenRect1 mask 报 120001037）
    SCIMV::SciSvScaleShapeMatch sm;

    // ---- 2. 轮廓匹配（尺度固定 1.0）：训练 + 全图搜索 ----
    SciMatchModel model;
    long rc = sm.CreateScaleImageModel(tmplImg, mask, /*pyramidLevel*/ -1,
                                       /*startAngle*/ -180, /*angleExtent*/ 360, /*angleStep*/ 1,
                                       /*startScale*/ 1.0f, /*scaleExtent*/ 0.0f, /*scaleStep*/ 0.05f,
                                       /*lowerContrast*/ -1, /*upperContrast*/ -1,
                                       /*filterCoefficient*/ 3.0f, /*filterLength*/ -1,
                                       /*minContrast*/ -1, /*optimization*/ -1,
                                       /*polarity 使用极性*/ 0, /*preGeneration 完整模型*/ 1, &model);
    std::printf("CreateScaleImageModel rc=%ld\n", rc);
    if (rc != 0) { std::printf("create model failed\n"); return 1; }
    SciContourArray modelContours;
    rc = sm.GetScaleTemplateContours(model, /*contourMode*/ 1, &modelContours);
    std::printf("GetScaleTemplateContours rc=%ld contours=%d\n", rc, rc == 0 ? modelContours.Length() : 0);
    bool hasContours = (rc == 0 && modelContours.Length() > 0);

    SciImage sceneImg(buf.data(), W, H, W, 1, SCI_IMAGE_8U);
    SciROI searchROI;
    SciPoint stl(0, 0), sbr(W, H);
    searchROI.GenRect1(stl, sbr);
    SciPointArray centers; SciVarArray angles, scales, scores;
    rc = sm.FindScaleImageModel(sceneImg, searchROI, model,
                                /*startAngle*/ -180, /*angleExtent*/ 360,
                                /*startScale*/ 1.0f, /*scaleExtent*/ 0.0f,
                                /*minScore*/ 35, /*matchCount*/ 4, /*overlapRatio*/ 50,
                                /*subpixel 关（=1 插值崩溃，=2 最小二乘漂移）*/ 0, /*endLevel*/ 0, /*clutter*/ 0.0f,
                                /*coarseScore*/ 30, /*partialThreshold 容遮挡*/ 0.5f, /*spreadWinSize*/ 2,
                                &centers, &angles, &scales, &scores);
    std::printf("FindScaleImageModel rc=%ld found=%d\n", rc, centers.Length());
    if (rc != 0 || centers.Length() == 0) { std::printf("find failed\n"); return 1; }

    auto draw = buf;
    double scorePlain = -1, scoreOcc = -1, scoreClutter = -1, scoreRot = -1;
    std::printf("---- shape match results (480x360 scene, 4 instances) ----\n");
    for (int i = 0; i < centers.Length(); ++i) {
        double x = centers[i].x, y = centers[i].y;
        // SDK 角度为数学正方向（逆时针为正）；图像坐标系（y 向下）渲染角取反
        double angImg = -angles[i].D(), s = scales[i].D(), sc = scores[i].D();
        int g = nearestGT(x, y);
        std::printf("match %d: pos=(%.2f,%.2f) angle=%.2f scale=%.3f score=%.1f | GT%d (%.0f,%.0f,%.0f deg) err=(%.2f,%.2f,%.2f deg)\n",
                    i, x, y, angImg, s, sc, g, GT[g][0], GT[g][1], GT[g][2],
                    x - GT[g][0], y - GT[g][1], angImg - GT[g][2]);
        if (g == 0) scorePlain = sc;
        if (g == 1) scoreRot = sc;
        if (g == 2) scoreClutter = sc;
        if (g == 3) scoreOcc = sc;
        drawCross(draw, W, H, x, y, 0);
        if (hasContours) drawContours(draw, W, H, modelContours, x, y, angImg, s, 255);
    }
    saveImg(draw, W, H, "matches");
    // 遮挡实例约 33% 面积被盖住，可见比例约 0.67：得分应大致按可见比例衰减
    if (scorePlain > 0 && scoreOcc > 0)
        std::printf("occlusion: plain score=%.1f, occluded(33%%) score=%.1f, ratio=%.2f (visible fraction ~0.67)\n",
                    scorePlain, scoreOcc, scoreOcc / scorePlain);

    // ---- 3. 灰度 NCC 对照：遮挡与杂乱背景下的得分（窗口左上角=中心-35）----
    // 遮挡实例为 -90 度，公平起见用按 -90 度渲染的模板算 NCC（衰减只来自遮挡本身）
    std::vector<unsigned char> tbufR((size_t)T * T, 70);
    renderInstance(tbufR, T, T, 35.0, 35.0, GT[3][2], 1.0, false);
    double nccPlain   = nccAt(buf, W, tbuf, (int)GT[0][0] - 35, (int)GT[0][1] - 35);
    double nccClutter = nccAt(buf, W, tbuf, (int)GT[2][0] - 35, (int)GT[2][1] - 35);
    double nccOcc     = nccAt(buf, W, tbufR, (int)GT[3][0] - 35, (int)GT[3][1] - 35);
    std::printf("NCC at GT: plain=%.4f clutter=%.4f occluded=%.4f\n", nccPlain, nccClutter, nccOcc);
    std::printf("Detection @ NCC>=0.80: plain=%s clutter=%s occluded=%s | shape score>=40: plain=%s clutter=%s occluded=%s\n",
                nccPlain >= 0.80 ? "HIT" : "MISS", nccClutter >= 0.80 ? "HIT" : "MISS", nccOcc >= 0.80 ? "HIT" : "MISS",
                scorePlain >= 40 ? "HIT" : "MISS", scoreClutter >= 40 ? "HIT" : "MISS", scoreOcc >= 40 ? "HIT" : "MISS");

    // ---- 4. 非线性照度：零件内部渐变 240->60、局部背景 150（极性沿轮廓翻转）----
    // 基于梯度方向的轮廓匹配（忽略局部极性）仍能找到；NCC 因灰度映射非线性而崩溃
    const int NW = 200, NH = 160;
    const double NGT[2] = { 100.0, 80.0 };
    std::vector<unsigned char> nbuf((size_t)NW * NH, 150);
    renderInstance(nbuf, NW, NH, NGT[0], NGT[1], 0.0, 1.0, /*nonlinear*/ true);
    addNoise(nbuf, 11);
    saveImg(nbuf, NW, NH, "nonlinear_instance");

    SciMatchModel modelP2;   // 同一模板，极性=2（忽略局部极性）
    rc = sm.CreateScaleImageModel(tmplImg, mask, -1, -180, 360, 1, 1.0f, 0.0f, 0.05f,
                                  -1, -1, 3.0f, -1, -1, -1, /*polarity 忽略局部极性*/ 2, 1, &modelP2);
    std::printf("CreateScaleImageModel(polarity=2) rc=%ld\n", rc);
    if (rc != 0) return 1;
    SciImage nImg(nbuf.data(), NW, NH, NW, 1, SCI_IMAGE_8U);
    SciROI nROI;
    SciPoint ntl(0, 0), nbr(NW, NH);
    nROI.GenRect1(ntl, nbr);
    SciPointArray nCenters; SciVarArray nAngles, nScales, nScores;
    rc = sm.FindScaleImageModel(nImg, nROI, modelP2, -180, 360, 1.0f, 0.0f,
                                30, 1, 50, 0, 0, 0.0f, 25, 0.9f, 4,
                                &nCenters, &nAngles, &nScales, &nScores);
    std::printf("FindScaleImageModel(nonlinear) rc=%ld found=%d\n", rc, nCenters.Length());
    if (rc != 0 || nCenters.Length() == 0) { std::printf("nonlinear find failed\n"); return 1; }
    double nccNl = nccAt(nbuf, NW, tbuf, (int)NGT[0] - 35, (int)NGT[1] - 35);
    std::printf("nonlinear illumination: shape pos=(%.2f,%.2f) err=(%.2f,%.2f) score=%.1f | NCC at GT=%.4f (collapsed)\n",
                nCenters[0].x, nCenters[0].y, nCenters[0].x - NGT[0], nCenters[0].y - NGT[1],
                nScores[0].D(), nccNl);

    // ---- 5. 尺度轮廓匹配：x1.3 实例，尺度范围 [0.8,1.5] 搜索 ----
    const int SW = 240, SH = 200;
    const double SGT[4] = { 120.0, 100.0, 10.0, 1.3 };  // x, y, 角度, 尺度
    std::vector<unsigned char> sbuf((size_t)SW * SH, 70);
    renderInstance(sbuf, SW, SH, SGT[0], SGT[1], SGT[2], SGT[3], false);
    addNoise(sbuf, 13);

    SciMatchModel modelScale;
    rc = sm.CreateScaleImageModel(tmplImg, mask, -1, -180, 360, 1,
                                  /*startScale*/ 0.8f, /*scaleExtent*/ 0.7f, /*scaleStep*/ 0.05f,
                                  -1, -1, 3.0f, -1, -1, -1, 0, 1, &modelScale);
    std::printf("CreateScaleImageModel(scale 0.8-1.5) rc=%ld\n", rc);
    if (rc != 0) return 1;
    SciImage sImg(sbuf.data(), SW, SH, SW, 1, SCI_IMAGE_8U);
    SciROI sROI;
    SciPoint sstl(0, 0), ssbr(SW, SH);
    sROI.GenRect1(sstl, ssbr);
    SciPointArray sCenters; SciVarArray sAngles, sScales, sScores;
    rc = sm.FindScaleImageModel(sImg, sROI, modelScale, -180, 360, 0.8f, 0.7f,
                                40, 1, 50, /*subpixel 关*/ 0, 0, 0.0f, 30, 0.9f, 4,
                                &sCenters, &sAngles, &sScales, &sScores);
    std::printf("FindScaleImageModel(scaled) rc=%ld found=%d\n", rc, sCenters.Length());
    if (rc != 0 || sCenters.Length() == 0) { std::printf("scale find failed\n"); return 1; }
    double sAngImg = -sAngles[0].D(), sFound = sScales[0].D();
    std::printf("scale match: pos=(%.2f,%.2f) angle=%.2f scale=%.3f score=%.1f | GT (%.0f,%.0f,%.0f deg,x%.1f) err=(%.2f,%.2f,%.2f deg,%.3f)\n",
                sCenters[0].x, sCenters[0].y, sAngImg, sFound, sScores[0].D(),
                SGT[0], SGT[1], SGT[2], SGT[3],
                sCenters[0].x - SGT[0], sCenters[0].y - SGT[1], sAngImg - SGT[2], sFound - SGT[3]);
    auto sdraw = sbuf;
    drawCross(sdraw, SW, SH, sCenters[0].x, sCenters[0].y, 0);
    if (hasContours) drawContours(sdraw, SW, SH, modelContours, sCenters[0].x, sCenters[0].y, sAngImg, sFound, 255);
    saveImg(sdraw, SW, SH, "scale_match");

    std::printf("CH17 EXAMPLE OK (found=%d/4, plain=%.1f rot=%.1f clutter=%.1f occluded=%.1f, NCC occ=%.3f, nonlinear score=%.1f NCC=%.3f, scale=%.3f)\n",
                centers.Length(), scorePlain, scoreRot, scoreClutter, scoreOcc,
                nccOcc, nScores[0].D(), nccNl, sFound);
    return 0;
}
