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
// 第一部分：特征匹配（SciSvFeatureMatch）——真实工业样图
//   素材：Smart3 "特征匹配" 方案样图（转子/链轮零件，1000x800 8 位灰度）
//   同一物理零件在 4 幅图中以不同位置、不同旋转出现，背景为暗场
// ============================================================

// 载入灰度样图（8bpp 索引图按单通道读出；按 Step() 去行填充）
static bool loadGray(const char* path, std::vector<unsigned char>& buf, int& w, int& h) {
    SciImage img;
    if (!img.ReadImage(path)) return false;
    w = img.Width(); h = img.Height();
    int ch = img.Channels(), step = img.Step();
    unsigned char* d = img.ImageData();
    buf.assign((size_t)w * h, 0);
    for (int y = 0; y < h; ++y)
        for (int x = 0; x < w; ++x)
            buf[(size_t)y * w + x] = d[(size_t)y * step + x * ch];
    return true;
}

// 亮零件的重心（阈值上的灰度加权）：零件在暗场上很亮，背景近黑，
// 少量背景亮斑对加权重心影响可忽略——作为位置参照与裁剪中心
static void brightCentroid(const std::vector<unsigned char>& img, int w, int h,
                           int thr, double& cx, double& cy) {
    double sx = 0, sy = 0, sw = 0;
    for (int y = 0; y < h; ++y)
        for (int x = 0; x < w; ++x) {
            int v = img[(size_t)y * w + x];
            if (v > thr) { sx += (double)x * v; sy += (double)y * v; sw += v; }
        }
    cx = sw > 0 ? sx / sw : w * 0.5;
    cy = sw > 0 ? sy / sw : h * 0.5;
}

static void drawCross(std::vector<unsigned char>& buf, int w, int h, double x, double y,
                      unsigned char val, int r = 9) {
    int cx = (int)(x + 0.5), cy = (int)(y + 0.5);
    for (int d = -r; d <= r; ++d) {
        if (cx + d >= 0 && cx + d < w && cy >= 0 && cy < h) buf[(size_t)cy * w + cx + d] = val;
        if (cy + d >= 0 && cy + d < h && cx >= 0 && cx < w) buf[(size_t)(cy + d) * w + cx] = val;
    }
}

// 在 (cx,cy) 处画按 angleDeg（图像坐标系，y 向下）旋转、半边长 hx/hy 的方框
static void drawBox(std::vector<unsigned char>& buf, int w, int h, double cx, double cy,
                    double hx, double hy, double angleDeg, unsigned char val) {
    double a = angleDeg * PI / 180.0, ca = std::cos(a), sa = std::sin(a);
    const double cor[4][2] = { {-hx,-hy}, {hx,-hy}, {hx,hy}, {-hx,hy} };
    int N = 1200;
    for (int e = 0; e < 4; ++e) {
        double x0 = cor[e][0], y0 = cor[e][1], x1 = cor[(e + 1) % 4][0], y1 = cor[(e + 1) % 4][1];
        for (int t = 0; t <= N; ++t) {
            double u = x0 + (x1 - x0) * t / N, v = y0 + (y1 - y0) * t / N;
            int X = (int)(cx + ca * u - sa * v + 0.5), Y = (int)(cy + sa * u + ca * v + 0.5);
            // 2px 线宽，亮暗背景上都可见
            for (int oy = 0; oy <= 1; ++oy)
                for (int ox = 0; ox <= 1; ++ox) {
                    int xx = X + ox, yy = Y + oy;
                    if (xx >= 0 && xx < w && yy >= 0 && yy < h) buf[(size_t)yy * w + xx] = val;
                }
        }
    }
}

// 关键点标记：3x3 黑块 + 白心（亮暗背景上均可见）
static void drawDot(std::vector<unsigned char>& buf, int w, int h, double fx, double fy) {
    int cx = (int)(fx + 0.5), cy = (int)(fy + 0.5);
    for (int dy = -1; dy <= 1; ++dy)
        for (int dx = -1; dx <= 1; ++dx) {
            int x = cx + dx, y = cy + dy;
            if (x >= 0 && x < w && y >= 0 && y < h) buf[(size_t)y * w + x] = 0;
        }
    if (cx >= 0 && cx < w && cy >= 0 && cy < h) buf[(size_t)cy * w + cx] = 255;
}

// ============================================================
// 第二部分：颜色匹配（SciSvColorMatch）——合成数据
//   说明：本章"特征匹配"工业样图为单通道灰度，无法驱动颜色匹配；
//   故颜色匹配部分保持合成（红/绿/蓝/黄瓶盖分选），见正文说明。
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

// 搜索图列表（用于交叉匹配）
struct Scene { const char* file; int w, h; std::vector<unsigned char> buf; double cx, cy; };

int main() {
    // ======== 1. 特征匹配：载入真实样图 ========
    const int BTHR = 90;                 // 零件/背景分割阈（仅用于求重心，不进入 SDK）
    // 模型源：rotor_001（零件居中靠上）；搜索图：rotor_002/003/004（不同位姿）
    std::vector<unsigned char> mimg; int MW = 0, MH = 0;
    if (!loadGray("sample\\rotor_001.jpg", mimg, MW, MH)) {
        std::printf("load model image failed\n"); return 1;
    }
    double mcx, mcy; brightCentroid(mimg, MW, MH, BTHR, mcx, mcy);
    std::printf("model image rotor_001: %dx%d, part centroid=(%.1f,%.1f)\n", MW, MH, mcx, mcy);

    // 裁出零件方块作为模板（半边长 240，零件半径约 210，留边）
    const int HALF = 240, TW = 2 * HALF, TH = 2 * HALF;
    int tx0 = (int)(mcx + 0.5) - HALF, ty0 = (int)(mcy + 0.5) - HALF;
    if (tx0 < 0) tx0 = 0; if (ty0 < 0) ty0 = 0;
    if (tx0 + TW > MW) tx0 = MW - TW; if (ty0 + TH > MH) ty0 = MH - TH;
    std::vector<unsigned char> tbuf((size_t)TW * TH);
    for (int y = 0; y < TH; ++y)
        for (int x = 0; x < TW; ++x)
            tbuf[(size_t)y * TW + x] = mimg[(size_t)(ty0 + y) * MW + (tx0 + x)];
    saveImg(tbuf, TW, TH, 1, "template");
    // 模板参考点（origin）默认为模板中心，对应整图坐标 (tx0+HALF, ty0+HALF) ≈ (mcx,mcy)
    double originX = tx0 + HALF, originY = ty0 + HALF;

    // ---- 训练特征模型 ----
    // SDK 怪癖（实测）：Create*Model 的 mask 必须传默认构造的 UNDEF ROI 表示整图；
    // 传 GenRect1 全图矩形会导致"特征点不足"(122406005)
    // 描述子选择（实测，关键）：STABLE 检测器 + STABLE 描述子在这种近旋转对称、
    // 满布铸造纹理的零件上会误定位（002/004 偏 50~180px、尺度漂到 0.78/1.06）；
    // 改用 FAST 描述子后三幅图全部在严格阈值 60 命中、中心误差≤1px、尺度≈1.00。
    SCIMV::SciSvFeatureMatch fm;
    SciImage tmplImg(tbuf.data(), TW, TH, TW, 1, SCI_IMAGE_8U);
    SciROI tmask;                            // UNDEF = 整图

    SciMatchModel fmodel;
    SciFeaturePointArray modelPts;
    bool featOK = false;
    int usedThr = 30;
    {
        long rc = fm.CreateFeatureImageModel(tmplImg, tmask, SCI_FEATUREMATCH_DETECTOR_STABLE,
                                             SCI_FEATUREMATCH_DESCRIPTOR_FAST,
                                             /*sampleStep*/ 1, /*scaleRange [1,1]*/ 0,
                                             usedThr, &fmodel);
        if (rc != 0) {
            std::printf("CreateFeatureImageModel rc=%ld\n", rc);
        } else {
            long rc2 = fm.GetFeatureModelPoints(fmodel, &modelPts);
            std::printf("CreateFeatureImageModel det=STABLE desc=FAST thr=%d rc=0, model points=%d "
                        "(GetFeatureModelPoints rc=%ld)\n", usedThr, modelPts.Length(), rc2);
            if (rc2 == 0 && modelPts.Length() >= 8) featOK = true;
        }
    }

    int featFound = 0;
    double selfPosErr = -1, selfAng = 0, selfScale = 0;
    if (featOK) {
        // 模板关键点可视化
        auto tvis = tbuf;
        for (int i = 0; i < modelPts.Length(); ++i)
            drawDot(tvis, TW, TH, modelPts[i].x, modelPts[i].y);
        saveImg(tvis, TW, TH, 1, "template_points");
        std::printf("--- feature model (det=STABLE desc=FAST thr=%d): %d points from %dx%d crop ---\n",
                    usedThr, modelPts.Length(), TW, TH);

        // ---- 自匹配：在模型源图 rotor_001 上找回模型（已知答案的精度校验）----
        // 期望：中心 ≈ 模板原点 (originX,originY)，角度 ≈ 0，尺度 ≈ 1
        {
            SciImage selfImg(mimg.data(), MW, MH, MW, 1, SCI_IMAGE_8U);
            SciROI sroi;                     // UNDEF = 整图搜索
            for (int mthr : { 60, 40, 20, 10, 5 }) {
                SciPointArray c; SciVarArray a, s;
                long rc = fm.FindFeatureImageModel(selfImg, sroi, fmodel,
                                                   SCI_FEATUREMATCH_MATCHER_STABLE,
                                                   mthr, 1, &c, &a, &s);
                if (rc == 0 && c.Length() > 0) {
                    double dx = c[0].x - originX, dy = c[0].y - originY;
                    selfPosErr = std::sqrt(dx * dx + dy * dy);
                    selfAng = a[0].D(); selfScale = s[0].D();
                    std::printf("self-match rotor_001 (matcherThr=%d): pos=(%.2f,%.2f) vs origin (%.1f,%.1f) "
                                "posErr=%.2f px, angle=%.3f deg, scale=%.4f\n",
                                mthr, c[0].x, c[0].y, originX, originY, selfPosErr, selfAng, selfScale);
                    break;
                }
            }
        }

        // ---- 交叉匹配：在另外三幅图中定位同一零件（不同位姿）----
        const char* searchFiles[3] = { "sample\\rotor_002.jpg",
                                       "sample\\rotor_003.jpg",
                                       "sample\\rotor_004.jpg" };
        std::vector<Scene> scenes(3);
        std::vector<std::vector<unsigned char>> annots(3);
        int OW = 0, OH = 0;                  // 搜索图统一尺寸
        std::printf("--- cross-image feature match (model: rotor_001) ---\n");
        for (int si = 0; si < 3; ++si) {
            Scene& sc = scenes[si];
            sc.file = searchFiles[si];
            if (!loadGray(sc.file, sc.buf, sc.w, sc.h)) { std::printf("load %s failed\n", sc.file); return 1; }
            OW = sc.w; OH = sc.h;
            brightCentroid(sc.buf, sc.w, sc.h, BTHR, sc.cx, sc.cy);
            annots[si] = sc.buf;             // 标注画布

            SciImage workImg(sc.buf.data(), sc.w, sc.h, sc.w, 1, SCI_IMAGE_8U);
            SciROI roi;                      // UNDEF = 整图搜索
            // matcherThreshold 由高到低尝试，记录命中所需阈值
            int usedMthr = -1; double X = 0, Y = 0, angImg = 0, scl = 0;
            for (int mthr : { 60, 40, 20, 10, 5 }) {
                SciPointArray c; SciVarArray a, s;
                long rc = fm.FindFeatureImageModel(workImg, roi, fmodel,
                                                   SCI_FEATUREMATCH_MATCHER_STABLE,
                                                   mthr, 1, &c, &a, &s);
                if (rc == 0 && c.Length() > 0) {
                    X = c[0].x; Y = c[0].y;
                    angImg = -a[0].D();      // SDK 角为数学正向，图像坐标系（y 下）取负
                    scl = s[0].D();
                    usedMthr = mthr;
                    break;
                }
            }
            if (usedMthr < 0) { std::printf("%s: NO MATCH\n", sc.file); continue; }
            ++featFound;
            double posErr = std::sqrt((X - sc.cx) * (X - sc.cx) + (Y - sc.cy) * (Y - sc.cy));
            std::printf("%s (matcherThr=%d): pos=(%.2f,%.2f) angle=%.2f deg scale=%.4f | "
                        "intensity centroid=(%.1f,%.1f) posErr=%.2f px\n",
                        sc.file, usedMthr, X, Y, angImg, scl, sc.cx, sc.cy, posErr);

            // 场景关键点（GetFeatureImagePoints 需要矩形 ROI，UNDEF 报 122406101）
            SciImage sceneImg(sc.buf.data(), sc.w, sc.h, sc.w, 1, SCI_IMAGE_8U);
            SciROI proi; SciPoint ptl(0, 0), pbr(sc.w, sc.h); proi.GenRect1(ptl, pbr);
            SciFeaturePointArray scenePts;
            long rcp = fm.GetFeatureImagePoints(sceneImg, proi, fmodel, &scenePts);
            std::printf("    scene keypoints (rect ROI) rc=%ld count=%d\n", rcp, scenePts.Length());

            // 标注：位姿方框 + 中心十字 + 模型点经位姿映射后的落点
            double a = angImg * PI / 180.0, ca = std::cos(a), sa = std::sin(a);
            drawBox(annots[si], sc.w, sc.h, X, Y, HALF * scl, HALF * scl, angImg, 255);
            drawCross(annots[si], sc.w, sc.h, X, Y, 255, 12);
            drawCross(annots[si], sc.w, sc.h, X, Y, 0, 6);
            for (int i = 0; i < modelPts.Length(); ++i) {
                double u = modelPts[i].x - HALF, v = modelPts[i].y - HALF;   // 模板中心为原点
                double px = X + scl * (ca * u - sa * v);
                double py = Y + scl * (sa * u + ca * v);
                drawDot(annots[si], sc.w, sc.h, px, py);
            }
        }

        // 输入图（@fig-fc-input 的 scene）：取 rotor_002 原图
        saveImg(scenes[0].buf, scenes[0].w, scenes[0].h, 1, "scene");

        // 结果montage：三幅搜索图横排，白色分隔条
        if (OW > 0) {
            int GAP = 6, MWtot = 3 * OW + 2 * GAP;
            std::vector<unsigned char> montage((size_t)MWtot * OH, 255);
            for (int si = 0; si < 3; ++si) {
                int x0 = si * (OW + GAP);
                for (int y = 0; y < OH; ++y)
                    for (int x = 0; x < OW; ++x)
                        montage[(size_t)y * MWtot + (x0 + x)] = annots[si][(size_t)y * OW + x];
            }
            saveImg(montage, MWtot, OH, 1, "feature_matches");
        }
    } else {
        std::printf("SciSvFeatureMatch unusable: no parameter combo yielded a model with >=8 points\n");
    }

    // ======== 2. 颜色匹配：参考色训练 + 12 色块分类（合成，灰度样图无法驱动）========
    std::mt19937 crng(11);  // 颜色部分固定种子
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
    double trueScoreSum[GR] = { 0, 0, 0 };
    double marginSum[GR] = { 0, 0, 0 };
    const int angleExtent = 10;   // 实测 angleExtent=0 间歇 122407002
    if (colorOK) {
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
                SciPoint tl(c * CELL, r * CELL), br((c + 1) * CELL, (r + 1) * CELL);
                roi.GenRect1(tl, br);
                double score[4] = { 0, 0, 0, 0 };
                for (int k = 0; k < 4; ++k) {
                    SciPointArray ctr; SciVarArray ang, sc;
                    long rc = cm.FindColorImageModel(gridImg, roi, cmodel[k], /*minScore*/ 1,
                                                     /*matchCount*/ 1, /*overlapRatio*/ 50,
                                                     /*startAngle*/ 0, angleExtent, /*angleStep*/ 1,
                                                     &ctr, &ang, &sc);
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

    std::printf("CH18 EXAMPLE OK (feature[REAL]: modelPts=%d found=%d/3 selfPosErr=%.2f; "
                "color[SYNTH]: SDK acc=%d/12 raw=%d/12 chroma=%d/12)\n",
                featOK ? modelPts.Length() : 0, featFound, selfPosErr,
                sdkCorrect, rawCorrect, chromaCorrect);
    return 0;
}
