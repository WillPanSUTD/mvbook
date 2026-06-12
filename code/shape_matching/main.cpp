#pragma warning(disable:4828) // SDK 头文件为 GBK 编码
#include "SciData.h"
#include "SciSvScaleShapeMatch.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

static const double PI = 3.14159265358979;

// ---- 灰度缓冲 ----
struct Gray {
    std::vector<unsigned char> buf;
    int w = 0, h = 0;
    unsigned char at(int x, int y) const { return buf[(size_t)y * w + x]; }
};

// 载入真实样图为单通道灰度
static bool loadGray(const char* path, Gray& g) {
    SciImage src;
    if (!src.ReadImage(path)) { std::printf("ReadImage %s failed\n", path); return false; }
    int W = src.Width(), H = src.Height(), ch = src.Channels(), step = src.Step();
    g.w = W; g.h = H; g.buf.assign((size_t)W * H, 0);
    const unsigned char* p = src.ImageData();
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c) {
            const unsigned char* px = p + (size_t)r * step + (size_t)c * ch;
            g.buf[(size_t)r * W + c] = (ch >= 3) ? (unsigned char)(((int)px[0] + px[1] + px[2]) / 3) : px[0];
        }
    return true;
}

// 整数倍盒式降采样（缩小图像，加速 ±180° 搜索并适配书内插图尺寸）
static Gray downsample(const Gray& in, int f) {
    Gray o; o.w = in.w / f; o.h = in.h / f; o.buf.assign((size_t)o.w * o.h, 0);
    for (int y = 0; y < o.h; ++y)
        for (int x = 0; x < o.w; ++x) {
            int s = 0;
            for (int dy = 0; dy < f; ++dy)
                for (int dx = 0; dx < f; ++dx) s += in.at(x * f + dx, y * f + dy);
            o.buf[(size_t)y * o.w + x] = (unsigned char)(s / (f * f));
        }
    return o;
}

// 裁剪子图
static Gray crop(const Gray& in, int x0, int y0, int x1, int y1) {
    Gray o; o.w = x1 - x0; o.h = y1 - y0; o.buf.assign((size_t)o.w * o.h, 0);
    for (int y = 0; y < o.h; ++y)
        for (int x = 0; x < o.w; ++x) o.buf[(size_t)y * o.w + x] = in.at(x0 + x, y0 + y);
    return o;
}

static void saveGray(const Gray& g, const char* name) {
    SciImage img(const_cast<unsigned char*>(g.buf.data()), g.w, g.h, g.w, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\shape_matching\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

static void drawCross(Gray& g, double x, double y, unsigned char val, int len = 9) {
    int cx = (int)(x + 0.5), cy = (int)(y + 0.5);
    for (int d = -len; d <= len; ++d) {
        if (cx + d >= 0 && cx + d < g.w && cy >= 0 && cy < g.h) g.buf[(size_t)cy * g.w + cx + d] = val;
        if (cy + d >= 0 && cy + d < g.h && cx >= 0 && cx < g.w) g.buf[(size_t)(cy + d) * g.w + cx] = val;
    }
}

// 把模型轮廓按位姿 (cx,cy,angImg,s) 回画到图上；轮廓点为模板像素坐标，原点取模板中心
static void drawContours(Gray& g, SciContourArray& contours, double tcx, double tcy,
                         double cx, double cy, double angImg, double s, unsigned char val) {
    double a = angImg * PI / 180.0, ca = std::cos(a), sa = std::sin(a);
    for (int c = 0; c < contours.Length(); ++c) {
        SciContour ct = contours[c];
        SciPointArray pts; ct.ToPointArray(&pts);
        for (int i = 0; i < pts.Length(); ++i) {
            double u = pts[i].x - tcx, v = pts[i].y - tcy;
            int x = (int)(cx + s * (ca * u - sa * v) + 0.5);
            int y = (int)(cy + s * (sa * u + ca * v) + 0.5);
            for (int oy = -1; oy <= 1; ++oy)
                for (int ox = -1; ox <= 1; ++ox) {
                    int xx = x + ox, yy = y + oy;
                    if (xx >= 0 && xx < g.w && yy >= 0 && yy < g.h) g.buf[(size_t)yy * g.w + xx] = val;
                }
        }
    }
}

// 手写 NCC：模板（tw×th，含周边背景）在场景 (x0,y0) 左上角处的归一化互相关
static double nccAt(const Gray& scene, const Gray& tmpl, int x0, int y0) {
    int tw = tmpl.w, th = tmpl.h;
    if (x0 < 0 || y0 < 0 || x0 + tw > scene.w || y0 + th > scene.h) return -2.0;
    double tmean = 0; for (auto v : tmpl.buf) tmean += v; tmean /= (double)tw * th;
    double sum = 0, sum2 = 0, dot = 0, tn2 = 0;
    for (int v = 0; v < th; ++v)
        for (int u = 0; u < tw; ++u) {
            double p = scene.at(x0 + u, y0 + v), tz = tmpl.at(u, v) - tmean;
            sum += p; sum2 += p * p; dot += p * tz; tn2 += tz * tz;
        }
    double n = (double)tw * th, var = sum2 - sum * sum / n;
    if (var <= 1e-9 || tn2 <= 1e-9) return 0.0;
    return dot / (std::sqrt(var) * std::sqrt(tn2));
}

int main() {
    SCIMV::SciSvScaleShapeMatch sm;
    SciROI mask;  // 必须 UNDEF：GenRect1 矩形会报 120001037

    // ===================================================================
    // A. 轮廓匹配：以一枚梯形件为模板，跨 5 张真实样图（不同旋转）定位
    //    样图为黑色剪影零件 + 圆环/齿条干扰件，天然非旋转对称
    // ===================================================================
    const int DF = 4;  // 4024x3036 -> 1006x759
    Gray scene[5];
    for (int i = 0; i < 5; ++i) {
        Gray full; char p[256];
        std::snprintf(p, sizeof(p), "sample\\contour_%03d.jpg", i + 1);
        if (!loadGray(p, full)) return 1;
        scene[i] = downsample(full, DF);
    }
    std::printf("contour scenes: %dx%d (downsampled x%d)\n", scene[0].w, scene[0].h, DF);

    // 模板：样图 1 中部的梯形件（黑剪影），裁出含余白的矩形，整图即模型 ROI
    const int MX0 = 220, MY0 = 75, MX1 = 415, MY1 = 398;
    Gray tmpl = crop(scene[0], MX0, MY0, MX1, MY1);
    double tcx = tmpl.w / 2.0, tcy = tmpl.h / 2.0;
    saveGray(tmpl, "template");
    saveGray(scene[0], "scene");
    std::printf("template: %dx%d  center=(%.1f,%.1f)\n", tmpl.w, tmpl.h, tcx, tcy);

    SciImage tmplImg(tmpl.buf.data(), tmpl.w, tmpl.h, tmpl.w, 1, SCI_IMAGE_8U);
    SciMatchModel model;
    long rc = sm.CreateScaleImageModel(tmplImg, mask, /*pyramidLevel*/ -1,
                                       /*startAngle*/ -180, /*angleExtent*/ 360, /*angleStep*/ 1,
                                       /*startScale*/ 1.0f, /*scaleExtent*/ 0.0f, /*scaleStep*/ 0.05f,
                                       /*lowerContrast*/ -1, /*upperContrast*/ -1,
                                       /*filterCoefficient*/ 3.0f, /*filterLength*/ -1,
                                       /*minContrast*/ -1, /*optimization*/ -1,
                                       /*polarity*/ 0, /*preGeneration*/ 1, &model);
    std::printf("CreateScaleImageModel rc=%ld\n", rc);
    if (rc != 0) { std::printf("create model failed\n"); return 1; }
    SciContourArray modelContours;
    rc = sm.GetScaleTemplateContours(model, /*contourMode*/ 1, &modelContours);
    bool hasContours = (rc == 0 && modelContours.Length() > 0);
    std::printf("GetScaleTemplateContours rc=%ld contours=%d\n", rc, hasContours ? modelContours.Length() : 0);

    // 跨 5 张样图搜索（样图 3 含两枚同型件）
    std::printf("---- contour match across 5 real scenes (model from scene 1) ----\n");
    double scorePlain = -1;            // 样图1 直立实例分数（占位用）
    for (int i = 0; i < 5; ++i) {
        SciImage sImg(scene[i].buf.data(), scene[i].w, scene[i].h, scene[i].w, 1, SCI_IMAGE_8U);
        SciROI sROI; SciPoint tl(0, 0), br(scene[i].w, scene[i].h); sROI.GenRect1(tl, br);
        SciPointArray centers; SciVarArray angles, scales, scores;
        rc = sm.FindScaleImageModel(sImg, sROI, model,
                                    /*startAngle*/ -180, /*angleExtent*/ 360,
                                    /*startScale*/ 1.0f, /*scaleExtent*/ 0.0f,
                                    /*minScore*/ 40, /*matchCount*/ 3, /*overlapRatio*/ 40,
                                    /*subpixel*/ 0, /*endLevel*/ 0, /*clutter*/ 0.0f,
                                    /*coarseScore*/ 35, /*partialThreshold*/ 0.5f, /*spreadWinSize*/ 2,
                                    &centers, &angles, &scales, &scores);
        Gray draw = scene[i];
        std::printf("scene %d: rc=%ld found=%d\n", i + 1, rc, rc == 0 ? centers.Length() : 0);
        for (int k = 0; k < (rc == 0 ? centers.Length() : 0); ++k) {
            double x = centers[k].x, y = centers[k].y;
            double angImg = -angles[k].D(), s = scales[k].D(), sc = scores[k].D();
            std::printf("   match %d: pos=(%.1f,%.1f) angle=%.1f scale=%.3f score=%.1f\n", k, x, y, angImg, s, sc);
            if (i == 0 && k == 0) scorePlain = sc;
            drawCross(draw, x, y, 0);
            if (hasContours) drawContours(draw, modelContours, tcx, tcy, x, y, angImg, s, 130);
        }
        char nm[64]; std::snprintf(nm, sizeof(nm), "match_%03d", i + 1);
        saveGray(draw, nm);
    }

    // NCC 对照：直立模板在样图2 的旋转实例处（按形状匹配解出的中心取窗）相关系数偏低
    {
        SciImage sImg(scene[1].buf.data(), scene[1].w, scene[1].h, scene[1].w, 1, SCI_IMAGE_8U);
        SciROI sROI; SciPoint tl(0, 0), br(scene[1].w, scene[1].h); sROI.GenRect1(tl, br);
        SciPointArray c2; SciVarArray a2, sc2, s2;
        sm.FindScaleImageModel(sImg, sROI, model, -180, 360, 1.0f, 0.0f, 40, 1, 40, 0, 0, 0.0f, 35, 0.5f, 2, &c2, &a2, &s2, &sc2);
        double nccPlain = nccAt(scene[0], tmpl, MX0, MY0);
        double nccRot = -2;
        if (c2.Length() > 0) nccRot = nccAt(scene[1], tmpl, (int)(c2[0].x - tcx + 0.5), (int)(c2[0].y - tcy + 0.5));
        std::printf("NCC(upright template): plain(scene1)=%.4f  rotated-instance(scene2)=%.4f\n", nccPlain, nccRot);
    }

    // ===================================================================
    // B. 遮挡实验：在样图1 的零件上叠加一根合成遮挡条，分数随可见比例衰减
    // ===================================================================
    Gray occ = scene[0];
    int barY0 = (int)(tcy + MY0) - 18, barY1 = (int)(tcy + MY0) + 60; // 横跨零件下段
    int barX0 = MX0 - 10, barX1 = MX1 + 10;
    long occPix = 0, partPix = 0;
    for (int y = 0; y < occ.h; ++y)
        for (int x = 0; x < occ.w; ++x) {
            bool inPart = (x >= MX0 && x < MX1 && y >= MY0 && y < MY1 && scene[0].at(x, y) < 100);
            if (inPart) ++partPix;
            if (y >= barY0 && y < barY1 && x >= barX0 && x < barX1) {
                if (inPart) ++occPix;
                occ.buf[(size_t)y * occ.w + x] = 150; // 中灰遮挡条
            }
        }
    double visFrac = partPix > 0 ? 1.0 - (double)occPix / partPix : 1.0;
    SciImage oImg(occ.buf.data(), occ.w, occ.h, occ.w, 1, SCI_IMAGE_8U);
    SciROI oROI; SciPoint otl(0, 0), obr(occ.w, occ.h); oROI.GenRect1(otl, obr);
    SciPointArray oc; SciVarArray oa, os, oss;
    rc = sm.FindScaleImageModel(oImg, oROI, model, -180, 360, 1.0f, 0.0f,
                                /*minScore*/ 30, 1, 40, 0, 0, 0.0f, /*coarseScore*/ 25, /*partialThreshold*/ 0.4f, 2,
                                &oc, &oa, &os, &oss);
    double scoreOcc = -1;
    std::printf("---- occlusion (synthetic bar over real part, scene1) ----\n");
    std::printf("occlusion bar covers %.1f%% of part area (visible fraction %.2f); find rc=%ld found=%d\n",
                100.0 * (partPix > 0 ? (double)occPix / partPix : 0), visFrac, rc, rc == 0 ? oc.Length() : 0);
    if (rc == 0 && oc.Length() > 0) {
        scoreOcc = oss[0].D();
        double angImg = -oa[0].D(), s = os[0].D();
        std::printf("occluded match: pos=(%.1f,%.1f) angle=%.1f score=%.1f  (plain score=%.1f, ratio=%.2f)\n",
                    oc[0].x, oc[0].y, angImg, scoreOcc, scorePlain, scorePlain > 0 ? scoreOcc / scorePlain : 0);
        drawCross(occ, oc[0].x, oc[0].y, 0);
        if (hasContours) drawContours(occ, modelContours, tcx, tcy, oc[0].x, oc[0].y, angImg, s, 220);
    }
    double nccOccPlain = nccAt(scene[0], tmpl, MX0, MY0);
    double nccOcc = nccAt(occ, tmpl, MX0, MY0);
    std::printf("NCC at part: plain=%.4f  occluded=%.4f\n", nccOccPlain, nccOcc);
    saveGray(occ, "occlusion");

    // ===================================================================
    // C. 尺度匹配：尺度样图 3 张（同一组零件随物距由近到远逐渐变小），
    //    以最大那张(001)的方形接插件建模，在 002/003 中恢复尺度。
    //    真实照片边缘柔和，盒式降采样会把梯度压到对比度阈值以下 -> 全分辨率匹配。
    // ===================================================================
    Gray sc[3];
    for (int i = 0; i < 3; ++i) {
        char p[256]; std::snprintf(p, sizeof(p), "sample\\scale_%03d.jpg", i + 1);
        if (!loadGray(p, sc[i])) return 1;
    }
    std::printf("---- scale matching: square connector across 3 real magnifications ----\n");
    std::printf("scale scenes: %dx%d (full resolution)\n", sc[0].w, sc[0].h);

    // 模板：尺度样图1 的方形接插件（矩形体 + 下凸方舌，深色轮廓、非旋转对称）
    const int SX0 = 760, SY0 = 790, SX1 = 1360, SY1 = 1600;
    Gray stmpl = crop(sc[0], SX0, SY0, SX1, SY1);
    double stcx = stmpl.w / 2.0, stcy = stmpl.h / 2.0;
    SciImage stmplImg(stmpl.buf.data(), stmpl.w, stmpl.h, stmpl.w, 1, SCI_IMAGE_8U);
    SciMatchModel smodel;
    rc = sm.CreateScaleImageModel(stmplImg, mask, /*pyramidLevel 软边缘限两层*/ 2, /*startAngle*/ -45, /*angleExtent*/ 90, 1,
                                  /*startScale*/ 0.55f, /*scaleExtent*/ 0.65f, /*scaleStep*/ 0.05f,
                                  -1, -1, 3.0f, -1, -1, -1, /*polarity*/ 0, 1, &smodel);
    std::printf("CreateScaleImageModel(scale 0.55-1.2) rc=%ld  template %dx%d\n", rc, stmpl.w, stmpl.h);
    if (rc != 0) return 1;
    SciContourArray smc; rc = sm.GetScaleTemplateContours(smodel, 1, &smc);
    bool hasSC = (rc == 0 && smc.Length() > 0);
    std::printf("GetScaleTemplateContours(scale) rc=%ld contours=%d\n", rc, hasSC ? smc.Length() : 0);

    double foundScale[3] = { -1, -1, -1 };
    for (int i = 0; i < 3; ++i) {
        SciImage img(sc[i].buf.data(), sc[i].w, sc[i].h, sc[i].w, 1, SCI_IMAGE_8U);
        SciROI roi; SciPoint tl(0, 0), br(sc[i].w, sc[i].h); roi.GenRect1(tl, br);
        SciPointArray ce; SciVarArray an, scl, sco;
        rc = sm.FindScaleImageModel(img, roi, smodel, -45, 90, /*startScale*/ 0.55f, /*scaleExtent*/ 0.65f,
                                    /*minScore*/ 25, 1, 50, /*subpixel*/ 0, 0, 0.0f, /*coarseScore*/ 20, 0.6f, 2,
                                    &ce, &an, &scl, &sco);
        Gray draw = sc[i];
        std::printf("scale scene %d: rc=%ld found=%d\n", i + 1, rc, rc == 0 ? ce.Length() : 0);
        if (rc == 0 && ce.Length() > 0) {
            double angImg = -an[0].D(), s = scl[0].D(); foundScale[i] = s;
            std::printf("   pos=(%.1f,%.1f) angle=%.1f scale=%.3f score=%.1f\n", ce[0].x, ce[0].y, angImg, s, sco[0].D());
            drawCross(draw, ce[0].x, ce[0].y, 0, 22);
            if (hasSC) drawContours(draw, smc, stcx, stcy, ce[0].x, ce[0].y, angImg, s, 0);
        }
        char nm[64]; std::snprintf(nm, sizeof(nm), "scale_match_%03d", i + 1);
        Gray small = downsample(draw, 2);   // 缩小存图，控制插图体积
        saveGray(small, nm);
    }

    std::printf("CH17 EXAMPLE OK (contour: model from scene1; occ score=%.1f vis=%.2f; scales=%.3f/%.3f/%.3f)\n",
                scoreOcc, visFrac, foundScale[0], foundScale[1], foundScale[2]);
    return 0;
}
