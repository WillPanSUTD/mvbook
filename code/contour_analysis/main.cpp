// 第 24 章 轮廓分析：提取 / 特征 / 操作 / 对比（缺陷检测）
// 真实样图：Smart3「轮廓度+轮廓操作示例方案」椭圆冲压件剪影（2592x1944 灰度）
//   golden.jpg(001) 标准件；test_top.jpg(003) 顶缘两处缺陷；test_bottom.jpg(002) 底缘鼓包
#pragma warning(disable:4828) // SDK 头文件为 GBK 编码，/utf-8 下产生 C4828 警告
#include "SciData.h"
#include "SciSvContourExtraction.h"   // 先包含：依赖 DLL_EXPORTS 未定义走 dllimport
#include "SciSvContourFeature.h"
#include "SciSvContourOperation.h"    // 该头自带 #define DLL_EXPORTS（SDK 笔误），放最后
#include "SciSvContourContrast.h"
#include <cmath>
#include <cstdio>
#include <vector>

// ---------- 载入真实灰度样图 ----------
struct Gray { std::vector<unsigned char> buf; int W = 0, H = 0; };
static bool load(const char* name, Gray* g, SciImage* keep) {
    char path[256]; std::snprintf(path, sizeof(path), "sample\\%s.jpg", name);
    if (!keep->ReadImage(path)) { std::printf("read %s FAIL\n", name); return false; }
    g->W = keep->Width(); g->H = keep->Height();
    int step = keep->Step(), ch = keep->Channels();
    const unsigned char* d = keep->ImageData();
    g->buf.assign((size_t)g->W * g->H, 0);
    for (int y = 0; y < g->H; ++y)
        for (int x = 0; x < g->W; ++x)
            g->buf[(size_t)y * g->W + x] = d[(size_t)y * step + x * ch];
    return true;
}

// ---------- 外部定位（亮区零阶/二阶矩）：与轮廓本身无关的稳健基准 ----------
struct Locator { double cx, cy, angDeg, area; };
static Locator regionLocate(const Gray& g, int thr) {
    double m00 = 0, m10 = 0, m01 = 0;
    for (int y = 0; y < g.H; ++y)
        for (int x = 0; x < g.W; ++x)
            if (g.buf[(size_t)y * g.W + x] >= thr) { m00 += 1; m10 += x; m01 += y; }
    double cx = m10 / m00, cy = m01 / m00;
    double mu20 = 0, mu02 = 0, mu11 = 0;
    for (int y = 0; y < g.H; ++y)
        for (int x = 0; x < g.W; ++x)
            if (g.buf[(size_t)y * g.W + x] >= thr) {
                double dx = x - cx, dy = y - cy;
                mu20 += dx * dx; mu02 += dy * dy; mu11 += dx * dy;
            }
    double ang = 0.5 * std::atan2(2 * mu11, mu20 - mu02) * 180.0 / 3.14159265358979;
    return { cx, cy, ang, m00 };
}

// ---------- 绘图辅助（BGR 彩色画布） ----------
static std::vector<unsigned char> toBGR(const std::vector<unsigned char>& gimg, int w, int h) {
    std::vector<unsigned char> c((size_t)w * h * 3);
    for (size_t i = 0; i < (size_t)w * h; ++i) c[i * 3] = c[i * 3 + 1] = c[i * 3 + 2] = gimg[i];
    return c;
}
static void setPx(std::vector<unsigned char>& c, int w, int h, int x, int y,
                  unsigned char b, unsigned char gc, unsigned char r) {
    if (x < 0 || x >= w || y < 0 || y >= h) return;
    size_t i = ((size_t)y * w + x) * 3;
    c[i] = b; c[i + 1] = gc; c[i + 2] = r;
}
static void drawDot(std::vector<unsigned char>& c, int w, int h, double x, double y, int half,
                    unsigned char b, unsigned char gc, unsigned char r) {
    int cx = (int)(x + 0.5), cy = (int)(y + 0.5);
    for (int dy = -half; dy <= half; ++dy)
        for (int dx = -half; dx <= half; ++dx)
            setPx(c, w, h, cx + dx, cy + dy, b, gc, r);
}
static void drawCross(std::vector<unsigned char>& c, int w, int h, double x, double y, int arm,
                      unsigned char b, unsigned char gc, unsigned char r) {
    int cx = (int)(x + 0.5), cy = (int)(y + 0.5);
    for (int d = -arm; d <= arm; ++d) {
        for (int t = -1; t <= 1; ++t) {
            setPx(c, w, h, cx + d, cy + t, b, gc, r);
            setPx(c, w, h, cx + t, cy + d, b, gc, r);
        }
    }
}
static bool saveBGR(std::vector<unsigned char>& buf, int w, int h, const char* name) {
    SciImage img(buf.data(), w * 3, h, w, 3, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\contour_analysis\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); return false; }
    return true;
}
static bool saveGray(const Gray& g, const char* name) {
    SciImage img(const_cast<unsigned char*>(g.buf.data()), g.W, g.H, g.W, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\contour_analysis\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); return false; }
    return true;
}

static int longestIdx(SciContourArray& arr) {
    int bi = -1; double bp = -1;
    for (int i = 0; i < arr.Length(); ++i) {
        SciContour c = arr[i];
        if (c.Perimeter() > bp) { bp = c.Perimeter(); bi = i; }
    }
    return bi;
}

// 提取最长闭合轮廓
static bool extractMain(SCIMV::SciSvContourExtraction& ext, SciImage& src, const Gray& g,
                        const char* tag, SciContour* out) {
    SciROI full; SciPoint tl(0, 0), br(g.W, g.H); full.GenRect1(tl, br);
    SciContourArray all;
    long rc = ext.ExtractContours(src, full, /*precision 亚像素*/0, /*canny*/1,
        /*filterCoeff*/2.0, /*lowThreshold*/20, /*highThreshold*/40,
        /*minContourLength*/600, /*maxContourLength*/100000, &all);
    std::printf("ExtractContours(%s) rc=%ld contours=%d\n", tag, rc, all.Length());
    if (rc != 0 || all.Length() < 1) return false;
    *out = all[longestIdx(all)];
    std::printf("  %s contour: %d pts, perimeter=%.1f\n", tag, out->Length(), out->Perimeter());
    return true;
}

int main() {
    Gray gM, gTop, gBot; SciImage srcM, srcTop, srcBot;
    if (!load("golden", &gM, &srcM))        return 1;
    if (!load("test_top", &gTop, &srcTop))  return 1;
    if (!load("test_bottom", &gBot, &srcBot)) return 1;
    std::printf("images: golden %dx%d, test_top %dx%d, test_bottom %dx%d\n",
                gM.W, gM.H, gTop.W, gTop.H, gBot.W, gBot.H);
    if (!saveGray(gM, "scene_master")) return 2;
    if (!saveGray(gTop, "scene_test")) return 2;

    // ---------- 外部定位：亮区矩（缺陷不参与，稳健基准） ----------
    const int THR = 128;
    Locator locM = regionLocate(gM, THR), locTop = regionLocate(gTop, THR), locBot = regionLocate(gBot, THR);
    std::printf("locate golden : center=(%.2f,%.2f) angle=%.3f deg area=%.0f px\n", locM.cx, locM.cy, locM.angDeg, locM.area);
    std::printf("locate top    : center=(%.2f,%.2f) angle=%.3f deg area=%.0f px (dCenter=%.2f px)\n",
                locTop.cx, locTop.cy, locTop.angDeg, locTop.area,
                std::sqrt((locTop.cx - locM.cx) * (locTop.cx - locM.cx) + (locTop.cy - locM.cy) * (locTop.cy - locM.cy)));
    std::printf("locate bottom : center=(%.2f,%.2f) angle=%.3f deg area=%.0f px (dCenter=%.2f px)\n",
                locBot.cx, locBot.cy, locBot.angDeg, locBot.area,
                std::sqrt((locBot.cx - locM.cx) * (locBot.cx - locM.cx) + (locBot.cy - locM.cy) * (locBot.cy - locM.cy)));

    // ---------- 1. 轮廓提取（亚像素 Canny） ----------
    SCIMV::SciSvContourExtraction ext;
    SciContour mC, topC, botC;
    if (!extractMain(ext, srcM, gM, "master", &mC)) return 1;
    if (!extractMain(ext, srcTop, gTop, "test_top", &topC)) return 1;
    if (!extractMain(ext, srcBot, gBot, "test_bottom", &botC)) return 1;

    SciPointArray mPts, topPts;
    mC.ToPointArray(&mPts);
    topC.ToPointArray(&topPts);

    {   // contours.png：左=标准件+绿色轮廓，右=测试件(顶缘)+橙色轮廓
        int GW = 2 * gM.W, H = gM.H;
        std::vector<unsigned char> g((size_t)GW * H);
        for (int r = 0; r < H; ++r)
            for (int c = 0; c < gM.W; ++c) {
                g[(size_t)r * GW + c] = gM.buf[(size_t)r * gM.W + c];
                g[(size_t)r * GW + gM.W + c] = gTop.buf[(size_t)r * gTop.W + c];
            }
        auto canvas = toBGR(g, GW, H);
        for (int i = 0; i < mPts.Length(); ++i)   drawDot(canvas, GW, H, mPts[i].x, mPts[i].y, 2, 0, 220, 0);
        for (int i = 0; i < topPts.Length(); ++i) drawDot(canvas, GW, H, topPts[i].x + gM.W, topPts[i].y, 2, 0, 140, 255);
        if (!saveBGR(canvas, GW, H, "contours")) return 2;
    }

    // ---------- 2. 轮廓特征（标准件轮廓） ----------
    SCIMV::SciSvContourFeature feat;
    double area = 0, perim = 0, circ = 0, rectg = 0;
    SciPoint center, gravity; double orient = 0;
    long rc;
    rc = feat.GetContourArea(mC, &area);          std::printf("GetContourArea rc=%ld area=%.1f\n", rc, area); if (rc) return 1;
    rc = feat.GetContourPerimeter(mC, &perim);    std::printf("GetContourPerimeter rc=%ld perimeter=%.2f\n", rc, perim); if (rc) return 1;
    rc = feat.GetContourCenter(mC, &center);      std::printf("GetContourCenter rc=%ld center=(%.2f,%.2f)\n", rc, center.x, center.y); if (rc) return 1;
    rc = feat.GetGravityAndOrientation(mC, &gravity, &orient);
    std::printf("GetGravityAndOrientation rc=%ld gravity=(%.2f,%.2f) orientation=%.2f deg\n", rc, gravity.x, gravity.y, orient); if (rc) return 1;
    rc = feat.GetContourCircularity(mC, &circ);   std::printf("GetContourCircularity rc=%ld circularity=%.3f\n", rc, circ); if (rc) return 1;
    rc = feat.GetContourRectangularity(mC, &rectg); std::printf("GetContourRectangularity rc=%ld rectangularity=%.3f\n", rc, rectg); if (rc) return 1;
    SciPoint rcCenter; double rw = 0, rh = 0, rang = 0;
    rc = feat.GetSmallestRect(mC, &rcCenter, &rw, &rh, &rang);
    std::printf("GetSmallestRect rc=%ld center=(%.1f,%.1f) w=%.1f h=%.1f angle=%.2f\n", rc, rcCenter.x, rcCenter.y, rw, rh, rang); if (rc) return 1;

    // ---------- 3. 轮廓操作：平滑 / 重采样 / 线弧分段 ----------
    SCIMV::SciSvContourOperation op;
    SciContourArray mOne; mOne.Append(mC);

    SciContourArray smoothed;
    rc = op.SmoothContours(mOne, /*window*/31, &smoothed);
    std::printf("SmoothContours rc=%ld\n", rc);
    if (rc != 0 || smoothed.Length() < 1) return 1;
    SciContour smC = smoothed[0];
    std::printf("  smooth: pts %d -> %d, perimeter %.2f -> %.2f\n", mC.Length(), smC.Length(), mC.Perimeter(), smC.Perimeter());

    SciContourArray sampled;
    rc = op.SampleContour(mOne, /*method 目标点数降采样*/1, /*sampleSize*/300.0, &sampled);
    std::printf("SampleContour rc=%ld\n", rc);
    if (rc != 0 || sampled.Length() < 1) return 1;
    SciContour spC = sampled[0];
    std::printf("  sample(target=300): pts %d -> %d\n", mC.Length(), spC.Length());

    SciContourArray segs; SciVarArray segType;
    rc = op.SegmentContours(mOne, /*smooth*/5, /*maxLineDistance1*/8.0f, /*maxLineDistance2*/4.0f, &segs, &segType);
    std::printf("SegmentContours rc=%ld segments=%d\n", rc, segs.Length());
    if (rc != 0 || segs.Length() < 1) return 1;
    int nLine = 0, nArc = 0;
    for (int i = 0; i < segType.Length(); ++i) (segType[i].I() == 0 ? nLine : nArc)++;
    std::printf("  segment types: %d lines + %d arcs\n", nLine, nArc);

    {   // contour_ops.png：分段（直线段绿/圆弧段红）+ 重采样点（白）
        auto canvas = toBGR(gM.buf, gM.W, gM.H);
        for (int i = 0; i < segs.Length(); ++i) {
            SciContour sc = segs[i]; SciPointArray sp; sc.ToPointArray(&sp);
            bool isLine = (i < segType.Length() && segType[i].I() == 0);
            for (int k = 0; k < sp.Length(); ++k)
                drawDot(canvas, gM.W, gM.H, sp[k].x, sp[k].y, 3, 0, isLine ? 220 : 0, isLine ? 0 : 255);
        }
        SciPointArray spPts; spC.ToPointArray(&spPts);
        for (int k = 0; k < spPts.Length(); ++k)
            drawDot(canvas, gM.W, gM.H, spPts[k].x, spPts[k].y, 1, 255, 255, 0); // 重采样点：青色（周期性刻度）
        if (!saveBGR(canvas, gM.W, gM.H, "contour_ops")) return 2;
    }

    // ---------- 4. 轮廓对比（缺陷检测）：测试件 vs 标准件 ----------
    SCIMV::SciSvContourContrast cmp;
    const double maxDis = 5.0;   // 偏差容差 5px：超过即判缺陷

    // 外部定位基准：master/test 各自亮区矩中心 + 主轴角（缺陷不参与，稳健配准）
    SciPoint refM(locM.cx, locM.cy), refTop(locTop.cx, locTop.cy);

    // 顶缘缺陷件对比
    SciContourArray topOne; topOne.Append(topC);
    SciPointArray maxPair, minPair;
    SciVarArray maxOff, results, minOff, avgOff;
    Sci2DVarArray allOff;
    rc = cmp.ContrastContour(topOne, mOne, refM, refTop, locM.angDeg, locTop.angDeg, maxDis, /*outputMode*/0,
                             &maxPair, &maxOff, &results, &minPair, &minOff, &avgOff, &allOff);
    std::printf("ContrastContour(test_top, outputMode=0) rc=%ld\n", rc);
    if (rc != 0) return 1;
    std::printf("  maxPair=%d maxOff=%d results=%d allOff=%d\n", maxPair.Length(), maxOff.Length(), results.Length(), allOff.Length());
    double devMaxSDK = (maxOff.Length() > 0) ? maxOff[0].D() : -1;
    long   pass      = (results.Length() > 0) ? results[0].L() : -1;
    std::printf("  SDK max deviation=%.3f px, result=%ld (0=NG,1=OK)\n", devMaxSDK, pass);
    if (maxPair.Length() >= 1) std::printf("  max-dev point (test)=(%.2f,%.2f)\n", maxPair[0].x, maxPair[0].y);
    double sdkAvgOff = (avgOff.Length() > 0) ? avgOff[0].D() : -1.0;
    std::printf("  SDK avgOff=%.3f px (suspect; self-computed mean below)\n", sdkAvgOff);

    // 逐点偏差（绝对值）：优先 SDK allPointsOffset，长度不符则回退最近点
    std::vector<double> dev(topPts.Length(), 0.0);
    bool sdkPerPoint = (allOff.Length() >= 1 && allOff[0].Length() == topPts.Length());
    if (sdkPerPoint) {
        SciVarArray a = allOff[0];
        for (int i = 0; i < topPts.Length(); ++i) dev[i] = std::fabs(a[i].D());
        std::printf("  per-point deviations: SDK allPointsOffset (%d values)\n", allOff[0].Length());
    } else {
        std::printf("  per-point deviations: allPointsOffset len=%d (mismatch), fallback to nearest-point\n",
                    allOff.Length() >= 1 ? allOff[0].Length() : -1);
        for (int i = 0; i < topPts.Length(); ++i) {
            double best = 1e18;
            for (int j = 0; j < mPts.Length(); ++j) {
                double dx = topPts[i].x - mPts[j].x, dy = topPts[i].y - mPts[j].y, d2 = dx * dx + dy * dy;
                if (d2 < best) best = d2;
            }
            dev[i] = std::sqrt(best);
        }
    }
    double sum = 0, mx = 0; int mi = 0;
    for (int i = 0; i < (int)dev.size(); ++i) { sum += dev[i]; if (dev[i] > mx) { mx = dev[i]; mi = i; } }
    double meanDev = sum / dev.size();
    std::printf("  per-point stats: max=%.3f px @(%.2f,%.2f), mean=%.3f px\n", mx, topPts[mi].x, topPts[mi].y, meanDev);

    // 缺陷段定位：偏差>容差的连续点段（容许 30 点间隙）
    int nDefects = 0;
    {
        int i = 0, N = (int)dev.size();
        while (i < N) {
            if (dev[i] <= maxDis) { ++i; continue; }
            int j = i, lastBad = i; double segMax = 0; int segMaxIdx = i;
            while (j < N && j - lastBad <= 30) {
                if (dev[j] > maxDis) { lastBad = j; if (dev[j] > segMax) { segMax = dev[j]; segMaxIdx = j; } }
                ++j;
            }
            ++nDefects;
            std::printf("  defect#%d: pts[%d..%d] near (%.0f,%.0f)-(%.0f,%.0f), peak=%.3f px @(%.0f,%.0f)\n",
                        nDefects, i, lastBad, topPts[i].x, topPts[i].y, topPts[lastBad].x, topPts[lastBad].y,
                        segMax, topPts[segMaxIdx].x, topPts[segMaxIdx].y);
            i = lastBad + 1;
        }
    }

    SciContourArray overs;
    rc = cmp.GetOverThresholdContours(&overs);
    std::printf("GetOverThresholdContours rc=%ld segments=%d\n", rc, overs.Length());

    SciContourArray aligned;
    long rcT = cmp.GetTransformationContour(&aligned);
    std::printf("GetTransformationContour rc=%ld contours=%d\n", rcT, aligned.Length());

    // ---------- 第二个测试件：底缘鼓包件（同一标准件对比，复用样图） ----------
    {
        SciContourArray botOne; botOne.Append(botC);
        SciPoint refBot(locBot.cx, locBot.cy);
        SciPointArray mp2, np2; SciVarArray mo2, rs2, no2, ao2; Sci2DVarArray all2;
        long rcB = cmp.ContrastContour(botOne, mOne, refM, refBot, locM.angDeg, locBot.angDeg, maxDis, 0,
                                       &mp2, &mo2, &rs2, &np2, &no2, &ao2, &all2);
        SciPointArray botPts; botC.ToPointArray(&botPts);
        double bsum = 0, bmx = 0; int bmi = 0, bN = 0;
        if (all2.Length() >= 1) {
            SciVarArray a = all2[0];
            for (int i = 0; i < a.Length(); ++i) { double d = std::fabs(a[i].D()); bsum += d; if (d > bmx) { bmx = d; bmi = i; } ++bN; }
        }
        long bpass = (rs2.Length() > 0) ? rs2[0].L() : -1;
        std::printf("test_bottom vs master: rc=%ld maxDev=%.3f px @(%.0f,%.0f) meanDev=%.3f px result=%ld\n",
                    rcB, bmx, (bmi < botPts.Length() ? botPts[bmi].x : -1), (bmi < botPts.Length() ? botPts[bmi].y : -1),
                    bN ? bsum / bN : -1, bpass);
    }

    // ---------- 探针 (a): 用各自轮廓重心做配准（教学对比） ----------
    {
        SciPoint gT; double oT = 0; feat.GetGravityAndOrientation(topC, &gT, &oT);
        SciPointArray mpG, npG; SciVarArray moG, rsG, noG, aoG; Sci2DVarArray aoffG;
        long rcG = cmp.ContrastContour(topOne, mOne, gravity, gT, orient, oT, maxDis, 0,
                                       &mpG, &moG, &rsG, &npG, &noG, &aoG, &aoffG);
        double gshX = gT.x - gravity.x, gshY = gT.y - gravity.y, gsh = std::sqrt(gshX * gshX + gshY * gshY);
        double sMax = 0, sMean = 0; int sN = 0;
        if (aoffG.Length() >= 1) { SciVarArray a = aoffG[0]; for (int i = 0; i < a.Length(); ++i) { double d = std::fabs(a[i].D()); sMean += d; if (d > sMax) sMax = d; ++sN; } if (sN) sMean /= sN; }
        std::printf("probe(a) own-centroid: rc=%ld maxOff=%.3f px meanOff=%.3f px contourGravShift=%.3f px (vs externLocShift=%.3f px)\n",
                    rcG, sMax, sMean, gsh,
                    std::sqrt((locTop.cx - locM.cx) * (locTop.cx - locM.cx) + (locTop.cy - locM.cy) * (locTop.cy - locM.cy)));
    }

    // ---------- 探针 (b): outputMode=3（已知垃圾输出） ----------
    {
        SciPointArray mp3, np3; SciVarArray mo3, rs3, no3, ao3; Sci2DVarArray all3;
        long rc3 = cmp.ContrastContour(topOne, mOne, refM, refTop, locM.angDeg, locTop.angDeg, maxDis, 3,
                                       &mp3, &mo3, &rs3, &np3, &no3, &ao3, &all3);
        double junkMax = (mo3.Length() > 0) ? mo3[0].D() : -1.0;
        long junkRes = (rs3.Length() > 0) ? rs3[0].L() : -1;
        std::printf("probe(b) mode=3 (known-garbage): rc=%ld maxOff=%.3f (meaningless) results=%ld (misread)\n", rc3, junkMax, junkRes);
    }

    {   // contour_compare.png：测试件(顶缘) + 对齐标准轮廓(蓝) + 逐点偏差(绿/黄/红) + 最大偏差十字
        auto canvas = toBGR(gTop.buf, gTop.W, gTop.H);
        if (rcT == 0)
            for (int i = 0; i < aligned.Length(); ++i) {
                SciContour ac = aligned[i]; SciPointArray ap; ac.ToPointArray(&ap);
                for (int k = 0; k < ap.Length(); ++k) drawDot(canvas, gTop.W, gTop.H, ap[k].x, ap[k].y, 2, 255, 80, 0);
            }
        for (int i = 0; i < topPts.Length(); ++i) {
            if (dev[i] > maxDis)     drawDot(canvas, gTop.W, gTop.H, topPts[i].x, topPts[i].y, 3, 0, 0, 255);
            else if (dev[i] > 2.0)   drawDot(canvas, gTop.W, gTop.H, topPts[i].x, topPts[i].y, 2, 0, 220, 220);
            else                     drawDot(canvas, gTop.W, gTop.H, topPts[i].x, topPts[i].y, 2, 0, 220, 0);
        }
        drawCross(canvas, gTop.W, gTop.H, topPts[mi].x, topPts[mi].y, 24, 0, 0, 255);
        if (!saveBGR(canvas, gTop.W, gTop.H, "contour_compare")) return 2;
    }

    std::printf("CH24 EXAMPLE OK (master: %d pts area=%.0f perim=%.0f rectg=%.3f; "
                "test_top: maxDev=%.2f px meanDev=%.2f px defects=%d result=%s)\n",
                mC.Length(), area, perim, rectg, mx, meanDev, nDefects, pass == 0 ? "NG" : "OK");
    return 0;
}
