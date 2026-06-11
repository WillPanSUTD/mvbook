// 第 24 章 轮廓分析：提取 / 特征 / 操作 / 对比（缺陷检测）
#pragma warning(disable:4828) // SDK 头文件为 GBK 编码，/utf-8 下产生 C4828 警告
#include "SciData.h"
#include "SciSvContourExtraction.h"   // 先包含：依赖 DLL_EXPORTS 未定义走 dllimport
#include "SciSvContourFeature.h"
#include "SciSvContourOperation.h"    // 该头自带 #define DLL_EXPORTS（SDK 笔误），放最后
#include "SciSvContourContrast.h"
#include <cmath>
#include <cstdio>
#include <random>
#include <vector>

static const int W = 480, H = 360;
static const double PCX = 240, PCY = 180;   // 板件中心
static const double PHW = 150, PHH = 90;    // 半宽 / 半高
static const double PR = 28;                // 圆角半径
// 顶边两个矩形槽口：A x∈[165,200]，B x∈[285,320]；标准件深 20
// 测试件缺陷：槽口 B 变形（深 20→12）+ 右边缘 y=210 处 4px 高斯凸起（σ=10）

struct PartSpec { double notchBDepth; double bumpAmp; };

static bool insidePart(double x, double y, const PartSpec& s) {
    double dx = std::fabs(x - PCX), dy = std::fabs(y - PCY);
    bool in;
    if (dx > PHW || dy > PHH) in = false;
    else if (dx <= PHW - PR || dy <= PHH - PR) in = true;
    else {
        double ex = dx - (PHW - PR), ey = dy - (PHH - PR);
        in = (ex * ex + ey * ey <= PR * PR);
    }
    if (!in && s.bumpAmp > 0) {                       // 右边缘凸起（仅测试件）
        double right = PCX + PHW;
        double prof = s.bumpAmp * std::exp(-(y - 210.0) * (y - 210.0) / (2.0 * 10.0 * 10.0));
        if (x >= right && x <= right + prof && std::fabs(y - PCY) <= PHH - PR) in = true;
    }
    if (!in) return false;
    double top = PCY - PHH;
    if (x >= 165 && x <= 200 && y <= top + 20)            return false; // 槽口 A
    if (x >= 285 && x <= 320 && y <= top + s.notchBDepth) return false; // 槽口 B
    return true;
}

// 3x3 超采样抗锯齿渲染（亚像素提取需要平滑灰度过渡）+ 高斯噪声 σ=4
static std::vector<unsigned char> makeScene(const PartSpec& s, unsigned seed) {
    std::vector<unsigned char> img(W * H);
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c) {
            int cnt = 0;
            for (int sy = -1; sy <= 1; ++sy)
                for (int sx = -1; sx <= 1; ++sx)
                    if (insidePart(c + sx / 3.0, r + sy / 3.0, s)) ++cnt;
            double v = 200.0 + cnt / 9.0 * (70.0 - 200.0);
            img[r * W + c] = (unsigned char)(v + 0.5);
        }
    std::mt19937 rng(seed);
    std::normal_distribution<double> noise(0.0, 4.0);
    for (auto& p : img) {
        int v = (int)(p + noise(rng) + 0.5);
        p = (unsigned char)(v < 0 ? 0 : (v > 255 ? 255 : v));
    }
    return img;
}

// ---------- 绘图辅助（BGR 彩色画布） ----------
static std::vector<unsigned char> toBGR(const std::vector<unsigned char>& g, int w, int h) {
    std::vector<unsigned char> c(w * h * 3);
    for (int i = 0; i < w * h; ++i) c[i * 3] = c[i * 3 + 1] = c[i * 3 + 2] = g[i];
    return c;
}
static void setPx(std::vector<unsigned char>& c, int w, int h, int x, int y,
                  unsigned char b, unsigned char g, unsigned char r) {
    if (x < 0 || x >= w || y < 0 || y >= h) return;
    int i = (y * w + x) * 3;
    c[i] = b; c[i + 1] = g; c[i + 2] = r;
}
static void drawDot(std::vector<unsigned char>& c, int w, int h, double x, double y, int half,
                    unsigned char b, unsigned char g, unsigned char r) {
    int cx = (int)(x + 0.5), cy = (int)(y + 0.5);
    for (int dy = -half; dy <= half; ++dy)
        for (int dx = -half; dx <= half; ++dx)
            setPx(c, w, h, cx + dx, cy + dy, b, g, r);
}
static void drawCross(std::vector<unsigned char>& c, int w, int h, double x, double y,
                      unsigned char b, unsigned char g, unsigned char r) {
    int cx = (int)(x + 0.5), cy = (int)(y + 0.5);
    for (int d = -5; d <= 5; ++d) {
        setPx(c, w, h, cx + d, cy, b, g, r);
        setPx(c, w, h, cx, cy + d, b, g, r);
    }
}
static bool saveGray(std::vector<unsigned char>& buf, const char* name) {
    SciImage img(buf.data(), W, H, W, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\contour_analysis\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); return false; }
    return true;
}
static bool saveBGR(std::vector<unsigned char>& buf, int w, int h, const char* name) {
    SciImage img(buf.data(), w * 3, h, w, 3, SCI_IMAGE_8U);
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

int main() {
    PartSpec master = { 20.0, 0.0 };
    PartSpec test   = { 12.0, 4.0 };   // 槽口 B 浅 8px + 右缘 4px 凸起
    auto bufM = makeScene(master, 7);
    auto bufT = makeScene(test, 11);
    if (!saveGray(bufM, "scene_master")) return 2;
    if (!saveGray(bufT, "scene_test"))   return 2;

    SciImage srcM(bufM.data(), W, H, W, 1, SCI_IMAGE_8U);
    SciImage srcT(bufT.data(), W, H, W, 1, SCI_IMAGE_8U);
    SciROI fullROI;
    SciPoint tl(0, 0), br(W, H);       // GenRect1 右下角为排他端点：全图传 (W,H)
    fullROI.GenRect1(tl, br);

    // ---------- 1. 轮廓提取（亚像素 Canny） ----------
    SCIMV::SciSvContourExtraction ext;
    SciContourArray mAll, tAll;
    long rc = ext.ExtractContours(srcM, fullROI, /*precision 亚像素*/0, /*canny*/1,
        /*filterCoeff*/2.0, /*lowThreshold*/20, /*highThreshold*/40,
        /*minContourLength*/200, /*maxContourLength*/100000, &mAll);
    std::printf("ExtractContours(master) rc=%ld contours=%d\n", rc, mAll.Length());
    if (rc != 0 || mAll.Length() < 1) return 1;
    rc = ext.ExtractContours(srcT, fullROI, 0, 1, 2.0, 20, 40, 200, 100000, &tAll);
    std::printf("ExtractContours(test)   rc=%ld contours=%d\n", rc, tAll.Length());
    if (rc != 0 || tAll.Length() < 1) return 1;

    SciContour mC = mAll[longestIdx(mAll)];
    SciContour tC = tAll[longestIdx(tAll)];
    std::printf("master contour: %d pts, perimeter=%.1f\n", mC.Length(), mC.Perimeter());
    std::printf("test   contour: %d pts, perimeter=%.1f\n", tC.Length(), tC.Perimeter());

    SciPointArray mPts, tPts;
    mC.ToPointArray(&mPts);
    tC.ToPointArray(&tPts);

    {   // contours.png：左=标准件+绿色轮廓，右=测试件+橙色轮廓
        int GW = 2 * W;
        std::vector<unsigned char> g(GW * H);
        for (int r = 0; r < H; ++r) {
            for (int c = 0; c < W; ++c) { g[r * GW + c] = bufM[r * W + c]; g[r * GW + W + c] = bufT[r * W + c]; }
        }
        auto canvas = toBGR(g, GW, H);
        for (int i = 0; i < mPts.Length(); ++i)
            drawDot(canvas, GW, H, mPts[i].x, mPts[i].y, 0, 0, 220, 0);
        for (int i = 0; i < tPts.Length(); ++i)
            drawDot(canvas, GW, H, tPts[i].x + W, tPts[i].y, 0, 0, 140, 255);
        if (!saveBGR(canvas, GW, H, "contours")) return 2;
    }

    // ---------- 2. 轮廓特征（标准件轮廓） ----------
    SCIMV::SciSvContourFeature feat;
    double area = 0, perim = 0, circ = 0, rectg = 0;
    SciPoint center, gravity;
    double orient = 0;
    rc = feat.GetContourArea(mC, &area);          std::printf("GetContourArea rc=%ld area=%.1f\n", rc, area);
    if (rc != 0) return 1;
    rc = feat.GetContourPerimeter(mC, &perim);    std::printf("GetContourPerimeter rc=%ld perimeter=%.2f\n", rc, perim);
    if (rc != 0) return 1;
    rc = feat.GetContourCenter(mC, &center);      std::printf("GetContourCenter rc=%ld center=(%.2f,%.2f)\n", rc, center.x, center.y);
    if (rc != 0) return 1;
    rc = feat.GetGravityAndOrientation(mC, &gravity, &orient);
    std::printf("GetGravityAndOrientation rc=%ld gravity=(%.2f,%.2f) orientation=%.2f deg\n", rc, gravity.x, gravity.y, orient);
    if (rc != 0) return 1;
    rc = feat.GetContourCircularity(mC, &circ);   std::printf("GetContourCircularity rc=%ld circularity=%.3f\n", rc, circ);
    if (rc != 0) return 1;
    rc = feat.GetContourRectangularity(mC, &rectg); std::printf("GetContourRectangularity rc=%ld rectangularity=%.3f\n", rc, rectg);
    if (rc != 0) return 1;
    SciPoint rcCenter; double rw = 0, rh = 0, rang = 0;
    rc = feat.GetSmallestRect(mC, &rcCenter, &rw, &rh, &rang);
    std::printf("GetSmallestRect rc=%ld center=(%.1f,%.1f) w=%.1f h=%.1f angle=%.2f\n", rc, rcCenter.x, rcCenter.y, rw, rh, rang);
    if (rc != 0) return 1;

    // ---------- 3. 轮廓操作：平滑 / 重采样 / 线弧分段 ----------
    SCIMV::SciSvContourOperation op;
    SciContourArray mOne; mOne.Append(mC);

    SciContourArray smoothed;
    rc = op.SmoothContours(mOne, /*window*/11, &smoothed);
    std::printf("SmoothContours rc=%ld\n", rc);
    if (rc != 0 || smoothed.Length() < 1) return 1;
    SciContour smC = smoothed[0];
    std::printf("  smooth: pts %d -> %d, perimeter %.2f -> %.2f\n",
                mC.Length(), smC.Length(), mC.Perimeter(), smC.Perimeter());

    SciContourArray sampled;
    rc = op.SampleContour(mOne, /*method 目标点数*/1, /*sampleSize*/200.0, &sampled);
    std::printf("SampleContour rc=%ld\n", rc);
    if (rc != 0 || sampled.Length() < 1) return 1;
    SciContour spC = sampled[0];
    std::printf("  sample(target=200): pts %d -> %d\n", mC.Length(), spC.Length());

    SciContourArray segs;
    SciVarArray segType;
    rc = op.SegmentContours(mOne, /*smooth*/5, /*maxLineDistance1*/4.0f, /*maxLineDistance2*/2.0f, &segs, &segType);
    std::printf("SegmentContours rc=%ld segments=%d\n", rc, segs.Length());
    if (rc != 0 || segs.Length() < 1) return 1;
    int nLine = 0, nArc = 0;
    for (int i = 0; i < segType.Length(); ++i) (segType[i].I() == 0 ? nLine : nArc)++;
    std::printf("  segment types: %d lines + %d arcs\n", nLine, nArc);

    {   // contour_ops.png：分段结果（直线段绿色 / 圆弧段红色），重采样点画白色小方块
        auto canvas = toBGR(bufM, W, H);
        for (int i = 0; i < segs.Length(); ++i) {
            SciContour sc = segs[i];
            SciPointArray sp; sc.ToPointArray(&sp);
            bool isLine = (i < segType.Length() && segType[i].I() == 0);
            for (int k = 0; k < sp.Length(); ++k)
                drawDot(canvas, W, H, sp[k].x, sp[k].y, 1,
                        isLine ? 0 : 0, isLine ? 220 : 0, isLine ? 0 : 255);
        }
        SciPointArray spPts; spC.ToPointArray(&spPts);
        for (int k = 0; k < spPts.Length(); ++k)
            drawDot(canvas, W, H, spPts[k].x, spPts[k].y, 0, 255, 255, 255);
        if (!saveBGR(canvas, W, H, "contour_ops")) return 2;
    }

    // ---------- 4. 轮廓对比（缺陷检测）：测试件 vs 标准件 ----------
    SciContourArray tOne; tOne.Append(tC);
    SciPoint gT; double oT = 0;
    rc = feat.GetGravityAndOrientation(tC, &gT, &oT);
    std::printf("test gravity=(%.2f,%.2f) orientation=%.2f (rc=%ld)\n", gT.x, gT.y, oT, rc);
    if (rc != 0) return 1;

    SCIMV::SciSvContourContrast cmp;
    const double maxDis = 2.0;   // 偏差容差 2px：超过即判缺陷
    // 实测 outputMode 语义：0 时 maxOff 为无符号最大偏差、results 判定正确（超差=0 不合格）、
    // maxPair[0] 为最大偏差点；3 时各标量输出为带符号杂值不可用。allPointsOffset 各模式均输出
    // 完整逐点带符号偏差（长度=测试轮廓点数），均值统计自算更可靠（avgOff 数值存疑）。
    // 基准点/角：两幅场景中工件位姿相同（产线上由定位匹配提供），故传相同基准做恒等配准；
    // 若用各自重心配准，缺陷本身会使测试件重心偏移 ~1.5px 并污染全部逐点偏差
    SciPointArray maxPair, minPair;
    SciVarArray maxOff, results, minOff, avgOff;
    Sci2DVarArray allOff;
    rc = cmp.ContrastContour(tOne, mOne, gravity, gravity, orient, orient, maxDis, /*outputMode*/0,
                             &maxPair, &maxOff, &results, &minPair, &minOff, &avgOff, &allOff);
    std::printf("ContrastContour(outputMode=0) rc=%ld\n", rc);
    if (rc != 0) return 1;
    std::printf("  maxPair=%d maxOff=%d results=%d allOff=%d\n",
                maxPair.Length(), maxOff.Length(), results.Length(), allOff.Length());
    double devMax = (maxOff.Length() > 0) ? maxOff[0].D() : -1;
    long   pass   = (results.Length() > 0) ? results[0].L() : -1;
    std::printf("  SDK max deviation=%.3f px, result=%ld (0=NG,1=OK)\n", devMax, pass);
    if (maxPair.Length() >= 1)
        std::printf("  max-dev point (test)=(%.2f,%.2f)\n", maxPair[0].x, maxPair[0].y);
    double sdkAvgOff = (avgOff.Length() > 0) ? avgOff[0].D() : -1.0;
    std::printf("  SDK avgOff=%.3f px (for documentation; self-computed mean=see below)\n", sdkAvgOff);

    // 逐点偏差（取绝对值）：优先 SDK allPointsOffset；若长度不符则手算最近点偏差（备用方案）
    std::vector<double> dev(tPts.Length(), 0.0);
    bool sdkPerPoint = (allOff.Length() >= 1 && allOff[0].Length() == tPts.Length());
    if (sdkPerPoint) {
        SciVarArray a = allOff[0];
        for (int i = 0; i < tPts.Length(); ++i) dev[i] = std::fabs(a[i].D());
        std::printf("  per-point deviations: SDK allPointsOffset (%d values)\n", allOff[0].Length());
    } else {
        std::printf("  per-point deviations: allPointsOffset len=%d (mismatch), fallback to nearest-point\n",
                    allOff.Length() >= 1 ? allOff[0].Length() : -1);
        for (int i = 0; i < tPts.Length(); ++i) {
            double best = 1e18;
            for (int j = 0; j < mPts.Length(); ++j) {
                double dx = tPts[i].x - mPts[j].x, dy = tPts[i].y - mPts[j].y;
                double d2 = dx * dx + dy * dy;
                if (d2 < best) best = d2;
            }
            dev[i] = std::sqrt(best);
        }
    }
    double sum = 0, mx = 0; int mi = 0;
    for (int i = 0; i < (int)dev.size(); ++i) { sum += dev[i]; if (dev[i] > mx) { mx = dev[i]; mi = i; } }
    std::printf("  per-point stats: max=%.3f px @(%.2f,%.2f), mean=%.3f px\n",
                mx, tPts[mi].x, tPts[mi].y, sum / dev.size());

    // 缺陷段定位：偏差>容差的连续点段（容许 10 点间隙）
    int nDefects = 0;
    {
        int i = 0, N = (int)dev.size();
        while (i < N) {
            if (dev[i] <= maxDis) { ++i; continue; }
            int j = i, lastBad = i; double segMax = 0; int segMaxIdx = i;
            while (j < N && j - lastBad <= 10) {
                if (dev[j] > maxDis) { lastBad = j; if (dev[j] > segMax) { segMax = dev[j]; segMaxIdx = j; } }
                ++j;
            }
            ++nDefects;
            std::printf("  defect#%d: pts[%d..%d] near (%.1f,%.1f)-(%.1f,%.1f), peak=%.3f px @(%.2f,%.2f)\n",
                        nDefects, i, lastBad, tPts[i].x, tPts[i].y, tPts[lastBad].x, tPts[lastBad].y,
                        segMax, tPts[segMaxIdx].x, tPts[segMaxIdx].y);
            i = lastBad + 1;
        }
    }

    // 超差轮廓段（SDK 直接输出）
    SciContourArray overs;
    rc = cmp.GetOverThresholdContours(&overs);
    std::printf("GetOverThresholdContours rc=%ld segments=%d\n", rc, overs.Length());

    // 对齐后的标准轮廓（SDK 配准结果）
    SciContourArray aligned;
    long rcT = cmp.GetTransformationContour(&aligned);
    std::printf("GetTransformationContour rc=%ld contours=%d\n", rcT, aligned.Length());

    // ---------- 探针 (a): 用各自重心做配准（教学对比） ----------
    {
        SciPointArray maxPairG, minPairG;
        SciVarArray maxOffG, resultsG, minOffG, avgOffG;
        Sci2DVarArray allOffG;
        // norm* = 标准件自身重心 gravity，act* = 测试件自身重心 gT
        long rcG = cmp.ContrastContour(tOne, mOne, gravity, gT, orient, oT, maxDis, /*outputMode*/0,
                                       &maxPairG, &maxOffG, &resultsG, &minPairG, &minOffG, &avgOffG, &allOffG);
        double gravShiftX = gT.x - gravity.x, gravShiftY = gT.y - gravity.y;
        double gravShift = std::sqrt(gravShiftX * gravShiftX + gravShiftY * gravShiftY);
        double selfMax = (maxOffG.Length() > 0) ? maxOffG[0].D() : -1.0;
        double selfMean = 0.0; int selfN = 0;
        if (allOffG.Length() >= 1) {
            SciVarArray aG = allOffG[0];
            for (int i = 0; i < aG.Length(); ++i) { selfMean += std::fabs(aG[i].D()); ++selfN; }
            if (selfN > 0) selfMean /= selfN;
        }
        std::printf("probe(a) own-centroid: rc=%ld maxOff=%.3f px, meanOff=%.3f px, gravShift=%.3f px\n",
                    rcG, selfMax, selfMean, gravShift);
    }

    // ---------- 探针 (b): outputMode=3（已知垃圾输出，仅供文档记录） ----------
    {
        SciPointArray maxPair3, minPair3;
        SciVarArray maxOff3, results3, minOff3, avgOff3;
        Sci2DVarArray allOff3;
        long rc3 = cmp.ContrastContour(tOne, mOne, gravity, gravity, orient, orient, maxDis, /*outputMode*/3,
                                       &maxPair3, &maxOff3, &results3, &minPair3, &minOff3, &avgOff3, &allOff3);
        double junkMax = (maxOff3.Length() > 0) ? maxOff3[0].D() : -1.0;
        long junkResult = (results3.Length() > 0) ? results3[0].L() : -1;
        std::printf("probe(b) mode=3 (known-garbage): rc=%ld maxOff=%.3f (meaningless), results=%ld (misread OK)\n",
                    rc3, junkMax, junkResult);
    }

    {   // contour_compare.png：测试件 + 对齐标准轮廓(蓝) + 逐点偏差热度(绿/黄/红) + 最大偏差十字
        auto canvas = toBGR(bufT, W, H);
        if (rcT == 0)
            for (int i = 0; i < aligned.Length(); ++i) {
                SciContour ac = aligned[i];
                SciPointArray ap; ac.ToPointArray(&ap);
                for (int k = 0; k < ap.Length(); ++k)
                    drawDot(canvas, W, H, ap[k].x, ap[k].y, 0, 255, 80, 0);
            }
        for (int i = 0; i < tPts.Length(); ++i) {
            if (dev[i] > maxDis)      drawDot(canvas, W, H, tPts[i].x, tPts[i].y, 1, 0, 0, 255);
            else if (dev[i] > 1.0)    drawDot(canvas, W, H, tPts[i].x, tPts[i].y, 0, 0, 220, 220);
            else                      drawDot(canvas, W, H, tPts[i].x, tPts[i].y, 0, 0, 220, 0);
        }
        drawCross(canvas, W, H, tPts[mi].x, tPts[mi].y, 0, 0, 255);
        if (!saveBGR(canvas, W, H, "contour_compare")) return 2;
    }

    std::printf("CH24 EXAMPLE OK (master: %d pts area=%.0f perim=%.1f; "
                "compare: maxDev=%.2f px meanDev=%.2f px defects=%d result=%s)\n",
                mC.Length(), area, perim, mx, sum / dev.size(), nDefects,
                pass == 0 ? "NG" : "OK");
    return 0;
}
