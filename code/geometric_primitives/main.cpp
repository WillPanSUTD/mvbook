#include "SciData.h"
#include "SciSvLineLocator.h"
#include "SciSvEllipseLocator.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

// 真实样图：Smart3 1.9.2.2 "找点_找直线_找圆" 方案的金属连接器件（2448×2048 单通道灰度）。
// 暗背景上一块跑道形（oblong）金属件，外轮廓上沿是一条干净的水平直边，件内有两个对称的镗孔。
// 找直线：拟合上沿直边——ROI 故意略微越过两端圆角肩部，让肩部点充当离群点，逼出 LSQ vs Huber 的差别。
// 找圆：用圆形 ROI 分别罩住左右两孔，EllipseLocator 一步定位孔心与半径。

static int W = 0, H = 0;  // 运行时由样图尺寸确定

// 粗十字（臂长 12、线宽 3），便于在 2448×2048 大图缩放后仍清晰可见
static void drawCross(std::vector<unsigned char>& buf, double x, double y, unsigned char v) {
    int cx = (int)(x + 0.5), cy = (int)(y + 0.5);
    for (int t = -1; t <= 1; ++t)
        for (int d = -12; d <= 12; ++d) {
            int xx = cx + d, yy = cy + t;
            if (xx >= 0 && xx < W && yy >= 0 && yy < H) buf[yy * W + xx] = v;
            xx = cx + t; yy = cy + d;
            if (xx >= 0 && xx < W && yy >= 0 && yy < H) buf[yy * W + xx] = v;
        }
}

static void saveImg(std::vector<unsigned char> base, const char* name) {
    SciImage img(base.data(), W, H, W, 1, SCI_IMAGE_8U);
    char path[512];
    // 假定从 code/<章名>/ 运行：向上两级到仓库根
    std::snprintf(path, sizeof(path), "..\\..\\figures\\geometric_primitives\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

// 裁剪到感兴趣区域后保存（特征只占大图一隅，裁剪后十字标记清晰可辨）
static void saveCrop(const std::vector<unsigned char>& base, int x0, int y0, int x1, int y1,
                     const char* name) {
    if (x0 < 0) x0 = 0; if (y0 < 0) y0 = 0; if (x1 > W) x1 = W; if (y1 > H) y1 = H;
    int cw = x1 - x0, chh = y1 - y0;
    std::vector<unsigned char> out(cw * chh);
    for (int r = 0; r < chh; ++r)
        for (int c = 0; c < cw; ++c) out[r * cw + c] = base[(y0 + r) * W + (x0 + c)];
    SciImage img(out.data(), cw, chh, cw, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\geometric_primitives\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

// 内点 RMSE：只统计到拟合直线距离不超过 thr 的点（统一规则，便于公平比较两种拟合）
static double inlierRMSE(const SciVarArray& dist, double thr) {
    double s = 0; int n = 0;
    for (int i = 0; i < dist.Length(); ++i) {
        double d = dist[i].D();
        if (std::fabs(d) <= thr) { s += d * d; ++n; }
    }
    return n > 0 ? std::sqrt(s / n) : -1.0;
}

int main() {
    // --- 载入真实样图 ---
    SciImage src;
    if (!src.ReadImage("sample\\connector.jpg")) {
        std::printf("ReadImage sample\\connector.jpg failed\n");
        return 1;
    }
    W = src.Width(); H = src.Height();
    int ch = src.Channels(), step = src.Step();
    std::printf("Loaded connector.jpg: %dx%d channels=%d step=%d\n", W, H, ch, step);

    // 从 src 抽取单通道 8U 灰度缓冲（绘制叠加用）
    std::vector<unsigned char> buf(W * H);
    const unsigned char* p = src.ImageData();
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c) {
            const unsigned char* px = p + r * step + c * ch;
            buf[r * W + c] = (ch >= 3) ? (unsigned char)(((int)px[0] + px[1] + px[2]) / 3) : px[0];
        }
    saveImg(buf, "scene");

    SciRegion emptyRegion;

    // ================= 找直线：跑道件上沿水平直边 =================
    // 直边段约 y≈523、x∈[1150,1650]；ROI 两端略越入圆角肩部（x<1150、x>1650），
    // 肩部边缘点 y 增大、偏离直线，成为天然离群点。
    SciROI lineROI;
    SciPoint lineTL(1080, 470), lineBR(1760, 650);
    lineROI.GenRect1(lineTL, lineBR);
    SCIMV::SciSvLineLocator lineLoc;
    SciPointArray edgePts;
    long rc = lineLoc.LinePointsLocator(src, lineROI, emptyRegion,
        /*strengthThresh*/ 25, /*direction 上->下*/ 0, /*polarity 黑->白*/ 0,
        /*edgeWidth*/ 3, /*projectWidth*/ 5, /*edgeType 最佳*/ 2,
        /*searchLineCount*/ 60, /*findPointType 一阶导*/ 1, &edgePts);
    std::printf("LinePointsLocator rc=%ld pts=%d\n", rc, edgePts.Length());
    if (rc != 0 || edgePts.Length() < 10) return 1;
    {
        std::vector<unsigned char> lbuf = buf;
        for (int i = 0; i < edgePts.Length(); ++i) drawCross(lbuf, edgePts[i].x, edgePts[i].y, 255);
        saveCrop(lbuf, 1000, 440, 1840, 720, "line_edge_points");  // 上沿直边段
    }

    // LSQ：关掉离群点剔除（rejectRatio=1、rejectDist=20），肩部离群点全部参与拟合
    SciOverlay lineLSQ, lineHuber;
    float rmseLSQ = 0, rmseHuber = 0;
    SciVarArray distLSQ, distHuber;
    rc = lineLoc.FitLine(edgePts, /*fitMethod LSQ*/ 0, 1, 20, 0, 0, &lineLSQ, &rmseLSQ, &distLSQ);
    std::printf("FitLine LSQ rc=%ld (SDK all-point RMSE=%.3f)\n", rc, rmseLSQ);
    if (rc != 0) return 1;
    // Huber：fitMethod=1 时 SDK dstRMSE 输出 NaN（已知缺陷），统一改用 dstPtPositionArr 自算内点 RMSE
    rc = lineLoc.FitLine(edgePts, /*fitMethod Huber*/ 1, 10, 5, 0, 0, &lineHuber, &rmseHuber, &distHuber);
    std::printf("FitLine Huber rc=%ld (SDK RMSE=%.3f, NaN 为已知缺陷)\n", rc, rmseHuber);
    if (rc != 0) return 1;
    double rmseInLSQ = inlierRMSE(distLSQ, 5.0);
    double rmseInHuber = inlierRMSE(distHuber, 5.0);
    int nIn = 0; for (int i = 0; i < distLSQ.Length(); ++i) if (std::fabs(distLSQ[i].D()) <= 5.0) ++nIn;
    int nOut = edgePts.Length() - nIn;
    std::printf("Line inliers(|d|<=5px LSQ)=%d outliers=%d\n", nIn, nOut);
    std::printf("InlierRMSE(|d|<=5px): LSQ=%.3f Huber=%.3f\n", rmseInLSQ, rmseInHuber);

    // ================= 找圆：左右两个镗孔 =================
    SCIMV::SciSvEllipseLocator circleLoc;
    struct Hole { const char* name; int cx, cy; unsigned char crossVal; const char* fig; };
    Hole holes[2] = {
        { "LEFT",  1143, 1084, 255, "circle_edge_points"   },
        { "RIGHT", 1586, 1075, 255, "circle_reject_points" },
    };
    for (int h = 0; h < 2; ++h) {
        SciROI circleROI;
        SciPoint center(holes[h].cx, holes[h].cy);
        circleROI.GenCircle(center, 80);     // 搜索带覆盖半径≈45 的孔缘
        SciOverlay circleShape;
        SciPointArray circlePts, circleEffect, circleReject;
        rc = circleLoc.EllipseLocator(src, circleROI, emptyRegion, /*isEllipse*/ false,
            /*strengthThresh*/ 25, /*direction 由里到外*/ 0, /*polarity 黑->白*/ 0,
            /*edgeWidth*/ 3, /*projectWidth*/ 5, /*edgeType 最佳*/ 2, /*fitMethod LSQ*/ 0,
            /*searchLineCount*/ 48, /*rejectRatio*/ 10, /*rejectDist*/ 5,
            /*expectRadius*/ 45, /*radiusRange*/ 30,
            &circleShape, &circlePts, &circleEffect, &circleReject);
        SciPoint fc; double fr = 0; circleShape.GetCircle(&fc, &fr);
        std::printf("%s hole: EllipseLocator rc=%ld pts=%d effect=%d reject=%d  center=(%.2f,%.2f) R=%.2f\n",
                    holes[h].name, rc, circlePts.Length(), circleEffect.Length(),
                    circleReject.Length(), fc.x, fc.y, fr);
        if (rc != 0 || circlePts.Length() < 10) return 1;
        // 在叠加图上标出孔缘边缘点（白十字）与拟合孔心（黑十字），裁剪到孔周围
        std::vector<unsigned char> cbuf = buf;
        for (int i = 0; i < circlePts.Length(); ++i) drawCross(cbuf, circlePts[i].x, circlePts[i].y, holes[h].crossVal);
        drawCross(cbuf, fc.x, fc.y, 0);
        int hcx = (int)(fc.x + 0.5), hcy = (int)(fc.y + 0.5);
        saveCrop(cbuf, hcx - 170, hcy - 170, hcx + 170, hcy + 170, holes[h].fig);
        holes[h].cx = hcx; holes[h].cy = hcy;
    }
    double pitch = std::hypot((double)holes[1].cx - holes[0].cx, (double)holes[1].cy - holes[0].cy);
    std::printf("Hole pitch (center distance) = %.2f px\n", pitch);

    std::printf("CH14 EXAMPLE OK (Line InlierRMSE LSQ=%.3f vs Huber=%.3f)\n", rmseInLSQ, rmseInHuber);
    return 0;
}
