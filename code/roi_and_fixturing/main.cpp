// 第 19 章 ROI 生成与位置补正：定位一次 → 变换 ROI → 在新 ROI 内测量
// 流程：基准图定位零件位姿并测孔 → 当前图重新定位 → Generate2DAlignMatrix 求补正矩阵
//       → AlignROI 把测量 ROI 搬到新位姿 → 补正 ROI 测量成功 / 未补正 ROI 测量失败
//       → 对照"旋转整幅图像回去再测"的做法（多一次重采样，见第 10 章）
#pragma warning(disable : 4828)   // SDK 头文件为 GBK 编码，cl /utf-8 下抑制 C4828
#include "SciData.h"
#include "SciAxisTransform.h"
#include "SciSvLineLocator.h"
#include "SciSvEllipseLocator.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>

static const int W = 640, H = 480;
static const double PI = 3.14159265358979323846;

// ---------- 零件局部坐标系（单位 px） ----------
// 280x220 暗矩形零件（灰度 70），背景 200；孔为透光亮孔（200），孔心 (250,50)、半径 18
static const double PW = 280.0, PH = 220.0;
static const double HOLE_X = 250.0, HOLE_Y = 50.0, HOLE_R = 18.0;

// 基准位姿：角点 (180,120)、角度 0°；当前位姿：平移 (+38,-22)、旋转 +12°
static const double REF_TX = 180.0, REF_TY = 120.0, REF_DEG = 0.0;
static const double CUR_TX = 218.0, CUR_TY = 98.0,  CUR_DEG = 12.0;

// 位姿 (theta,t)：p_img = R(theta)*p_part + t；R = [c -s; s c]（图像坐标，y 向下）
static void partToImage(double deg, double tx, double ty,
                        double px, double py, double* ix, double* iy) {
    const double a = deg * PI / 180.0, c = std::cos(a), s = std::sin(a);
    *ix = c * px - s * py + tx;
    *iy = s * px + c * py + ty;
}

// 逆映射渲染场景：每像素 2x2 超采样得到亚像素边缘，再加固定种子高斯噪声
static std::vector<unsigned char> renderScene(double deg, double tx, double ty, unsigned seed) {
    const double a = deg * PI / 180.0, c = std::cos(a), s = std::sin(a);
    std::vector<unsigned char> img(W * H);
    std::mt19937 rng(seed);
    std::normal_distribution<double> noise(0.0, 6.0);
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
            double acc = 0.0;
            for (int sy = 0; sy < 2; ++sy)
                for (int sx = 0; sx < 2; ++sx) {
                    const double ix = x + (sx ? 0.25 : -0.25), iy = y + (sy ? 0.25 : -0.25);
                    const double dx = ix - tx, dy = iy - ty;
                    const double qx =  c * dx + s * dy;   // R(-theta)
                    const double qy = -s * dx + c * dy;
                    double v = 200.0;                      // 背景
                    if (qx >= 0 && qx <= PW && qy >= 0 && qy <= PH) {
                        v = 70.0;                          // 零件
                        const double hx = qx - HOLE_X, hy = qy - HOLE_Y;
                        if (hx * hx + hy * hy < HOLE_R * HOLE_R) v = 200.0; // 透光孔
                    }
                    acc += v;
                }
            int g = (int)(acc / 4.0 + noise(rng) + 0.5);
            img[y * W + x] = (unsigned char)(g < 0 ? 0 : (g > 255 ? 255 : g));
        }
    return img;
}

// ---------- 绘制与保存 ----------
static void drawCross(std::vector<unsigned char>& buf, double x, double y, unsigned char v) {
    const int cx = (int)(x + 0.5), cy = (int)(y + 0.5);
    for (int d = -4; d <= 4; ++d) {
        if (cx + d >= 0 && cx + d < W && cy >= 0 && cy < H) buf[cy * W + cx + d] = v;
        if (cy + d >= 0 && cy + d < H && cx >= 0 && cx < W) buf[(cy + d) * W + cx] = v;
    }
}

static void drawCircleOutline(std::vector<unsigned char>& buf, double cx, double cy,
                              double r, unsigned char v) {
    const int x0 = (int)std::floor(cx - r - 2), x1 = (int)std::ceil(cx + r + 2);
    const int y0 = (int)std::floor(cy - r - 2), y1 = (int)std::ceil(cy + r + 2);
    for (int y = y0; y <= y1; ++y)
        for (int x = x0; x <= x1; ++x) {
            if (x < 0 || x >= W || y < 0 || y >= H) continue;
            const double d = std::sqrt((x - cx) * (x - cx) + (y - cy) * (y - cy));
            if (std::fabs(d - r) <= 0.6) buf[y * W + x] = v;
        }
}

static void saveBuf(std::vector<unsigned char> buf, const char* name) {
    SciImage img(buf.data(), W, H, W, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\roi_and_fixturing\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

// ---------- 定位：两条边（上边 + 左边）求角点与角度 ----------
struct Pose { double x, y, deg; };

// 两条直线（各给两点）求交点
static bool intersect(const SciPoint& a1, const SciPoint& a2,
                      const SciPoint& b1, const SciPoint& b2, double* ix, double* iy) {
    const double d1x = a2.x - a1.x, d1y = a2.y - a1.y;
    const double d2x = b2.x - b1.x, d2y = b2.y - b1.y;
    const double den = d1x * d2y - d1y * d2x;
    if (std::fabs(den) < 1e-12) return false;
    const double t = ((b1.x - a1.x) * d2y - (b1.y - a1.y) * d2x) / den;
    *ix = a1.x + t * d1x;
    *iy = a1.y + t * d1y;
    return true;
}

// 同一组（大）定位 ROI 同时覆盖基准与偏移两种位姿——生产中定位 ROI 是固定的
static bool locatePart(SciImage& img, const char* tag, Pose* pose) {
    SciRegion emptyRegion;
    SciROI topROI, leftROI;
    SciPoint tTL(240, 60), tBR(440, 220);
    topROI.GenRect1(tTL, tBR);
    SciPoint lTL(100, 140), lBR(330, 300);
    leftROI.GenRect1(lTL, lBR);

    SCIMV::SciSvLineLocator loc;
    SciOverlay topLine, leftLine;
    SciPointArray topPts, leftPts;
    float rmse = 0;
    // 上边：从上到下扫描，背景(亮)->零件(暗) 即白->黑，取第一条边
    long rc = loc.LinePointsLocator(img, topROI, emptyRegion, /*strengthThresh*/25,
        /*direction 上->下*/0, /*polarity 白->黑*/1, /*edgeWidth*/3, /*projectWidth*/5,
        /*edgeType 第一条*/0, /*searchLineCount*/40, /*findPointType 一阶导*/1, &topPts);
    std::printf("[%s] LinePointsLocator(top) rc=%ld pts=%d\n", tag, rc, topPts.Length());
    if (rc != 0 || topPts.Length() < 10) return false;
    rc = loc.FitLine(topPts, /*fitMethod LSQ*/0, /*rejectRatio*/5, /*rejectDist*/5, 0, 0,
                     &topLine, &rmse);
    std::printf("[%s] FitLine(top) rc=%ld RMSE=%.4f\n", tag, rc, rmse);
    if (rc != 0) return false;
    // 左边：从左到右扫描，白->黑，第一条边
    rc = loc.LinePointsLocator(img, leftROI, emptyRegion, 25, /*左->右*/2, 1, 3, 5, 0, 40,
                               1, &leftPts);
    std::printf("[%s] LinePointsLocator(left) rc=%ld pts=%d\n", tag, rc, leftPts.Length());
    if (rc != 0 || leftPts.Length() < 10) return false;
    // SDK 缺陷：FitLine 对竖直点集（基准图左边缘 x=常数）输出 x=0 的废线。
    // 近竖直边按 x/y 交换后拟合，再把端点换回来
    SciPointArray leftSwapped;
    for (int i = 0; i < leftPts.Length(); ++i) {
        SciPoint p(leftPts[i].y, leftPts[i].x);
        leftSwapped.Append(p);
    }
    rc = loc.FitLine(leftSwapped, 0, 5, 5, 0, 0, &leftLine, &rmse);
    std::printf("[%s] FitLine(left, xy-swapped) rc=%ld RMSE=%.4f\n", tag, rc, rmse);
    if (rc != 0) return false;

    SciPoint a1, a2, b1s, b2s;
    if (!topLine.GetLine(&a1, &a2) || !leftLine.GetLine(&b1s, &b2s)) {
        std::printf("[%s] GetLine failed\n", tag);
        return false;
    }
    SciPoint b1(b1s.y, b1s.x), b2(b2s.y, b2s.x);   // 端点换回 (x,y)
    std::printf("[%s] top line (%.3f,%.3f)-(%.3f,%.3f) left line (%.3f,%.3f)-(%.3f,%.3f)\n",
                tag, a1.x, a1.y, a2.x, a2.y, b1.x, b1.y, b2.x, b2.y);
    double cx = 0, cy = 0;
    if (!intersect(a1, a2, b1, b2, &cx, &cy)) { std::printf("[%s] parallel\n", tag); return false; }
    // 角度取上边方向（与 X 轴夹角，归一化到 (-90, 90]）
    double deg = std::atan2(a2.y - a1.y, a2.x - a1.x) * 180.0 / PI;
    if (deg > 90.0) deg -= 180.0;
    if (deg <= -90.0) deg += 180.0;
    pose->x = cx; pose->y = cy; pose->deg = deg;
    std::printf("[%s] pose: corner=(%.3f, %.3f) angle=%.4f deg\n", tag, cx, cy, deg);
    return true;
}

// ---------- 测孔（EllipseLocator，圆 + Ransac） ----------
static long measureHole(SciImage& img, SciROI& roi, const char* tag,
                        double* cx, double* cy, double* r) {
    SCIMV::SciSvEllipseLocator el;
    SciRegion emptyRegion;
    SciOverlay shape;
    // SDK 缺陷：dstEffectPtArr/dstRejectPtArr 传默认 NULL 时整个算法返回
    // SCI_SV_ERR_2D_FAILED_RUNNING——必须给全四个输出
    SciPointArray pts, effectPts, rejectPts;
    long rc = el.EllipseLocator(img, roi, emptyRegion, /*isEllipse*/false,
        /*strengthThresh*/25, /*direction 里->外*/0, /*polarity*/2,
        /*edgeWidth*/3, /*projectWidth*/5, /*edgeType 最佳*/2, /*fitMethod Ransac*/1,
        /*searchLineCount*/36, /*rejectRatio*/10, /*rejectDist*/5,
        /*expectRadius*/(float)HOLE_R, /*radiusRange*/8.0f,    // 需满足 expectRadius-radiusRange>0
        &shape, &pts, &effectPts, &rejectPts);
    SciPoint c;
    double rr = 0;
    bool got = (rc == 0) && shape.GetCircle(&c, &rr);
    if (got) { *cx = c.x; *cy = c.y; *r = rr; }
    std::printf("[%s] EllipseLocator rc=%ld pts=%d", tag, rc, pts.Length());
    if (got) std::printf(" center=(%.3f, %.3f) r=%.3f", c.x, c.y, rr);
    std::printf("\n");
    return got ? 0 : (rc != 0 ? rc : -1);
}

static double dist2D(double x0, double y0, double x1, double y1) {
    return std::sqrt((x1 - x0) * (x1 - x0) + (y1 - y0) * (y1 - y0));
}

// 读 3x3 SciMatrix 到 double[9]（行优先）
static void readMatrix3(SciMatrix& M, double m[9]) {
    for (int r = 0; r < 3; ++r)
        for (int c = 0; c < 3; ++c) {
            SciVar v;
            M.Select(r, c, &v);
            m[r * 3 + c] = v.D();
        }
}

int main() {
    // ---- 1) 两个场景：基准位姿 / 平移(+38,-22)+旋转12° ----
    auto bufRef = renderScene(REF_DEG, REF_TX, REF_TY, 7);
    auto bufCur = renderScene(CUR_DEG, CUR_TX, CUR_TY, 11);
    SciImage imgRef(bufRef.data(), W, H, W, 1, SCI_IMAGE_8U);
    SciImage imgCur(bufCur.data(), W, H, W, 1, SCI_IMAGE_8U);

    double gtRefHX, gtRefHY, gtCurHX, gtCurHY;   // 孔心真值
    partToImage(REF_DEG, REF_TX, REF_TY, HOLE_X, HOLE_Y, &gtRefHX, &gtRefHY);
    partToImage(CUR_DEG, CUR_TX, CUR_TY, HOLE_X, HOLE_Y, &gtCurHX, &gtCurHY);
    std::printf("GT: ref corner=(%.1f, %.1f) angle=%.1f hole=(%.4f, %.4f)\n",
                REF_TX, REF_TY, REF_DEG, gtRefHX, gtRefHY);
    std::printf("GT: cur corner=(%.1f, %.1f) angle=%.1f hole=(%.4f, %.4f)\n",
                CUR_TX, CUR_TY, CUR_DEG, gtCurHX, gtCurHY);
    std::printf("GT: hole displacement=%.3f px\n", dist2D(gtRefHX, gtRefHY, gtCurHX, gtCurHY));

    // ---- 2) 两个场景中各定位一次（角点 + 角度） ----
    Pose poseRef{}, poseCur{};
    if (!locatePart(imgRef, "ref", &poseRef)) return 1;
    if (!locatePart(imgCur, "cur", &poseCur)) return 1;

    // ---- 3) 基准图上测孔，并以测得孔心定义测量 ROI（半径 30 的圆） ----
    const double MEAS_ROI_R = 30.0;
    SciROI roiRef0;                                   // 先用真值附近的粗 ROI 测基准孔
    SciPoint roughCenter(gtRefHX, gtRefHY);
    roiRef0.GenCircle(roughCenter, MEAS_ROI_R);
    double refHX = 0, refHY = 0, refHR = 0;
    if (measureHole(imgRef, roiRef0, "ref-hole", &refHX, &refHY, &refHR) != 0) return 1;
    std::printf("ref hole error vs GT: %.4f px\n", dist2D(refHX, refHY, gtRefHX, gtRefHY));

    SciROI measROI;                                   // 正式测量 ROI：挂在基准测得的孔心上
    SciPoint measCenter(refHX, refHY);
    measROI.GenCircle(measCenter, MEAS_ROI_R);

    {   // 基准场景图：画测量 ROI
        auto vis = bufRef;
        drawCircleOutline(vis, refHX, refHY, MEAS_ROI_R, 255);
        drawCross(vis, refHX, refHY, 255);
        saveBuf(vis, "scene_ref");
    }
    {   // 当前场景图：画定位出的角点
        auto vis = bufCur;
        drawCross(vis, poseCur.x, poseCur.y, 255);
        saveBuf(vis, "scene_moved");
    }

    // ---- 4) 位置补正：由两次位姿求补正矩阵（SciAxisTransform） ----
    // SDK 角度约定：正角 = 视觉逆时针 = 图像坐标系（y 向下）数学上的负角。
    // atan2(dy,dx) 测得的角度须取负号传入，否则旋转方向相反（实测错 107px）
    SCIMV::SciAxisTransform xform;
    SciMatrix M;
    SciPoint refPt(poseRef.x, poseRef.y), curPt(poseCur.x, poseCur.y);
    long rc = xform.Generate2DAlignMatrix(refPt, curPt, (float)(-poseRef.deg),
                                          (float)(-poseCur.deg), &M);
    std::printf("Generate2DAlignMatrix rc=%ld\n", rc);
    if (rc != 0) return 1;
    double m[9];
    readMatrix3(M, m);
    std::printf("align matrix:\n  [%9.5f %9.5f %10.4f]\n  [%9.5f %9.5f %10.4f]\n"
                "  [%9.5f %9.5f %10.4f]\n", m[0], m[1], m[2], m[3], m[4], m[5], m[6], m[7], m[8]);

    // 手算刚体矩阵交叉验证：p_cur = R(d)*(p_ref - refCorner) + curCorner
    {
        const double d = (poseCur.deg - poseRef.deg) * PI / 180.0;
        const double c = std::cos(d), s = std::sin(d);
        const double tx = poseCur.x - (c * poseRef.x - s * poseRef.y);
        const double ty = poseCur.y - (s * poseRef.x + c * poseRef.y);
        const double mm[9] = { c, -s, tx, s, c, ty, 0, 0, 1 };
        double maxd = 0;
        for (int i = 0; i < 9; ++i) maxd = std::fmax(maxd, std::fabs(m[i] - mm[i]));
        std::printf("SDK vs manual rigid matrix: max|diff|=%.6f\n", maxd);
    }
    // 自洽检查：基准角点应被映射到当前角点
    {
        SciPoint chk;
        double chkDeg = 0;
        rc = xform.TransformPointAndAngle(refPt, M, -poseRef.deg, &chk, &chkDeg);
        std::printf("TransformPointAndAngle(corner) rc=%ld -> (%.3f, %.3f) angle=%.4f "
                    "(residual %.4f px)\n", rc, chk.x, chk.y, chkDeg,
                    dist2D(chk.x, chk.y, poseCur.x, poseCur.y));
        if (rc != 0) return 1;
    }

    // ---- 5) AlignROI：把测量 ROI 搬到当前位姿 ----
    SciROI fixedROI;
    rc = xform.AlignROI(measROI, M, &fixedROI);
    std::printf("AlignROI rc=%ld (dst ROIType=%d)\n", rc, (int)fixedROI.ROIType());
    if (rc != 0) return 1;
    SciPoint fixedC;
    double fixedR = 0;
    if (!fixedROI.GetCircle(&fixedC, &fixedR)) { std::printf("fixed ROI not circle\n"); return 1; }
    // THE 数字：补正后 ROI 中心与当前孔心真值的偏差
    const double corrErr = dist2D(fixedC.x, fixedC.y, gtCurHX, gtCurHY);
    const double staleErr = dist2D(refHX, refHY, gtCurHX, gtCurHY);
    std::printf("fixed ROI center=(%.3f, %.3f) r=%.3f\n", fixedC.x, fixedC.y, fixedR);
    std::printf("CORRECTION ERROR (fixed ROI center vs GT hole) = %.4f px "
                "(unfixed ROI misses by %.3f px)\n", corrErr, staleErr);

    // ---- 6) 当前图上测孔：补正 ROI 成功 / 未补正 ROI 失败 ----
    double fixHX = 0, fixHY = 0, fixHR = 0;
    long rcFixed = measureHole(imgCur, fixedROI, "cur-fixed", &fixHX, &fixHY, &fixHR);
    if (rcFixed != 0) return 1;
    std::printf("cur hole (fixed ROI) error vs GT: %.4f px, radius err=%.4f px\n",
                dist2D(fixHX, fixHY, gtCurHX, gtCurHY), std::fabs(fixHR - HOLE_R));
    double badHX = 0, badHY = 0, badHR = 0;
    long rcStale = measureHole(imgCur, measROI, "cur-unfixed", &badHX, &badHY, &badHR);
    std::printf("unfixed ROI measurement %s (rc=%ld)\n",
                rcStale == 0 ? "returned garbage" : "FAILED as expected", rcStale);
    if (rcStale == 0)
        std::printf("  garbage center=(%.3f, %.3f) r=%.3f, off GT by %.3f px\n",
                    badHX, badHY, badHR, dist2D(badHX, badHY, gtCurHX, gtCurHY));

    {   // 未补正 / 补正 ROI 对比图
        auto vis = bufCur;
        drawCircleOutline(vis, refHX, refHY, MEAS_ROI_R, 255);
        drawCross(vis, refHX, refHY, 255);
        saveBuf(vis, "roi_unfixed");
    }
    {
        auto vis = bufCur;
        drawCircleOutline(vis, fixedC.x, fixedC.y, fixedR, 255);
        drawCross(vis, fixHX, fixHY, 255);
        saveBuf(vis, "roi_fixed");
    }

    // ---- 7) 对照实验："旋转图像回去"再用原 ROI 测——结果一致但多付一次重采样 ----
    // 用补正矩阵逆映射：ref 坐标 q 处取 cur 图像 M*q 的双线性采样（与第 10 章手写旋转同款）
    std::vector<unsigned char> unrot(W * H, 0);
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
            const double sx = m[0] * x + m[1] * y + m[2];
            const double sy = m[3] * x + m[4] * y + m[5];
            const int x0 = (int)std::floor(sx), y0 = (int)std::floor(sy);
            if (x0 < 0 || x0 + 1 >= W || y0 < 0 || y0 + 1 >= H) continue;
            const double fx = sx - x0, fy = sy - y0;
            const double v = bufCur[y0 * W + x0] * (1 - fx) * (1 - fy)
                           + bufCur[y0 * W + x0 + 1] * fx * (1 - fy)
                           + bufCur[(y0 + 1) * W + x0] * (1 - fx) * fy
                           + bufCur[(y0 + 1) * W + x0 + 1] * fx * fy;
            unrot[y * W + x] = (unsigned char)(v + 0.5);
        }
    SciImage imgUnrot(unrot.data(), W, H, W, 1, SCI_IMAGE_8U);
    double wHX = 0, wHY = 0, wHR = 0;
    long rcWarp = measureHole(imgUnrot, measROI, "cur-unrotated", &wHX, &wHY, &wHR);
    if (rcWarp != 0) return 1;
    // 把回转图上的测量结果映射回当前图坐标，与"补正 ROI 直测"比对
    const double wbX = m[0] * wHX + m[1] * wHY + m[2];
    const double wbY = m[3] * wHX + m[4] * wHY + m[5];
    const double agree = dist2D(wbX, wbY, fixHX, fixHY);
    std::printf("rotate-image way: center(ref frame)=(%.3f, %.3f) -> cur frame (%.3f, %.3f)\n",
                wHX, wHY, wbX, wbY);
    std::printf("two-way agreement: center diff=%.4f px, radius diff=%.4f px "
                "(image way costs one extra resample)\n", agree, std::fabs(wHR - fixHR));
    {
        auto vis = unrot;
        drawCircleOutline(vis, refHX, refHY, MEAS_ROI_R, 255);
        drawCross(vis, wHX, wHY, 255);
        saveBuf(vis, "scene_unrotated");
    }

    std::printf("CH19 EXAMPLE OK (pose ref=(%.2f,%.2f,%.2f deg) cur=(%.2f,%.2f,%.2f deg); "
                "correction err=%.3f px; two-way center diff=%.3f px)\n",
                poseRef.x, poseRef.y, poseRef.deg, poseCur.x, poseCur.y, poseCur.deg,
                corrErr, agree);
    return 0;
}
