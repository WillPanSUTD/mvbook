#pragma warning(disable : 4828) // SDK 头文件为 GBK 编码，屏蔽 /utf-8 下的字符集警告
#include "SciData.h"
#include "SciSvCalibration.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <queue>
#include <random>
#include <vector>

static const int W = 640, H = 480;

// 真值相机：广角镜头（HFOV≈56°），主点略偏离图像中心，桶形畸变 k1<0
// 注：k1/k2 作用在归一化坐标 r^2 = x_n^2 + y_n^2 上（Brown 径向模型，保留前两阶）
struct Camera { double fx, fy, cx, cy, k1, k2; };
static const Camera TRUE_CAM = { 600.0, 600.0, 326.0, 243.0, -0.18, 0.05 };

// ---------- 畸变模型 ----------
// 正向：理想（无畸变）归一化坐标 -> 畸变归一化坐标
static void distortN(const Camera& c, double xu, double yu, double* xd, double* yd) {
    double r2 = xu * xu + yu * yu;
    double f = 1.0 + c.k1 * r2 + c.k2 * r2 * r2;
    *xd = xu * f; *yd = yu * f;
}
// 逆向：畸变归一化坐标 -> 理想归一化坐标（不动点迭代，25 次足够收敛到 <1e-12）
static void undistortN(const Camera& c, double xd, double yd, double* xu, double* yu) {
    double x = xd, y = yd;
    for (int i = 0; i < 25; ++i) {
        double r2 = x * x + y * y;
        double f = 1.0 + c.k1 * r2 + c.k2 * r2 * r2;
        x = xd / f; y = yd / f;
    }
    *xu = x; *yu = y;
}
// 像素域正向畸变：理想像素 -> 畸变像素
static void distortPix(const Camera& c, double u, double v, double* ud, double* vd) {
    double xd, yd;
    distortN(c, (u - c.cx) / c.fx, (v - c.cy) / c.fy, &xd, &yd);
    *ud = c.fx * xd + c.cx; *vd = c.fy * yd + c.cy;
}
static void undistortPix(const Camera& c, double ud, double vd, double* u, double* v) {
    double xu, yu;
    undistortN(c, (ud - c.cx) / c.fx, (vd - c.cy) / c.fy, &xu, &yu);
    *u = c.fx * xu + c.cx; *v = c.fy * yu + c.cy;
}

// ---------- 针孔投影（世界平面 Z=0 上的点经位姿 R,t 投影并加畸变） ----------
struct Pose { double R[9]; double t[3]; };
static Pose makePose(double rxDeg, double ryDeg, double rzDeg, double tx, double ty, double tz) {
    const double d2r = 3.14159265358979323846 / 180.0;
    double a = rxDeg * d2r, b = ryDeg * d2r, g = rzDeg * d2r;
    double ca = std::cos(a), sa = std::sin(a), cb = std::cos(b), sb = std::sin(b);
    double cg = std::cos(g), sg = std::sin(g);
    Pose p;
    // R = Rz(g) * Ry(b) * Rx(a)
    p.R[0] = cg * cb;  p.R[1] = cg * sb * sa - sg * ca;  p.R[2] = cg * sb * ca + sg * sa;
    p.R[3] = sg * cb;  p.R[4] = sg * sb * sa + cg * ca;  p.R[5] = sg * sb * ca - cg * sa;
    p.R[6] = -sb;      p.R[7] = cb * sa;                 p.R[8] = cb * ca;
    p.t[0] = tx; p.t[1] = ty; p.t[2] = tz;
    return p;
}
static void projectPoint(const Camera& c, const Pose& p, double X, double Y,
                         double* ud, double* vd) {
    double Xc = p.R[0] * X + p.R[1] * Y + p.t[0];
    double Yc = p.R[3] * X + p.R[4] * Y + p.t[1];
    double Zc = p.R[6] * X + p.R[7] * Y + p.t[2];
    double xd, yd;
    distortN(c, Xc / Zc, Yc / Zc, &xd, &yd);
    *ud = c.fx * xd + c.cx; *vd = c.fy * yd + c.cy;
}

// ---------- 图像工具 ----------
static double bilinear(const std::vector<unsigned char>& img, double x, double y, double fill) {
    if (x < 0 || y < 0 || x > W - 1.001 || y > H - 1.001) return fill;
    int x0 = (int)x, y0 = (int)y;
    double fx = x - x0, fy = y - y0;
    double v00 = img[y0 * W + x0], v01 = img[y0 * W + x0 + 1];
    double v10 = img[(y0 + 1) * W + x0], v11 = img[(y0 + 1) * W + x0 + 1];
    return (v00 * (1 - fx) + v01 * fx) * (1 - fy) + (v10 * (1 - fx) + v11 * fx) * fy;
}
static bool saveImg(std::vector<unsigned char>& buf, const char* name) {
    SciImage img(buf.data(), W, H, W, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\camera_calibration\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); return false; }
    return true;
}
// 任意尺寸灰度图保存（用于真实标定板可视化）
static bool saveGrayWH(std::vector<unsigned char>& buf, int w, int h, const char* name) {
    SciImage img(buf.data(), w, h, w, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\camera_calibration\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); return false; }
    return true;
}

// ---------- 真实标定板：暗斑连通域质心（BFS，确定性） ----------
struct Blob { double cx, cy; int area; };
static std::vector<Blob> findDarkBlobs(const unsigned char* d, int w, int h, int step,
                                       int thr, int minArea) {
    std::vector<char> vis(w * h, 0);
    std::vector<Blob> out;
    for (int y = 0; y < h; ++y)
        for (int x = 0; x < w; ++x) {
            int idx = y * w + x;
            if (vis[idx]) continue;
            if (d[y * step + x] >= thr) { vis[idx] = 1; continue; }
            std::queue<int> q; q.push(idx); vis[idx] = 1;
            double sx = 0, sy = 0; int a = 0;
            while (!q.empty()) {
                int cur = q.front(); q.pop();
                int cy = cur / w, cx = cur % w;
                sx += cx; sy += cy; ++a;
                const int dx[4] = { 1,-1,0,0 }, dy[4] = { 0,0,1,-1 };
                for (int k = 0; k < 4; ++k) {
                    int nx = cx + dx[k], ny = cy + dy[k];
                    if (nx < 0 || ny < 0 || nx >= w || ny >= h) continue;
                    int ni = ny * w + nx;
                    if (vis[ni]) continue;
                    vis[ni] = 1;
                    if (d[ny * step + nx] < thr) q.push(ni);
                }
            }
            if (a >= minArea) out.push_back({ sx / a, sy / a, a });
        }
    return out;
}
// 在灰度图上画十字标记（灰度值 mark，过白底显暗、过黑斑显亮，两域均可见）
static void drawCross(std::vector<unsigned char>& buf, int w, int h, double cx, double cy,
                      int half, int thick, unsigned char mark) {
    int xi = (int)(cx + 0.5), yi = (int)(cy + 0.5);
    for (int dxp = -half; dxp <= half; ++dxp)
        for (int t = -thick; t <= thick; ++t) {
            int x = xi + dxp, y = yi + t;
            if (x >= 0 && x < w && y >= 0 && y < h) buf[y * w + x] = mark;
            x = xi + t; y = yi + dxp;
            if (x >= 0 && x < w && y >= 0 && y < h) buf[y * w + x] = mark;
        }
}
// 理想网格图：亮底（230），每 40px 一条 3px 宽的深色（40）水平/垂直线
static std::vector<unsigned char> makeGrid() {
    std::vector<unsigned char> img(W * H, 230);
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c) {
            bool onV = (c % 40) >= 19 && (c % 40) <= 21;
            bool onH = (r % 40) >= 19 && (r % 40) <= 21;
            if (onV || onH) img[r * W + c] = 40;
        }
    return img;
}
// 施加畸变：I_d(u_d) = I_u(F^-1(u_d))，双线性插值
static std::vector<unsigned char> applyDistortion(const std::vector<unsigned char>& src,
                                                  const Camera& cam) {
    std::vector<unsigned char> dst(W * H, 0);
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c) {
            double u, v;
            undistortPix(cam, (double)c, (double)r, &u, &v);
            dst[r * W + c] = (unsigned char)(bilinear(src, u, v, 0) + 0.5);
        }
    return dst;
}
// 手工去畸变：I_corr(u_u) = I_d(F(u_u))，双线性插值
static std::vector<unsigned char> removeDistortion(const std::vector<unsigned char>& src,
                                                   const Camera& cam) {
    std::vector<unsigned char> dst(W * H, 0);
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c) {
            double ud, vd;
            distortPix(cam, (double)c, (double)r, &ud, &vd);
            dst[r * W + c] = (unsigned char)(bilinear(src, ud, vd, 0) + 0.5);
        }
    return dst;
}

// ---------- 直线度：正交回归（PCA 主轴）拟合直线，返回最大正交偏差与 RMS ----------
static void lineStraightness(const std::vector<double>& xs, const std::vector<double>& ys,
                             double* maxDev, double* rmsDev) {
    int n = (int)xs.size();
    double mx = 0, my = 0;
    for (int i = 0; i < n; ++i) { mx += xs[i]; my += ys[i]; }
    mx /= n; my /= n;
    double sxx = 0, sxy = 0, syy = 0;
    for (int i = 0; i < n; ++i) {
        double dx = xs[i] - mx, dy = ys[i] - my;
        sxx += dx * dx; sxy += dx * dy; syy += dy * dy;
    }
    // 2x2 协方差矩阵主特征向量方向角
    double theta = 0.5 * std::atan2(2 * sxy, sxx - syy);
    double nx = -std::sin(theta), ny = std::cos(theta); // 法向
    double mx2 = 0, s2 = 0;
    for (int i = 0; i < n; ++i) {
        double d = (xs[i] - mx) * nx + (ys[i] - my) * ny;
        if (std::fabs(d) > mx2) mx2 = std::fabs(d);
        s2 += d * d;
    }
    *maxDev = mx2; *rmsDev = std::sqrt(s2 / n);
}

// 最小二乘拟合仿射 (u,v) -> (X,Y)，返回残差 RMSE 与最大残差（单位与 X,Y 相同）
static bool affineResidual(const std::vector<double>& u, const std::vector<double>& v,
                           const std::vector<double>& X, const std::vector<double>& Y,
                           double* rmse, double* maxErr) {
    int n = (int)u.size();
    // 法方程 A^T A p = A^T b，A 行 = [u v 1]，对 X、Y 各解一组 3 参数
    double M[3][3] = { {0,0,0},{0,0,0},{0,0,0} }, bx[3] = { 0,0,0 }, by[3] = { 0,0,0 };
    for (int i = 0; i < n; ++i) {
        double a[3] = { u[i], v[i], 1.0 };
        for (int r = 0; r < 3; ++r) {
            for (int c = 0; c < 3; ++c) M[r][c] += a[r] * a[c];
            bx[r] += a[r] * X[i]; by[r] += a[r] * Y[i];
        }
    }
    // 高斯消元（带列主元）同时解两组右端
    double aug[3][5];
    for (int r = 0; r < 3; ++r) {
        for (int c = 0; c < 3; ++c) aug[r][c] = M[r][c];
        aug[r][3] = bx[r]; aug[r][4] = by[r];
    }
    for (int col = 0; col < 3; ++col) {
        int piv = col;
        for (int r = col + 1; r < 3; ++r)
            if (std::fabs(aug[r][col]) > std::fabs(aug[piv][col])) piv = r;
        if (std::fabs(aug[piv][col]) < 1e-12) return false;
        for (int c = 0; c < 5; ++c) { double t = aug[col][c]; aug[col][c] = aug[piv][c]; aug[piv][c] = t; }
        for (int r = 0; r < 3; ++r) {
            if (r == col) continue;
            double f = aug[r][col] / aug[col][col];
            for (int c = 0; c < 5; ++c) aug[r][c] -= f * aug[col][c];
        }
    }
    double px[3], py[3];
    for (int r = 0; r < 3; ++r) { px[r] = aug[r][3] / aug[r][r]; py[r] = aug[r][4] / aug[r][r]; }
    double se = 0, mx = 0;
    for (int i = 0; i < n; ++i) {
        double ex = px[0] * u[i] + px[1] * v[i] + px[2] - X[i];
        double ey = py[0] * u[i] + py[1] * v[i] + py[2] - Y[i];
        double e = std::sqrt(ex * ex + ey * ey);
        se += e * e;
        if (e > mx) mx = e;
    }
    *rmse = std::sqrt(se / n); *maxErr = mx;
    return true;
}

static void printMatrix(const char* name, SciMatrix& m) {
    std::printf("%s: %d x %d\n", name, m.Rows(), m.Cols());
    for (int r = 0; r < m.Rows(); ++r) {
        std::printf("  ");
        for (int c = 0; c < m.Cols(); ++c) {
            SciVar v;
            m.Select(r, c, &v);
            std::printf("% 14.6f ", v.D());
        }
        std::printf("\n");
    }
}

int main() {
    // ============ 第一部分：畸变模型可视化（纯模型，无 SDK） ============
    auto grid = makeGrid();
    if (!saveImg(grid, "grid_undistorted")) return 2;

    Camera barrelCam = TRUE_CAM;                       // k1=-0.18 桶形
    Camera pinCam = TRUE_CAM; pinCam.k1 = +0.18;       // k1=+0.18 枕形
    auto gridBarrel = applyDistortion(grid, barrelCam);
    auto gridPin = applyDistortion(grid, pinCam);
    if (!saveImg(gridBarrel, "grid_barrel")) return 2;
    if (!saveImg(gridPin, "grid_pincushion")) return 2;

    auto gridCorr = removeDistortion(gridBarrel, barrelCam);
    if (!saveImg(gridCorr, "grid_corrected_manual")) return 2;

    // 直线度量化：图像顶部一条水平网格线（理想 v=60）上取 61 个样本点
    std::vector<double> xs, ys, xs2, ys2;
    for (int i = 0; i <= 60; ++i) {
        double u = 20.0 + i * 10.0, v = 60.0, ud, vd;
        distortPix(barrelCam, u, v, &ud, &vd);
        xs.push_back(ud); ys.push_back(vd);
        double uu, vv;
        undistortPix(barrelCam, ud, vd, &uu, &vv);
        xs2.push_back(uu); ys2.push_back(vv);
    }
    double devB, rmsB, devA, rmsA;
    lineStraightness(xs, ys, &devB, &rmsB);
    lineStraightness(xs2, ys2, &devA, &rmsA);
    std::printf("[模型] 顶部网格线直线度（到拟合直线的正交偏差, px）\n");
    std::printf("  畸变后:   max=%.3f rms=%.3f\n", devB, rmsB);
    std::printf("  校正后:   max=%.6f rms=%.6f\n", devA, rmsA);

    // ============ 第二部分：合成标定数据（9x7 圆点板，间距 10mm，4 个位姿） ============
    const int GX = 9, GY = 7;             // 9 列 x 7 行
    const double SP = 10.0;               // 点间距 10mm
    Pose poses[4] = {
        makePose(0, 0, 0, 0, 0, 120),     // 正对
        makePose(20, 0, 0, 5, -3, 130),   // 绕 X 轴俯仰
        makePose(0, -20, 0, -4, 6, 140),  // 绕 Y 轴偏摆
        makePose(-15, 15, 10, 8, 4, 150)  // 复合姿态
    };
    std::mt19937 rng(7);
    std::normal_distribution<double> pixNoise(0.0, 0.1); // 0.1px 提点噪声（模拟真实检测精度）

    // 每个位姿的图像点与世界点
    std::vector<std::vector<double>> imU(4), imV(4);
    std::vector<double> wX, wY;
    for (int j = 0; j < GY; ++j)
        for (int i = 0; i < GX; ++i) {
            wX.push_back((i - (GX - 1) / 2.0) * SP);  // [-40, 40] mm
            wY.push_back((j - (GY - 1) / 2.0) * SP);  // [-30, 30] mm
        }
    int outOfBounds = 0;
    for (int p = 0; p < 4; ++p)
        for (size_t k = 0; k < wX.size(); ++k) {
            double ud, vd;
            projectPoint(TRUE_CAM, poses[p], wX[k], wY[k], &ud, &vd);
            ud += pixNoise(rng); vd += pixNoise(rng);
            if (ud < 0 || ud >= W || vd < 0 || vd >= H) ++outOfBounds;
            imU[p].push_back(ud); imV[p].push_back(vd);
        }
    std::printf("[数据] 4 位姿 x %zu 点, 越界点=%d\n", wX.size(), outOfBounds);
    if (outOfBounds > 0) return 1;

    // 标定板可视化：正对位姿的畸变投影点画成深色圆点
    std::vector<unsigned char> board(W * H, 230);
    for (size_t k = 0; k < wX.size(); ++k)
        for (int dr = -5; dr <= 5; ++dr)
            for (int dc = -5; dc <= 5; ++dc) {
                if (dr * dr + dc * dc > 25) continue;
                int rr = (int)(imV[0][k] + 0.5) + dr, cc = (int)(imU[0][k] + 0.5) + dc;
                if (rr >= 0 && rr < H && cc >= 0 && cc < W) board[rr * W + cc] = 50;
            }
    if (!saveImg(board, "board_distorted")) return 2;

    // ============ 第三部分：SDK 畸变标定（正对位姿，点对应输入） ============
    SCIMV::SciSvCalibration calib;
    SciPointArray imgPts0, objPts0;
    for (size_t k = 0; k < wX.size(); ++k) {
        SciPoint ip(imU[0][k], imV[0][k]), op(wX[k], wY[k]);
        imgPts0.Append(ip); objPts0.Append(op);
    }
    SciMatrix calibMat;
    double rmsD = -1;
    long rc = calib.DistortionCalibrate(imgPts0, objPts0, W, H,
                                        /*calibType 镜头畸变*/ 0, /*rotate*/ false,
                                        &calibMat, &rmsD);
    std::printf("[SDK] DistortionCalibrate rc=%ld Rms=%.6f\n", rc, rmsD);
    if (rc != 0) return 1;
    printMatrix("calibMatrix", calibMat);

    // PointProject 配合畸变标定矩阵输出的是“校正后的像素坐标”。
    // 验证一：校正后的点对世界网格应只差一个仿射变换（平面正对、无畸变残留时严格成立），
    //         用最小二乘拟合仿射并报告残差（mm）。
    std::vector<double> cu(wX.size()), cv(wX.size());
    for (size_t k = 0; k < wX.size(); ++k) {
        SciPoint ip(imU[0][k], imV[0][k]), op;
        rc = calib.PointProject(ip, calibMat, &op);
        if (rc != 0) { std::printf("PointProject rc=%ld\n", rc); return 1; }
        cu[k] = op.x; cv[k] = op.y;
    }
    double rmseMM, maxMM;
    if (!affineResidual(cu, cv, wX, wY, &rmseMM, &maxMM)) return 1;
    std::printf("[SDK] 校正点 -> 世界网格 仿射拟合残差: RMSE=%.5f mm, max=%.5f mm\n",
                rmseMM, maxMM);
    // 验证二：标定板最上一行 9 个点的共线性（校正前 vs 校正后，正交偏差 px）
    std::vector<double> ru0(imU[0].begin(), imU[0].begin() + GX),
                        rv0(imV[0].begin(), imV[0].begin() + GX),
                        ru1(cu.begin(), cu.begin() + GX),
                        rv1(cv.begin(), cv.begin() + GX);
    double devR0, rmsR0, devR1, rmsR1;
    lineStraightness(ru0, rv0, &devR0, &rmsR0);
    lineStraightness(ru1, rv1, &devR1, &rmsR1);
    std::printf("[SDK] 板上首行共线性: 校正前 max=%.3f px -> 校正后 max=%.3f px\n",
                devR0, devR1);

    // SDK 图像校正：对桶形畸变网格图做 DistortionCorrection
    {
        std::vector<unsigned char> work = gridBarrel;
        SciImage srcImg(work.data(), W, H, W, 1, SCI_IMAGE_8U);
        SciImage dstImg;
        SciColor fill(0, 0, 0);
        rc = calib.DistortionCorrection(srcImg, &dstImg, fill, /*PerspetiveType*/ 0, calibMat);
        std::printf("[SDK] DistortionCorrection rc=%ld dst=%dx%d\n", rc,
                    dstImg.Width(), dstImg.Height());
        if (rc != 0) return 1;
        if (!dstImg.SaveImage("..\\..\\figures\\camera_calibration\\grid_corrected_sdk.png")) {
            std::printf("save grid_corrected_sdk failed\n");
            return 2;
        }
    }

    // ============ 第四部分：SDK 相机内参标定（4 位姿，Zhang 法） ============
    SciPointArray allImg, allObj;
    SciVarArray ptsIndex;
    for (int p = 0; p < 4; ++p) {
        for (size_t k = 0; k < wX.size(); ++k) {
            SciPoint ip(imU[p][k], imV[p][k]), op(wX[k], wY[k]);
            allImg.Append(ip); allObj.Append(op);
        }
        SciVar n((long)wX.size());
        ptsIndex.Append(n);
    }
    SciMatrix camMat;
    double rmsC = -1;
    rc = calib.CameraCalibrate(allObj, allImg, ptsIndex, W, H, &camMat, &rmsC);
    std::printf("[SDK] CameraCalibrate rc=%ld Rms=%.6f px\n", rc, rmsC);
    if (rc != 0) return 1;
    printMatrix("cameraParam", camMat);
    // 矩阵布局（实测）：第 0 行 [_, fx, cx, fy, cy]，第 1 行 [k1, k2, p1, p2, _]
    {
        if (camMat.Rows() < 2 || camMat.Cols() < 5) {
            std::printf("cameraParam 尺寸异常\n");
            return 1;
        }
        SciVar v;
        double rec[6];
        camMat.Select(0, 1, &v); rec[0] = v.D(); // fx
        camMat.Select(0, 3, &v); rec[1] = v.D(); // fy
        camMat.Select(0, 2, &v); rec[2] = v.D(); // cx
        camMat.Select(0, 4, &v); rec[3] = v.D(); // cy
        camMat.Select(1, 0, &v); rec[4] = v.D(); // k1
        camMat.Select(1, 1, &v); rec[5] = v.D(); // k2
        const char* names[6] = { "fx", "fy", "cx", "cy", "k1", "k2" };
        double truth[6] = { TRUE_CAM.fx, TRUE_CAM.fy, TRUE_CAM.cx,
                            TRUE_CAM.cy, TRUE_CAM.k1, TRUE_CAM.k2 };
        std::printf("[结果] 参数恢复对照表（4 位姿, %zu 点/位姿, 提点噪声 0.1px）\n", wX.size());
        std::printf("  %-4s %12s %12s %12s\n", "参数", "真值", "标定值", "误差");
        for (int i = 0; i < 6; ++i)
            std::printf("  %-4s %12.4f %12.4f %12.4f\n",
                        names[i], truth[i], rec[i], rec[i] - truth[i]);
        std::printf("  重投影 RMSE = %.4f px（提点噪声理论下限 %.4f px）\n",
                    rmsC, std::sqrt(2.0) * 0.1);
    }

    // ============ 第五部分：真实标定板的九点坐标标定（像素 -> 靶面网格） ============
    // 样图来自 Smart3 1.9.2.2「九点标定+数据转换示例方案」的 CalibImage/0.bmp，
    // 是一块 3x3 暗圆点靶。这里演示真实图像上的“像素 -> 世界坐标”坐标标定（手眼/九点路径）。
    {
        SciImage board9;
        if (!board9.ReadImage("sample\\ninepoint.bmp")) {
            std::printf("read sample\\ninepoint.bmp failed\n");
            return 2;
        }
        int bw = board9.Width(), bh = board9.Height(), bstep = board9.Step();
        std::printf("\n[真实] 九点标定板 %dx%d\n", bw, bh);
        const unsigned char* bd = board9.ImageData();

        // SDK 自动找点（圆点板）在这块稀疏 9 点靶上失败，记录返回码后改用手写质心
        {
            SCIMV::SciSvCalibration probe;
            SciROI roi; // 默认 UNDEF = 整图
            SciPointArray ic, oc;
            long rcf = probe.FindImageCorners(board9, roi, /*gridType 圆点*/ 1,
                                              /*spacing*/ 1.0, /*direction*/ false, &ic, &oc);
            std::printf("[真实] FindImageCorners(圆点) rc=%ld nCorners=%d -> 改用质心提点\n",
                        rcf, ic.Length());
        }

        auto blobs = findDarkBlobs(bd, bw, bh, bstep, /*thr*/ 128, /*minArea*/ 1500);
        std::printf("[真实] 暗斑数(area>=1500)=%zu\n", blobs.size());
        if ((int)blobs.size() < 9) { std::printf("提点不足\n"); return 1; }
        std::sort(blobs.begin(), blobs.end(),
                  [](const Blob& a, const Blob& b) { return a.area > b.area; });
        blobs.resize(9);
        std::sort(blobs.begin(), blobs.end(),
                  [](const Blob& a, const Blob& b) { return a.cy < b.cy; });
        for (int r = 0; r < 3; ++r)
            std::sort(blobs.begin() + r * 3, blobs.begin() + r * 3 + 3,
                      [](const Blob& a, const Blob& b) { return a.cx < b.cx; });

        // 平均行/列间距（像素）
        double colSp = ((blobs[2].cx - blobs[0].cx) + (blobs[5].cx - blobs[3].cx) +
                        (blobs[8].cx - blobs[6].cx)) / 6.0;
        double rowSp = ((blobs[6].cy - blobs[0].cy) + (blobs[7].cy - blobs[1].cy) +
                        (blobs[8].cy - blobs[2].cy)) / 6.0;
        std::printf("[真实] 9 点质心（像素）/ 平均格距 col=%.2f row=%.2f px\n", colSp, rowSp);
        for (int i = 0; i < 9; ++i)
            std::printf("  [%d] (%.3f, %.3f) area=%d\n", i, blobs[i].cx, blobs[i].cy, blobs[i].area);

        // 世界坐标：与样例 calib_data.xml 一致的单位网格（格距=1 个世界单位）
        double wx[9] = { -1, 0, 1, -1, 0, 1, -1, 0, 1 };
        double wy[9] = {  1, 1, 1,  0, 0, 0, -1, -1, -1 };
        SciPointArray imgPts, wldPts;
        for (int i = 0; i < 9; ++i) {
            SciPoint ip(blobs[i].cx, blobs[i].cy), wp(wx[i], wy[i]);
            imgPts.Append(ip); wldPts.Append(wp);
        }

        SCIMV::SciSvCalibration calib9;
        SciMatrix proj;
        double sX = 0, sY = 0, rms9 = -1;
        SciDoubleArray errX, errY, errDis;
        rc = calib9.PointCalibrate(imgPts, wldPts, /*type 平面*/ 0, /*Installation*/ 0,
                                   /*ChangXY*/ false, &proj, &sX, &sY, &rms9, &errX, &errY, &errDis);
        std::printf("[真实] PointCalibrate rc=%ld\n", rc);
        if (rc != 0) return 1;
        printMatrix("nineCalibMatrix", proj);
        double maxDis = 0;
        for (int i = 0; i < errDis.Length(); ++i) {
            double e; errDis.Select(i, &e); if (std::fabs(e) > maxDis) maxDis = std::fabs(e);
        }
        // 像素当量：世界单位残差 / 平均尺度（世界单位每像素）
        double avgScale = 0.5 * (sX + sY);
        std::printf("[真实] scaleX=%.7f scaleY=%.7f 世界单位/px（格距≈%.1f px/单位）\n",
                    sX, sY, 1.0 / avgScale);
        std::printf("[真实] 拟合 Rms=%.7f 世界单位 (≈%.4f px), 最大点偏差=%.7f 世界单位 (≈%.4f px)\n",
                    rms9, rms9 / avgScale, maxDis, maxDis / avgScale);

        // 与 SDK GUI 保存的标定解（calib_data.xml）逐项对照
        std::printf("[真实] 对照 SDK GUI 解(calib_data.xml): 矩阵 a11=0.004233 a22=-0.004236 "
                    "tx=-3.027629 ty=2.398271, Scale=(0.0042328,0.00423579), residual=0.0011992\n");

        // 可视化：逐行紧排为 width 宽缓冲，画 9 个十字标记后裁剪到靶面区域
        std::vector<unsigned char> packed((size_t)bw * bh);
        for (int y = 0; y < bh; ++y)
            for (int x = 0; x < bw; ++x) packed[(size_t)y * bw + x] = bd[(size_t)y * bstep + x];
        for (int i = 0; i < 9; ++i)
            drawCross(packed, bw, bh, blobs[i].cx, blobs[i].cy, /*half*/ 70, /*thick*/ 2,
                      /*mark*/ 120);
        // 裁剪掉左上角的滑块控件残留，聚焦 3x3 点阵
        int cx0 = 330, cy0 = 175, cw = 780, chh = 780;
        cw = std::min(cw, bw - cx0); chh = std::min(chh, bh - cy0);
        std::vector<unsigned char> crop((size_t)cw * chh);
        for (int y = 0; y < chh; ++y)
            for (int x = 0; x < cw; ++x)
                crop[(size_t)y * cw + x] = packed[(size_t)(y + cy0) * bw + (x + cx0)];
        if (!saveGrayWH(crop, cw, chh, "ninepoint_board")) return 2;
    }

    std::printf("CH05 EXAMPLE OK\n");
    return 0;
}
