// 第 10 章 几何变换：旋转插值对比 / 重采样累积误差 / 降采样混叠 / 镜像与裁剪
#include "SciData.h"
#include "SciSvRotationShift.h"   // RotateShiftImage（注意：不暴露插值方式参数）
#include "SciSvImageCropping.h"
#include "SciSvMirror.h"
#include "SciSvSampling.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

static const int W = 480, H = 360;
static const double PI = 3.14159265358979323846;

// ---------- 测试场景：对插值敏感的细结构 ----------
// 亮背景 + 文本状小块 + 1px 细线（横/竖/斜）+ 2px 细棋盘格 + 圆环
static std::vector<unsigned char> makeScene() {
    std::vector<unsigned char> img(W * H, 180);
    // 文本状小块（左上角，6 行，确定性 LCG 决定块宽与间隔）
    unsigned int seed = 12345u;
    auto rnd = [&seed]() { seed = seed * 1664525u + 1013904223u; return seed >> 16; };
    for (int line = 0; line < 6; ++line) {
        int y0 = 24 + line * 16;
        int x = 24;
        while (x < 176) {
            int bw = 8 + (int)(rnd() % 18u);
            int gap = 4 + (int)(rnd() % 6u);
            if (x + bw > 180) bw = 180 - x;
            for (int r = y0; r < y0 + 7; ++r)
                for (int c = x; c < x + bw; ++c) img[r * W + c] = 40;
            x += bw + gap;
        }
    }
    // 2px 细棋盘格 80x80，覆盖图像中心 (239.5,179.5)
    for (int r = 140; r < 220; ++r)
        for (int c = 200; c < 280; ++c)
            img[r * W + c] = (((r / 2) + (c / 2)) % 2 == 0) ? 40 : 240;
    // 圆环：圆心 (370,100)，半径 55，宽约 2.4px
    for (int r = 40; r <= 160; ++r)
        for (int c = 310; c <= 430; ++c) {
            double d = std::sqrt((c - 370.0) * (c - 370.0) + (r - 100.0) * (r - 100.0));
            if (std::fabs(d - 55.0) <= 1.2) img[r * W + c] = 40;
        }
    // 1px 亮横线 ×3（y=250/256/262）
    for (int y : {250, 256, 262})
        for (int c = 30; c <= 200; ++c) img[y * W + c] = 250;
    // 1px 暗竖线 ×3（x=60/66/72）
    for (int x : {60, 66, 72})
        for (int r = 200; r <= 330; ++r) img[r * W + x] = 30;
    // 1px 暗斜线 (300,240)->(440,330)
    for (int i = 0; i <= 140; ++i) {
        int c = 300 + i;
        int r = 240 + (int)(i * 90.0 / 140.0 + 0.5);
        img[r * W + c] = 30;
    }
    return img;
}

// ---------- 手写旋转（逆映射）：与章节数学一一对应 ----------
// SDK 的 RotateShiftImage 不暴露插值方式参数，因此最近邻/双线性对比用手写实现
enum Interp { INTERP_NN, INTERP_BILINEAR };

static std::vector<unsigned char> rotateImage(const std::vector<unsigned char>& src,
                                              double angleDeg, Interp interp) {
    const double a = angleDeg * PI / 180.0;
    const double ca = std::cos(a), sa = std::sin(a);
    const double cx = (W - 1) / 2.0, cy = (H - 1) / 2.0;   // 绕图像中心
    std::vector<unsigned char> dst(W * H, 0);
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
            const double dx = x - cx, dy = y - cy;
            const double sx =  ca * dx + sa * dy + cx;     // 逆映射：目标像素←源坐标
            const double sy = -sa * dx + ca * dy + cy;
            if (interp == INTERP_NN) {
                const int ix = (int)std::lround(sx), iy = (int)std::lround(sy);
                if (ix >= 0 && ix < W && iy >= 0 && iy < H) dst[y * W + x] = src[iy * W + ix];
            } else {
                const int x0 = (int)std::floor(sx), y0 = (int)std::floor(sy);
                if (x0 >= 0 && x0 + 1 < W && y0 >= 0 && y0 + 1 < H) {
                    const double fx = sx - x0, fy = sy - y0;
                    const double v = src[y0 * W + x0] * (1 - fx) * (1 - fy)
                                   + src[y0 * W + x0 + 1] * fx * (1 - fy)
                                   + src[(y0 + 1) * W + x0] * (1 - fx) * fy
                                   + src[(y0 + 1) * W + x0 + 1] * fx * fy;
                    dst[y * W + x] = (unsigned char)(v + 0.5);
                }
            }
        }
    return dst;
}

// 平均绝对差；radius>0 时只统计绕图像中心的内切圆盘（剔除旋转裁剪区）
static double meanAbsDiff(const std::vector<unsigned char>& a,
                          const std::vector<unsigned char>& b, double radius = -1.0) {
    const double cx = (W - 1) / 2.0, cy = (H - 1) / 2.0;
    double sum = 0.0; long long n = 0;
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
            if (radius > 0) {
                const double dx = x - cx, dy = y - cy;
                if (dx * dx + dy * dy > radius * radius) continue;
            }
            sum += std::abs((int)a[y * W + x] - (int)b[y * W + x]);
            ++n;
        }
    return sum / (double)n;
}

// 80x80 裁剪 + ×4 复制放大（像素级查看锯齿）
static std::vector<unsigned char> cropUp4(const std::vector<unsigned char>& src,
                                          int x0, int y0, int cw, int ch) {
    std::vector<unsigned char> out(cw * 4 * ch * 4);
    for (int y = 0; y < ch * 4; ++y)
        for (int x = 0; x < cw * 4; ++x)
            out[y * cw * 4 + x] = src[(y0 + y / 4) * W + (x0 + x / 4)];
    return out;
}

static void saveBuf(const std::vector<unsigned char>& buf, int w, int h, const char* name) {
    std::vector<unsigned char> copy = buf;
    SciImage img(copy.data(), w, h, w, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\geometric_transforms\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

static void saveSci(SciImage& img, const char* name) {
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\geometric_transforms\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

// SciImage(8U 单通道) -> vector（按 Step 逐行拷贝）
static std::vector<unsigned char> toVec(SciImage& img) {
    std::vector<unsigned char> v(img.Width() * img.Height());
    const unsigned char* p = img.ImageData();
    for (int y = 0; y < img.Height(); ++y)
        for (int x = 0; x < img.Width(); ++x)
            v[y * img.Width() + x] = p[y * img.Step() + x];
    return v;
}

int main() {
    long rc;
    auto scene = makeScene();
    saveBuf(scene, W, H, "scene");
    SciImage srcImg(scene.data(), W, H, W, 1, SCI_IMAGE_8U);

    // ---- 1) 旋转 17°：最近邻 vs 双线性（手写逆映射，唯一差别是采样方式）----
    auto rotNN  = rotateImage(scene, 17.0, INTERP_NN);
    auto rotBil = rotateImage(scene, 17.0, INTERP_BILINEAR);
    saveBuf(rotNN,  W, H, "rot17_nn");
    saveBuf(rotBil, W, H, "rot17_bilinear");
    // 同区域 80x80 裁剪 ×4 放大：锯齿 vs 平滑
    saveBuf(cropUp4(rotNN,  200, 140, 80, 80), 320, 320, "crop_nn_x4");
    saveBuf(cropUp4(rotBil, 200, 140, 80, 80), 320, 320, "crop_bilinear_x4");

    // ---- SDK 旋转探测：RotateShiftImage 用的是哪种插值/方向？----
    SCIMV::SciSvRotationShift rot;
    SciColor black(0, 0, 0);
    SciImage sdkRot;
    rc = rot.RotateShiftImage(srcImg, black, 17.0f, false, 0, 0, &sdkRot);
    std::printf("RotateShiftImage(17deg) rc=%ld\n", rc); if (rc) std::exit(1);
    {
        auto sdkVec = toVec(sdkRot);
        auto rotNNm  = rotateImage(scene, -17.0, INTERP_NN);
        auto rotBilm = rotateImage(scene, -17.0, INTERP_BILINEAR);
        std::printf("SDK17 vs manual NN(+17)  MAD(disc170)=%.4f\n", meanAbsDiff(sdkVec, rotNN,  170));
        std::printf("SDK17 vs manual BIL(+17) MAD(disc170)=%.4f\n", meanAbsDiff(sdkVec, rotBil, 170));
        std::printf("SDK17 vs manual NN(-17)  MAD(disc170)=%.4f\n", meanAbsDiff(sdkVec, rotNNm, 170));
        std::printf("SDK17 vs manual BIL(-17) MAD(disc170)=%.4f\n", meanAbsDiff(sdkVec, rotBilm, 170));
    }

    // ---- 2) 重采样累积误差：10° × 36 次（双线性）= 转回原位，但图像已"糊"了 ----
    auto accum = scene;
    for (int i = 0; i < 36; ++i) accum = rotateImage(accum, 10.0, INTERP_BILINEAR);
    saveBuf(accum, W, H, "accum_rot36");
    std::vector<unsigned char> diffImg(W * H);
    for (int i = 0; i < W * H; ++i)
        diffImg[i] = (unsigned char)std::abs((int)accum[i] - (int)scene[i]);
    saveBuf(diffImg, W, H, "accum_rot_diff");
    std::printf("accum 36x10deg bilinear: MAD(full)=%.4f  MAD(disc170)=%.4f\n",
                meanAbsDiff(accum, scene), meanAbsDiff(accum, scene, 170));
    // 对照：等价的一步 360°（恒等）—— 把链式变换合成一个矩阵就没有累积损失
    auto oneStep = rotateImage(scene, 360.0, INTERP_BILINEAR);
    std::printf("single-step 360deg bilinear: MAD(full)=%.4f  MAD(disc170)=%.4f\n",
                meanAbsDiff(oneStep, scene), meanAbsDiff(oneStep, scene, 170));
    // 参考：SDK 旋转同样链式调用 36 次的损失
    {
        SciImage cur = srcImg.DeepCopy();
        for (int i = 0; i < 36; ++i) {
            SciImage next;
            rc = rot.RotateShiftImage(cur, black, 10.0f, false, 0, 0, &next);
            if (rc) { std::printf("RotateShiftImage(step %d) rc=%ld\n", i, rc); std::exit(1); }
            cur = next.DeepCopy();
        }
        auto sdkAccum = toVec(cur);
        std::printf("SDK accum 36x10deg: MAD(disc170)=%.4f\n", meanAbsDiff(sdkAccum, scene, 170));
    }

    // ---- 3) 降采样 ×4：最近邻直接抽取（混叠）vs AREA 区域平均（相当于盒式预滤波）----
    SCIMV::SciSvSampling smp;
    SciImage dnN, dnA, upN, upA;
    rc = smp.Sampling(srcImg, W / 4, H / 4, SCI_SV_RESAMPLE_NEAREST, &dnN);
    std::printf("Sampling(down4,NEAREST) rc=%ld\n", rc); if (rc) std::exit(1);
    rc = smp.Sampling(srcImg, W / 4, H / 4, SCI_SV_RESAMPLE_AREA, &dnA);
    std::printf("Sampling(down4,AREA) rc=%ld\n", rc); if (rc) std::exit(1);
    // 为便于显示，再用最近邻放大回 480x360（像素复制，不引入新信息）
    rc = smp.Sampling(dnN, W, H, SCI_SV_RESAMPLE_NEAREST, &upN);
    std::printf("Sampling(up4,NEAREST<-naive) rc=%ld\n", rc); if (rc) std::exit(1);
    rc = smp.Sampling(dnA, W, H, SCI_SV_RESAMPLE_NEAREST, &upA);
    std::printf("Sampling(up4,NEAREST<-area) rc=%ld\n", rc); if (rc) std::exit(1);
    saveSci(upN, "down4_naive");
    saveSci(upA, "down4_prefiltered");

    // ---- 4) 镜像 + 裁剪（一行式工具操作）----
    SCIMV::SciSvMirror mir;
    SciImage mirImg;
    rc = mir.Mirror(srcImg, SCI_MIRROR_HOR, &mirImg);   // 水平镜像（左右翻转）
    std::printf("Mirror(HOR) rc=%ld\n", rc); if (rc) std::exit(1);
    saveSci(mirImg, "mirror_h");

    SCIMV::SciSvImageCropping cropper;
    SciROI roi;
    SciPoint tl(305, 35), br(434, 164);                 // 圆环所在 130x130 区域
    roi.GenRect1(tl, br);
    SciImage cropImg;
    rc = cropper.ImageCrop(srcImg, roi, 0, 0, &cropImg);
    std::printf("ImageCrop rc=%ld (out %dx%d)\n", rc, cropImg.Width(), cropImg.Height());
    if (rc) std::exit(1);
    saveSci(cropImg, "crop_region");

    std::printf("CH10 EXAMPLE OK\n");
    return 0;
}
