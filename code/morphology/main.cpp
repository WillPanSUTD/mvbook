#include "SciData.h"
#include "SciSvMorphology.h"
#include <cstdio>
#include <cstdlib>
#include <vector>

static const int W = 480, H = 360;

// ---------- 基础工具 ----------

static void fillRect(std::vector<unsigned char>& img, int r0, int r1, int c0, int c1, unsigned char v) {
    for (int r = r0; r < r1; ++r)
        for (int c = c0; c < c1; ++c) img[r * W + c] = v;
}

// 合成二值场景（前景 255 / 背景 0），全部坐标硬编码，保证确定性：
//   A. 实心矩形：内部带 1x1/2x2 黑洞（胡椒），边缘带 1-2px 毛刺
//   B. 两个团块由 2px 高的细桥连接
//   C. 矩形被 1px 与 2px 的细缝完全割裂成三段
//   D. 3px 厚的细长条（开运算 3x3 保留、5x5 抹除的对照特征）
//   E. 孤立噪声点：6 个 1x1 + 4 个 2x2
static std::vector<unsigned char> makeBinaryScene() {
    std::vector<unsigned char> img(W * H, 0);

    // A. 矩形 rows[40,160) cols[40,200)
    fillRect(img, 40, 160, 40, 200, 255);
    // A: 1x1 胡椒洞
    img[60 * W + 70] = 0; img[90 * W + 120] = 0; img[130 * W + 170] = 0;
    // A: 2x2 胡椒洞
    fillRect(img, 70, 72, 150, 152, 0);
    fillRect(img, 110, 112, 80, 82, 0);
    fillRect(img, 140, 142, 60, 62, 0);
    // A: 毛刺——顶边 1px 宽竖刺、右边 2px 宽横刺、左边 1px 宽横刺
    fillRect(img, 26, 40, 100, 101, 255);
    fillRect(img, 60, 62, 200, 215, 255);
    fillRect(img, 130, 131, 25, 40, 255);

    // B. 两团块 + 2px 桥：rows[200,280)，cols[60,140) 与 [200,280)，桥 rows[238,240) cols[140,200)
    fillRect(img, 200, 280, 60, 140, 255);
    fillRect(img, 200, 280, 200, 280, 255);
    fillRect(img, 238, 240, 140, 200, 255);

    // C. 矩形 rows[200,320) cols[320,440)，被 1px 缝(col 360)与 2px 缝(cols 400-401)割裂
    fillRect(img, 200, 320, 320, 440, 255);
    fillRect(img, 200, 320, 360, 361, 0);
    fillRect(img, 200, 320, 400, 402, 0);

    // D. 3px 厚细长条 rows[336,339) cols[40,440)
    fillRect(img, 336, 339, 40, 440, 255);

    // E. 孤立噪声点：1x1 共 6 个
    img[ 20 * W + 300] = 255; img[ 60 * W + 320] = 255; img[100 * W + 440] = 255;
    img[180 * W + 260] = 255; img[330 * W +  40] = 255; img[350 * W + 300] = 255;
    // E: 2x2 共 4 个
    fillRect(img,  30,  32, 380, 382, 255);
    fillRect(img, 160, 162, 240, 242, 255);
    fillRect(img, 190, 192,  30,  32, 255);
    fillRect(img, 320, 322, 460, 462, 255);
    return img;
}

// 灰度场景：水平光照梯度(30→160) + 16 个小亮斑(背景+70)，模拟不均匀照明下的小亮缺陷
static std::vector<unsigned char> makeGrayScene() {
    std::vector<unsigned char> img(W * H, 0);
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c)
            img[r * W + c] = (unsigned char)(30 + 130 * c / (W - 1));
    const int rows[4] = { 60, 150, 240, 300 };
    const int cols[4] = { 60, 170, 280, 390 };
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) {
            int sz = 2 + (i + j) % 4;                       // 斑点尺寸 2..5 px
            for (int r = rows[i]; r < rows[i] + sz; ++r)
                for (int c = cols[j]; c < cols[j] + sz; ++c) {
                    int v = img[r * W + c] + 70;
                    img[r * W + c] = (unsigned char)(v > 255 ? 255 : v);
                }
        }
    return img;
}

static void saveBuf(const std::vector<unsigned char>& buf, const char* name) {
    std::vector<unsigned char> copy = buf;
    SciImage img(copy.data(), W, H, W, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\morphology\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

static void saveImg(SciImage& img, const char* name) {
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\morphology\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

// 把 SDK 输出图像拷回连续缓冲（按 Step 逐行）
static std::vector<unsigned char> toVec(SciImage& img) {
    std::vector<unsigned char> out(W * H);
    unsigned char* p = img.ImageData();
    int step = img.Step();
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c) out[r * W + c] = p[r * step + c];
    return out;
}

static long countFg(const std::vector<unsigned char>& buf) {
    long n = 0;
    for (auto v : buf) if (v >= 128) ++n;
    return n;
}

// 8 连通连通域计数（栈式洪泛填充，避免递归）
static int countBlobs(const std::vector<unsigned char>& buf) {
    std::vector<unsigned char> seen(W * H, 0);
    std::vector<int> stack;
    int blobs = 0;
    for (int i = 0; i < W * H; ++i) {
        if (buf[i] < 128 || seen[i]) continue;
        ++blobs;
        stack.clear(); stack.push_back(i); seen[i] = 1;
        while (!stack.empty()) {
            int cur = stack.back(); stack.pop_back();
            int r = cur / W, c = cur % W;
            for (int dr = -1; dr <= 1; ++dr)
                for (int dc = -1; dc <= 1; ++dc) {
                    int rr = r + dr, cc = c + dc;
                    if (rr < 0 || rr >= H || cc < 0 || cc >= W) continue;
                    int k = rr * W + cc;
                    if (buf[k] >= 128 && !seen[k]) { seen[k] = 1; stack.push_back(k); }
                }
        }
    }
    return blobs;
}

int main() {
    auto scene = makeBinaryScene();
    saveBuf(scene, "scene_binary");

    SciROI roi;
    SciPoint tl(0, 0), br(W - 1, H - 1);   // GenRect1 接收非 const 引用，必须用具名变量
    roi.GenRect1(tl, br);

    // 形态核：3x3 / 5x5 矩形，锚点居中
    SciMorphStructure e3, e5, e11;
    long rc = e3.CreateElement(3, 3, 1, 1, SCI_MS_RECT);
    std::printf("CreateElement 3x3 rc=%ld\n", rc); if (rc) std::exit(1);
    rc = e5.CreateElement(5, 5, 2, 2, SCI_MS_RECT);
    std::printf("CreateElement 5x5 rc=%ld\n", rc); if (rc) std::exit(1);
    rc = e11.CreateElement(11, 11, 5, 5, SCI_MS_RECT);
    std::printf("CreateElement 11x11 rc=%ld\n", rc); if (rc) std::exit(1);

    SCIMV::SciSvMorphology m;
    SciImage src(scene.data(), W, H, W, 1, SCI_IMAGE_8U);
    SciImage dErode, dDilate, dOpen, dClose, dOpen5;

    rc = m.Erode(src, roi, e3, 1, &dErode);
    std::printf("Erode3 rc=%ld\n", rc); if (rc) std::exit(1);
    saveImg(dErode, "erode3");

    rc = m.Dilate(src, roi, e3, 1, &dDilate);
    std::printf("Dilate3 rc=%ld\n", rc); if (rc) std::exit(1);
    saveImg(dDilate, "dilate3");

    rc = m.Open(src, roi, e3, 1, &dOpen);
    std::printf("Open3 rc=%ld\n", rc); if (rc) std::exit(1);
    saveImg(dOpen, "open3");

    rc = m.Close(src, roi, e3, 1, &dClose);
    std::printf("Close3 rc=%ld\n", rc); if (rc) std::exit(1);
    saveImg(dClose, "close3");

    rc = m.Open(src, roi, e5, 1, &dOpen5);
    std::printf("Open5 rc=%ld\n", rc); if (rc) std::exit(1);
    saveImg(dOpen5, "open5");

    auto vErode = toVec(dErode), vDilate = toVec(dDilate);
    auto vOpen  = toVec(dOpen),  vClose  = toVec(dClose), vOpen5 = toVec(dOpen5);

    std::printf("\n-- foreground pixel counts (>=128) --\n");
    std::printf("scene   : %ld\n", countFg(scene));
    std::printf("erode3  : %ld\n", countFg(vErode));
    std::printf("dilate3 : %ld\n", countFg(vDilate));
    std::printf("open3   : %ld\n", countFg(vOpen));
    std::printf("close3  : %ld\n", countFg(vClose));
    std::printf("open5   : %ld\n", countFg(vOpen5));

    std::printf("\n-- connected blobs (8-conn) --\n");
    std::printf("scene  : %d\n", countBlobs(scene));
    std::printf("erode3 : %d  (bridge broken, noise dots gone)\n", countBlobs(vErode));
    std::printf("open3  : %d  (noise dots removed, sizes preserved)\n", countBlobs(vOpen));
    std::printf("close3 : %d  (1-2px gaps sealed)\n", countBlobs(vClose));
    std::printf("open5  : %d  (3px bar also lost)\n", countBlobs(vOpen5));

    // ---------- 顶帽：不均匀光照下的小亮斑提取 ----------
    auto gray = makeGrayScene();
    saveBuf(gray, "gray_scene");
    // 背景右端(≈160)比左侧亮斑峰值(≈100)更亮，全局阈值必然失败
    std::printf("\ngray scene: bg range 30..160, dimmest blob peak ~100 -> global threshold fails\n");

    SciImage gsrc(gray.data(), W, H, W, 1, SCI_IMAGE_8U);
    SciImage dTop;
    rc = m.TopHat(gsrc, roi, e11, 1, &dTop);   // 11x11 核大于最大斑点(5x5)
    std::printf("TopHat11 rc=%ld\n", rc); if (rc) std::exit(1);

    // 已知 SDK 缺陷：形态学输出的最后一行/最后一列不被处理（开运算结果为 0），
    // 顶帽在该 1px 边带上退化为原图灰度——属边界伪影，置零忽略。
    auto vTop = toVec(dTop);
    for (int c = 0; c < W; ++c) vTop[(H - 1) * W + c] = 0;
    for (int r = 0; r < H; ++r) vTop[r * W + (W - 1)] = 0;
    saveBuf(vTop, "tophat");
    std::vector<unsigned char> topBin(W * H);
    for (int i = 0; i < W * H; ++i) topBin[i] = vTop[i] >= 35 ? 255 : 0;
    saveBuf(topBin, "tophat_binary");
    std::printf("tophat_binary: fg=%ld, blobs=%d (ground truth 16 blobs)\n",
                countFg(topBin), countBlobs(topBin));

    std::printf("CH08 EXAMPLE OK\n");
    return 0;
}
