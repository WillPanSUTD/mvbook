// 第 8 章 形态学：基础二值形态学 + 实拍注塑件毛刺分离 + 实拍 BGA 不均匀照明顶帽提取
// 实拍工业样本：Steger, Ulrich & Wiedemann 2018 / MVTec HALCON 配套样例
//   - molding_flash_detection/molding_flashes_01.png（注塑件溢料毛刺）
//   - bga_inspection/bga1_01.png（BGA 焊球阵列，叠加不均匀照明梯度用于顶帽提取）
#pragma warning(disable : 4828)
#include "SciData.h"
#include "SciSvMorphology.h"
#include <cstdio>
#include <cstdlib>
#include <vector>

static const int W = 480, H = 360;

static void fillRect(std::vector<unsigned char>& img, int r0, int r1, int c0, int c1, unsigned char v) {
    for (int r = r0; r < r1; ++r)
        for (int c = c0; c < c1; ++c) img[r * W + c] = v;
}

static std::vector<unsigned char> makeBinaryScene() {
    std::vector<unsigned char> img(W * H, 0);
    fillRect(img, 40, 160, 40, 200, 255);
    img[60 * W + 70] = 0; img[90 * W + 120] = 0; img[130 * W + 170] = 0;
    fillRect(img, 70, 72, 150, 152, 0);
    fillRect(img, 110, 112, 80, 82, 0);
    fillRect(img, 140, 142, 60, 62, 0);
    fillRect(img, 26, 40, 100, 101, 255);
    fillRect(img, 60, 62, 200, 215, 255);
    fillRect(img, 130, 131, 25, 40, 255);
    fillRect(img, 200, 280, 60, 140, 255);
    fillRect(img, 200, 280, 200, 280, 255);
    fillRect(img, 238, 240, 140, 200, 255);
    fillRect(img, 200, 320, 320, 440, 255);
    fillRect(img, 200, 320, 360, 361, 0);
    fillRect(img, 200, 320, 400, 402, 0);
    fillRect(img, 336, 339, 40, 440, 255);
    img[ 20 * W + 300] = 255; img[ 60 * W + 320] = 255; img[100 * W + 440] = 255;
    img[180 * W + 260] = 255; img[330 * W +  40] = 255; img[350 * W + 300] = 255;
    fillRect(img,  30,  32, 380, 382, 255);
    fillRect(img, 160, 162, 240, 242, 255);
    fillRect(img, 190, 192,  30,  32, 255);
    fillRect(img, 320, 322, 460, 462, 255);
    return img;
}

static void saveBuf(const std::vector<unsigned char>& buf, int w, int h, const char* name) {
    std::vector<unsigned char> copy = buf;
    SciImage img(copy.data(), w, h, w, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\morphology\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

static void saveImg(SciImage& img, const char* name) {
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\morphology\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

static std::vector<unsigned char> toVec(SciImage& img, int w, int h) {
    std::vector<unsigned char> out(w * h);
    unsigned char* p = img.ImageData();
    int step = img.Step();
    for (int r = 0; r < h; ++r)
        for (int c = 0; c < w; ++c) out[r * w + c] = p[r * step + c];
    return out;
}

static long countFg(const std::vector<unsigned char>& buf) {
    long n = 0;
    for (auto v : buf) if (v >= 128) ++n;
    return n;
}

static int countBlobs(const std::vector<unsigned char>& buf, int w, int h) {
    std::vector<unsigned char> seen(w * h, 0);
    std::vector<int> stack;
    int blobs = 0;
    for (int i = 0; i < w * h; ++i) {
        if (buf[i] < 128 || seen[i]) continue;
        ++blobs;
        stack.clear(); stack.push_back(i); seen[i] = 1;
        while (!stack.empty()) {
            int cur = stack.back(); stack.pop_back();
            int r = cur / w, c = cur % w;
            for (int dr = -1; dr <= 1; ++dr)
                for (int dc = -1; dc <= 1; ++dc) {
                    int rr = r + dr, cc = c + dc;
                    if (rr < 0 || rr >= h || cc < 0 || cc >= w) continue;
                    int k = rr * w + cc;
                    if (buf[k] >= 128 && !seen[k]) { seen[k] = 1; stack.push_back(k); }
                }
        }
    }
    return blobs;
}

int main() {
    auto scene = makeBinaryScene();
    saveBuf(scene, W, H, "scene_binary");

    SciROI roi;
    SciPoint tl(0, 0), br(W, H);
    roi.GenRect1(tl, br);

    SciMorphStructure e3, e5, e13;
    if (e3.CreateElement(3, 3, 1, 1, SCI_MS_RECT)) std::exit(1);
    if (e5.CreateElement(5, 5, 2, 2, SCI_MS_RECT)) std::exit(1);
    if (e13.CreateElement(13, 13, 6, 6, SCI_MS_RECT)) std::exit(1);

    SCIMV::SciSvMorphology m;
    SciImage src(scene.data(), W, H, W, 1, SCI_IMAGE_8U);
    SciImage dErode, dDilate, dOpen, dClose, dOpen5;

    if (m.Erode(src, roi, e3, 1, &dErode)) std::exit(1);   saveImg(dErode, "erode3");
    if (m.Dilate(src, roi, e3, 1, &dDilate)) std::exit(1); saveImg(dDilate, "dilate3");
    if (m.Open(src, roi, e3, 1, &dOpen)) std::exit(1);     saveImg(dOpen, "open3");
    if (m.Close(src, roi, e3, 1, &dClose)) std::exit(1);   saveImg(dClose, "close3");
    if (m.Open(src, roi, e5, 1, &dOpen5)) std::exit(1);    saveImg(dOpen5, "open5");

    auto vErode = toVec(dErode, W, H), vDilate = toVec(dDilate, W, H);
    auto vOpen  = toVec(dOpen, W, H),  vClose  = toVec(dClose, W, H), vOpen5 = toVec(dOpen5, W, H);

    std::printf("-- binary test-card foreground pixel counts --\n");
    std::printf("scene=%ld erode3=%ld dilate3=%ld open3=%ld close3=%ld open5=%ld\n",
                countFg(scene), countFg(vErode), countFg(vDilate), countFg(vOpen), countFg(vClose), countFg(vOpen5));
    std::printf("blobs: scene=%d erode3=%d open3=%d close3=%d open5=%d\n",
                countBlobs(scene, W, H), countBlobs(vErode, W, H), countBlobs(vOpen, W, H),
                countBlobs(vClose, W, H), countBlobs(vOpen5, W, H));

    // ---------- 顶帽：实拍 BGA 焊球 + 不均匀背景渐变 ----------
    SciImage bgaFile;
    if (!bgaFile.ReadImage("sample\\halcon_bga.png") || bgaFile.ImageData() == nullptr) {
        std::printf("ReadImage sample\\halcon_bga.png failed\n"); return 1;
    }
    std::vector<unsigned char> gray(W * H);
    const unsigned char* bp = bgaFile.ImageData();
    int bst = bgaFile.Step();
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c) {
            // 叠加强烈斜向光照背景（0..135），使右端背景高于左端焊球，全局阈值必然失败
            int bgAdd = (int)(135.0 * c / (W - 1));
            int v = (int)(bp[r * bst + c] * 0.65) + bgAdd;
            gray[r * W + c] = (unsigned char)(v > 255 ? 255 : v);
        }
    saveBuf(gray, W, H, "gray_scene");

    SciImage gsrc(gray.data(), W, H, W, 1, SCI_IMAGE_8U);
    SciImage dTop;
    long rc = m.TopHat(gsrc, roi, e13, 1, &dTop);
    std::printf("\nTopHat13 (real BGA + uneven background) rc=%ld\n", rc);
    if (rc) std::exit(1);

    auto vTop = toVec(dTop, W, H);
    saveBuf(vTop, W, H, "tophat");
    std::vector<unsigned char> topBin(W * H);
    for (int i = 0; i < W * H; ++i) topBin[i] = vTop[i] >= 45 ? 255 : 0;
    saveBuf(topBin, W, H, "tophat_binary");
    std::printf("tophat_binary (real BGA): fg=%ld, blobs=%d\n",
                countFg(topBin), countBlobs(topBin, W, H));

    std::printf("CH08 EXAMPLE OK\n");
    return 0;
}
