#include "SciData.h"
#include "SciSvFilter.h"
#include <cstdio>
#include <vector>

int main() {
    // 合成 256x256 渐变图，避免依赖外部图片
    const int W = 256, H = 256;
    std::vector<unsigned char> buf(W * H);
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c)
            buf[r * W + c] = (unsigned char)((r + c) / 2);
    SciImage src(buf.data(), W, H, W, 1, SCI_IMAGE_8U);

    SciROI roi;
    SciPoint tl(0, 0), br(W - 1, H - 1);   // GenRect1 接收非 const 引用，必须用具名变量
    roi.GenRect1(tl, br);

    SciImage dst;
    SCIMV::SciSvFilter filter;
    long rc = filter.Gaussian(src, roi, &dst, 5, 5, 1.0, 1.0);
    std::printf("Gaussian rc=%ld\n", rc);
    if (rc != 0) return 1;
    if (!dst.SaveImage("out\\smoke_gauss.png")) { std::printf("save failed\n"); return 2; }
    std::printf("SMOKE OK\n");
    return 0;
}
