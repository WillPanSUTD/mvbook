#pragma warning(disable:4828) // SDK 头文件为 GBK 编码
#include "SciData.h"
#include "SciSvOCR.h"
#include <cmath>
#include <cstdio>
#include <cstring>
#include <random>
#include <string>
#include <vector>

// ============ 字库定义：5x7 点阵字形，0-9 + A-F（含易混对 0/D、8/B）============
static const char CHARSET[] = "0123456789ABCDEF";
static const int NCLASS = 16;
// 每字符 7 行，每行 5 bit（bit4 = 最左列）
static const unsigned char GLYPH[NCLASS][7] = {
    { 0x0E,0x11,0x13,0x15,0x19,0x11,0x0E }, // 0
    { 0x04,0x0C,0x04,0x04,0x04,0x04,0x0E }, // 1
    { 0x0E,0x11,0x01,0x02,0x04,0x08,0x1F }, // 2
    { 0x1F,0x02,0x04,0x02,0x01,0x11,0x0E }, // 3
    { 0x02,0x06,0x0A,0x12,0x1F,0x02,0x02 }, // 4
    { 0x1F,0x10,0x1E,0x01,0x01,0x11,0x0E }, // 5
    { 0x06,0x08,0x10,0x1E,0x11,0x11,0x0E }, // 6
    { 0x1F,0x01,0x02,0x04,0x08,0x08,0x08 }, // 7
    { 0x0E,0x11,0x11,0x0E,0x11,0x11,0x0E }, // 8
    { 0x0E,0x11,0x11,0x0F,0x01,0x02,0x0C }, // 9
    { 0x0E,0x11,0x11,0x1F,0x11,0x11,0x11 }, // A
    { 0x1E,0x11,0x11,0x1E,0x11,0x11,0x1E }, // B
    { 0x0E,0x11,0x10,0x10,0x10,0x11,0x0E }, // C
    { 0x1E,0x11,0x11,0x11,0x11,0x11,0x1E }, // D
    { 0x1F,0x10,0x10,0x1E,0x10,0x10,0x1F }, // E
    { 0x1F,0x10,0x10,0x1E,0x10,0x10,0x10 }, // F
};
static int glyphIndex(char c) {
    for (int i = 0; i < NCLASS; ++i)
        if (CHARSET[i] == c) return i;
    return -1;
}

// 渲染参数：4 倍放大 -> 字符 20x28 px，墨色 50 / 底色 200
static const int SC = 4, GW = 5 * SC, GH = 7 * SC;
static const int HMARGIN = 20, VMARGIN = 26, GAP = 12;
static const double BG = 200.0, INK = 50.0;

struct Img {
    int w = 0, h = 0;
    std::vector<unsigned char> p;
};

static void stampGlyph(Img& im, int gi, int x0, int y0, double ink) {
    for (int r = 0; r < 7; ++r)
        for (int c = 0; c < 5; ++c) {
            if (!(GLYPH[gi][r] & (1 << (4 - c)))) continue;
            for (int sy = 0; sy < SC; ++sy)
                for (int sx = 0; sx < SC; ++sx) {
                    int x = x0 + c * SC + sx, y = y0 + r * SC + sy;
                    if (x < 0 || x >= im.w || y < 0 || y >= im.h) continue;
                    unsigned char& px = im.p[(size_t)y * im.w + x];
                    if (ink < px) px = (unsigned char)ink;
                }
        }
}

// 渲染一行字符串：gap=字符间距（0 即相邻字符笔画贴合），sigma=高斯噪声，jitter=每字符整像素抖动
static Img renderString(const std::string& s, int gap, double sigma, int jitter, unsigned seed) {
    Img im;
    int n = (int)s.size();
    im.w = 2 * HMARGIN + n * GW + (n - 1) * gap;
    im.h = GH + 2 * VMARGIN;
    im.p.assign((size_t)im.w * im.h, (unsigned char)BG);
    std::mt19937 rng(seed);
    std::uniform_int_distribution<int> ji(-jitter, jitter);
    for (int k = 0; k < n; ++k) {
        int gi = glyphIndex(s[(size_t)k]);
        if (gi < 0) continue;
        int dx = jitter > 0 ? ji(rng) : 0, dy = jitter > 0 ? ji(rng) : 0;
        stampGlyph(im, gi, HMARGIN + k * (GW + gap) + dx, VMARGIN + dy, INK);
    }
    if (sigma > 0.0) {
        std::normal_distribution<double> noise(0.0, sigma);
        for (size_t i = 0; i < im.p.size(); ++i) {
            int v = (int)(im.p[i] + noise(rng) + 0.5);
            im.p[i] = (unsigned char)(v < 0 ? 0 : (v > 255 ? 255 : v));
        }
    }
    return im;
}

static void saveImg(const Img& im, const char* name) {
    SciImage img(const_cast<unsigned char*>(im.p.data()), im.w, im.h, im.w, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\ocr\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

// ============ SDK 分割封装：GetCharRegion(二值化) + SegCharacters(字符切分) ============
struct SegOut {
    long rc = -1;
    int n = 0;                       // 切出的字符数
    SciImageArray bin, grey;         // 逐字符二值/灰度小图
    std::vector<int> order;          // 按矩形中心 x 排序后的索引（保证从左到右）
    std::vector<double> cx;          // 各字符中心 x
    std::vector<int> bx0, by0, bx1, by1; // 各字符外接框（原图坐标）
};

static SegOut segmentChars(SCIMV::SciSvOCR& ocr, Img& im, int expectChars, bool verbose) {
    SegOut so;
    SciImage img(im.p.data(), im.w, im.h, im.w, 1, SCI_IMAGE_8U);
    SciROI roi;
    SciPoint tl(0, 0), br(im.w, im.h);   // GenRect1 右下角排他：全图传 (W,H)
    roi.GenRect1(tl, br);
    SciRegion region;
    // 手动阈值 [0,125] 选深色字符；实测 polarity 语义与头文件注释相反：
    // polarity=0 时返回的是背景连通域（整行一个 538x78 大块），必须传 polarity=1
    so.rc = ocr.GetCharRegion(img, roi, 0, 1, 0, 125, 0, 3, 3, 0, &region);
    if (so.rc != 0) {
        if (verbose) std::printf("  GetCharRegion rc=%ld\n", so.rc);
        return so;
    }
    SciRegionArray regs;
    SciROIArray lineRects, charRects;
    SciVarArray idx;
    // 1 行文本；mergeMode=1 按字符内间距合并噪声碎片；面积/宽高限幅滤噪
    so.rc = ocr.SegCharacters(region, roi, /*textLineNums*/1, /*charNums*/expectChars,
                              /*textLineInterval*/10, /*charInterval*/2,
                              /*textLineAngle*/-10, 10, /*ignoreEdge*/0,
                              /*pieceArea*/10, /*mergeMode*/1, /*charInnerInterval*/6,
                              /*Xoverlap*/2, /*mainLineD*/10, /*useSpace*/0, /*spaceWidth*/9999,
                              /*charWidth*/8, 120, /*charHeight*/14, 56,
                              /*charAngle*/-30, 30, /*charArea*/30, 9000,
                              /*ratio*/0.0f, 5.0f,
                              &so.bin, &so.grey, &regs, &lineRects, &charRects, &idx);
    if (so.rc != 0) {
        if (verbose) std::printf("  SegCharacters rc=%ld\n", so.rc);
        return so;
    }
    so.n = so.bin.Length();
    // 取每个字符的外接框（charRects 可能是 RECT1 或 RECT2），按中心 x 排序保证从左到右
    for (int k = 0; k < so.n; ++k) {
        SciROI r = charRects[k];
        SciPoint a, b, c;
        double w = 0, h = 0, ang = 0, cxx = 0;
        int x0 = 0, y0 = 0, x1 = 0, y1 = 0;
        if (r.GetRect1(&a, &b)) {
            x0 = (int)a.x; y0 = (int)a.y; x1 = (int)b.x; y1 = (int)b.y;
            cxx = 0.5 * (a.x + b.x);
        } else if (r.GetRect2(&c, &w, &h, &ang)) {
            x0 = (int)(c.x - w / 2); y0 = (int)(c.y - h / 2);
            x1 = (int)(c.x + w / 2); y1 = (int)(c.y + h / 2);
            cxx = c.x;
        }
        so.cx.push_back(cxx);
        so.bx0.push_back(x0); so.by0.push_back(y0);
        so.bx1.push_back(x1); so.by1.push_back(y1);
        so.order.push_back(k);
    }
    for (size_t a2 = 0; a2 + 1 < so.order.size(); ++a2)        // 选择排序（字符数小）
        for (size_t b2 = a2 + 1; b2 < so.order.size(); ++b2)
            if (so.cx[(size_t)so.order[b2]] < so.cx[(size_t)so.order[a2]]) {
                int t = so.order[a2]; so.order[a2] = so.order[b2]; so.order[b2] = t;
            }
    if (verbose) {
        std::printf("  segmented %d chars, boxes:", so.n);
        for (size_t k = 0; k < so.order.size(); ++k) {
            int i = so.order[k];
            std::printf(" [%d,%d-%d,%d]", so.bx0[(size_t)i], so.by0[(size_t)i], so.bx1[(size_t)i], so.by1[(size_t)i]);
        }
        std::printf("\n");
    }
    return so;
}

// ============ SDK 识别封装 ============
struct RecOut {
    long rc = -1;
    std::string text;
    std::vector<double> scores;
};

static RecOut recognizeChars(SCIMV::SciSvOCR& ocr, SegOut& seg) {
    RecOut ro;
    SciImageArray arr;
    for (size_t k = 0; k < seg.order.size(); ++k) {
        SciImage ci = seg.bin[seg.order[k]];   // 默认分类器吃二值小图
        arr.Append(ci);
    }
    SciVar replaceChar("?");
    SciVar result;
    SciVarArray scores;
    Sci2DVarArray resultAll;
    Sci2DVarArray scoresAll;
    ro.rc = ocr.Recognize(arr, /*minScore*/0, /*Xscale*/0.5f, 2.0f, /*Yscale*/0.5f, 2.0f,
                          replaceChar, &result, &scores, &resultAll, &scoresAll);
    if (ro.rc != 0) return ro;
    const char* s = result.S();
    ro.text = s ? s : "";
    for (int i = 0; i < scores.Length(); ++i) ro.scores.push_back(scores[i].D());
    return ro;
}

// 结果标注：双线框 + 框上方画出识别字形（2 倍小字形），识别错误处加粗下划线
static void drawBox(Img& im, int x0, int y0, int x1, int y1, unsigned char val) {
    if (x0 < 0) x0 = 0;
    if (y0 < 0) y0 = 0;
    if (x1 > im.w - 1) x1 = im.w - 1;
    if (y1 > im.h - 1) y1 = im.h - 1;
    for (int x = x0; x <= x1; ++x) { im.p[(size_t)y0 * im.w + x] = val; im.p[(size_t)y1 * im.w + x] = val; }
    for (int y = y0; y <= y1; ++y) { im.p[(size_t)y * im.w + x0] = val; im.p[(size_t)y * im.w + x1] = val; }
}

static void drawSmallGlyph(Img& im, char c, int x0, int y0, unsigned char val) {
    int gi = glyphIndex(c);
    if (gi < 0) {                                   // 未知字符（如 '?'）画实心块
        for (int y = y0; y < y0 + 14; ++y)
            for (int x = x0; x < x0 + 10; ++x)
                if (x >= 0 && x < im.w && y >= 0 && y < im.h) im.p[(size_t)y * im.w + x] = val;
        return;
    }
    for (int r = 0; r < 7; ++r)
        for (int c2 = 0; c2 < 5; ++c2) {
            if (!(GLYPH[gi][r] & (1 << (4 - c2)))) continue;
            for (int sy = 0; sy < 2; ++sy)
                for (int sx = 0; sx < 2; ++sx) {
                    int x = x0 + c2 * 2 + sx, y = y0 + r * 2 + sy;
                    if (x >= 0 && x < im.w && y >= 0 && y < im.h)
                        im.p[(size_t)y * im.w + x] = val;
                }
        }
}

int main() {
    setvbuf(stdout, NULL, _IONBF, 0);   // SDK 崩溃时不丢日志
    SCIMV::SciSvOCR ocr;

    // ---- 1. 训练图：16 字符一行（干净）+ 3 行轻度退化增广（σ=5、抖动 ±1px）----
    std::string trainText(CHARSET);
    Img trainImg = renderString(trainText, GAP, 0.0, 0, 1);
    saveImg(trainImg, "train_chars");

    std::printf("---- train: segment + AddSamples + Train(0) ----\n");
    int totalSamples = 0;
    for (int rep = 0; rep < 4; ++rep) {            // rep0=干净母版，rep1-3=轻度退化增广
        Img im = rep == 0 ? trainImg : renderString(trainText, GAP, 5.0, 1, 10 + (unsigned)rep);
        SegOut seg = segmentChars(ocr, im, NCLASS, rep == 0);
        if (seg.rc != 0 || seg.n != NCLASS) {
            std::printf("train row %d: seg rc=%ld n=%d (expect %d) FAILED\n", rep, seg.rc, seg.n, NCLASS);
            return 1;
        }
        SciImageArray imgs;
        SciVarArray labels;
        for (int k = 0; k < NCLASS; ++k) {
            SciImage ci = seg.bin[seg.order[(size_t)k]];
            imgs.Append(ci);
            char lab[2] = { CHARSET[k], 0 };
            SciVar v(lab);
            labels.Append(v);
        }
        long rc = ocr.AddSamples(imgs, labels);
        if (rc != 0) { std::printf("AddSamples rc=%ld\n", rc); return 1; }
        totalSamples += NCLASS;
    }
    int sampleNum = 0, classNum = 0;
    long rc = ocr.GetSampleCount(&sampleNum);
    if (rc != 0) { std::printf("GetSampleCount rc=%ld\n", rc); return 1; }
    rc = ocr.GetClassesCount(&classNum);
    if (rc != 0) { std::printf("GetClassesCount rc=%ld\n", rc); return 1; }
    rc = ocr.Train(0);                              // 0 = 默认分类器（二值小图输入）
    std::printf("Train(0) rc=%ld  samples=%d classes=%d\n", rc, sampleNum, classNum);
    if (rc != 0) return 1;

    // 训练自检：对干净训练行识别应 100%
    {
        SegOut seg = segmentChars(ocr, trainImg, NCLASS, false);
        if (seg.rc != 0 || seg.n != NCLASS) { std::printf("self-check seg failed\n"); return 1; }
        RecOut ro = recognizeChars(ocr, seg);
        if (ro.rc != 0) { std::printf("self-check Recognize rc=%ld\n", ro.rc); return 1; }
        std::printf("self-check on clean training row: \"%s\" (expect \"%s\") %s\n",
                    ro.text.c_str(), trainText.c_str(), ro.text == trainText ? "OK" : "MISMATCH");
        if (ro.text != trainText) return 1;
    }

    // ---- 2. 测试串识别："8A0F31"，σ=5 噪声 + 每字符 ±1px 抖动 ----
    const std::string GT = "8A0F31";
    std::printf("---- recognize test string \"%s\" (sigma=5, jitter=1) ----\n", GT.c_str());
    Img testImg = renderString(GT, GAP, 5.0, 1, 42);
    saveImg(testImg, "test_string");
    SegOut tseg = segmentChars(ocr, testImg, (int)GT.size(), true);
    if (tseg.rc != 0 || tseg.n != (int)GT.size()) {
        std::printf("test seg failed rc=%ld n=%d\n", tseg.rc, tseg.n);
        return 1;
    }
    RecOut trec = recognizeChars(ocr, tseg);
    if (trec.rc != 0) { std::printf("Recognize rc=%ld\n", trec.rc); return 1; }
    std::printf("result: \"%s\"  GT: \"%s\"  %s\n", trec.text.c_str(), GT.c_str(),
                trec.text == GT ? "all correct" : "HAS ERRORS");
    std::printf("%-6s %-5s %-5s %s\n", "pos", "GT", "rec", "score");
    for (size_t i = 0; i < GT.size(); ++i) {
        char r = i < trec.text.size() ? trec.text[i] : '?';
        double sc = i < trec.scores.size() ? trec.scores[i] : -1.0;
        std::printf("%-6d %-5c %-5c %.3f%s\n", (int)i, GT[i], r, sc, r == GT[i] ? "" : "  <-- wrong");
    }
    // 标注图：框 + 框上方识别字形（错误处加下划线）
    {
        Img anno = testImg;
        for (size_t k = 0; k < tseg.order.size(); ++k) {
            int i = tseg.order[k];
            drawBox(anno, tseg.bx0[(size_t)i] - 3, tseg.by0[(size_t)i] - 3, tseg.bx1[(size_t)i] + 3, tseg.by1[(size_t)i] + 3, 255);
            drawBox(anno, tseg.bx0[(size_t)i] - 4, tseg.by0[(size_t)i] - 4, tseg.bx1[(size_t)i] + 4, tseg.by1[(size_t)i] + 4, 0);
            char r = k < trec.text.size() ? trec.text[k] : '?';
            int gx = (int)(tseg.cx[(size_t)i] - 5), gy = tseg.by0[(size_t)i] - 21;
            drawSmallGlyph(anno, r, gx, gy, 0);
            if (r != GT[k])                          // 错误识别处加粗下划线
                for (int y = gy + 15; y < gy + 17; ++y)
                    for (int x = gx - 1; x < gx + 11; ++x)
                        if (x >= 0 && x < anno.w && y >= 0 && y < anno.h)
                            anno.p[(size_t)y * anno.w + x] = 0;
        }
        saveImg(anno, "ocr_result");
    }

    // ---- 3. 易混字符压力测试：0/D、8/B，σ=10..50，每档 10 次试验 ----
    const std::string CS = "0D8B";
    const int SIGMAS[] = { 10, 20, 30, 40, 50 };
    const int NSIG = 5, NTRIAL = 10;
    std::printf("---- confusion stress: string \"%s\", %d trials per sigma ----\n", CS.c_str(), NTRIAL);
    std::printf("%-7s %6s %6s %6s %6s %8s %8s  %s\n",
                "sigma", "0", "D", "8", "B", "all", "segfail", "confusions");
    bool savedCase = false;
    int caseSigma = -1;
    std::string caseGotText;
    for (int si = 0; si < NSIG; ++si) {
        int sigma = SIGMAS[si];
        int correct[4] = { 0, 0, 0, 0 }, segFail = 0;
        std::string confList;
        Img lastImg;
        for (int t = 0; t < NTRIAL; ++t) {
            unsigned seed = 1000u + (unsigned)(si * NTRIAL + t);
            Img im = renderString(CS, GAP, (double)sigma, 1, seed);
            SegOut seg = segmentChars(ocr, im, (int)CS.size(), false);
            bool fail = false;
            if (seg.rc != 0 || seg.n != (int)CS.size()) {
                ++segFail;                           // 分割失败：4 个字符全部计错
                fail = true;
            } else {
                RecOut ro = recognizeChars(ocr, seg);
                if (ro.rc != 0) { ++segFail; fail = true; }
                else {
                    for (size_t i = 0; i < CS.size(); ++i) {
                        char r = i < ro.text.size() ? ro.text[i] : '?';
                        if (r == CS[i]) ++correct[i];
                        else {
                            fail = true;
                            char buf[8];
                            std::snprintf(buf, sizeof(buf), " %c>%c", CS[i], r);
                            if (confList.size() < 40 && confList.find(buf) == std::string::npos)
                                confList += buf;
                        }
                    }
                    if (fail && !savedCase) caseGotText = ro.text;
                }
            }
            if (fail && !savedCase) {                // 保存最低 σ 的首个失败案例
                saveImg(im, "confusion_case");
                savedCase = true;
                caseSigma = sigma;
            }
            lastImg = im;
        }
        int sumC = correct[0] + correct[1] + correct[2] + correct[3];
        std::printf("%-7d %5.0f%% %5.0f%% %5.0f%% %5.0f%% %7.1f%% %8d %s\n", sigma,
                    100.0 * correct[0] / NTRIAL, 100.0 * correct[1] / NTRIAL,
                    100.0 * correct[2] / NTRIAL, 100.0 * correct[3] / NTRIAL,
                    100.0 * sumC / (4.0 * NTRIAL), segFail,
                    confList.empty() ? "-" : confList.c_str());
        if (si == NSIG - 1 && !savedCase) {          // 全程无失败则保存最高档样例
            saveImg(lastImg, "confusion_case");
            caseSigma = sigma;
        }
    }
    if (caseGotText.empty())
        std::printf("confusion_case.png: sigma=%d (%s)\n", caseSigma,
                    savedCase ? "first failure (seg-level)" : "no failure up to max sigma, sample image");
    else
        std::printf("confusion_case.png: sigma=%d first failure, GT \"%s\" -> \"%s\"\n",
                    caseSigma, CS.c_str(), caseGotText.c_str());

    // ---- 4. 分割敏感性：字符间距压到 0（笔画贴合）----
    std::printf("---- touching chars: \"%s\" with gap=0 (sigma=5) ----\n", GT.c_str());
    Img touchImg = renderString(GT, 0, 5.0, 0, 7);
    saveImg(touchImg, "touching_chars");
    SegOut useg = segmentChars(ocr, touchImg, (int)GT.size(), true);
    int touchN = useg.n;
    std::string touchText = "(seg failed)";
    if (useg.rc != 0) {
        std::printf("touching: SegCharacters rc=%ld -> segmentation FAILED (classic OCR failure mode)\n", useg.rc);
    } else {
        std::printf("touching: segmented %d chars (expect %d)%s\n", touchN, (int)GT.size(),
                    touchN == (int)GT.size() ? "" : "  <-- mis-split");
        RecOut ro = recognizeChars(ocr, useg);
        if (ro.rc == 0) {
            touchText = ro.text;
            std::printf("touching recognize: \"%s\"  GT \"%s\"  %s\n", ro.text.c_str(), GT.c_str(),
                        ro.text == GT ? "correct (SDK recovered)" : "WRONG -- segmentation drives OCR");
        } else {
            std::printf("touching Recognize rc=%ld\n", ro.rc);
        }
    }

    std::printf("CH28 EXAMPLE OK (test=\"%s\" rec=\"%s\" | touching n=%d rec=\"%s\")\n",
                GT.c_str(), trec.text.c_str(), touchN, touchText.c_str());
    return 0;
}
