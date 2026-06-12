// 第 27 章 一维码与二维码识别
// 1) 真实样图（sample\barcodes.jpg，多码制一维码标样卡）上的一维码解码 + ISO 15416 质量分级
// 2) 渐进退化（高斯模糊 / 噪声 / 降采样 / 遮挡）下的解码鲁棒性边界
// 3) 手写 ECC200 DataMatrix 编码器（SDK 无生成 API）→ ReadDM 解码闭环验证，
//    再做模糊 + 遮挡 series，与一维码遮挡结果对照（纠错能力对比）
#pragma warning(disable:4828)   // SDK 头文件为 GBK 编码
#include "SciData.h"
#include "SciSvFilter.h"
#include "SciSvSampling.h"
#include "SciSvMatrixCode.h"
#include "SciSvBarCode.h"       // 该头无条件 #define SCI_DLL_EXPORTS dllexport，放最后
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <cctype>
#include <random>
#include <string>
#include <vector>

// ---------------------------------------------------------------- 灰度图容器
struct Gray {
    int w = 0, h = 0;
    std::vector<unsigned char> px;   // 紧凑存储 step = w
};

static void saveGray(Gray& g, const char* name) {
    SciImage img(g.px.data(), g.w, g.h, g.w, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\barcodes\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

static Gray loadGray(const char* path) {
    SciImage img;
    if (!img.ReadImage(path)) { std::printf("ReadImage failed: %s\n", path); std::exit(2); }
    Gray g; g.w = img.Width(); g.h = img.Height();
    int ch = img.Channels(), step = img.Step();
    unsigned char* d = img.ImageData();
    g.px.resize((size_t)g.w * g.h);
    for (int r = 0; r < g.h; ++r)
        for (int c = 0; c < g.w; ++c) {
            unsigned char* p = d + (size_t)r * step + (size_t)c * ch;
            g.px[(size_t)r * g.w + c] = (ch >= 3)
                ? (unsigned char)((299 * p[2] + 587 * p[1] + 114 * p[0]) / 1000)  // 存储为 BGR
                : p[0];
        }
    std::printf("loaded %s: %dx%d ch=%d\n", path, g.w, g.h, ch);
    return g;
}

static std::string varStr(const SciVar& v) {
    if (v.ValType() == StringVal && v.S()) return std::string(v.S());
    if (v.ValType() == WStringVal && v.WS()) {
        std::string s;
        for (const wchar_t* w = v.WS(); *w; ++w) s += (*w < 128) ? (char)*w : '?';
        return s;
    }
    return std::string();
}

// ---------------------------------------------------------------- 彩色叠加容器（BGR）
struct RGB {
    int w = 0, h = 0;
    std::vector<unsigned char> px;   // step = w*3，BGR
};

static RGB grayToRGB(const Gray& g) {
    RGB r; r.w = g.w; r.h = g.h; r.px.resize((size_t)g.w * g.h * 3);
    for (size_t i = 0; i < g.px.size(); ++i) {
        unsigned char v = g.px[i];
        r.px[i * 3 + 0] = v; r.px[i * 3 + 1] = v; r.px[i * 3 + 2] = v;
    }
    return r;
}

static void saveRGB(RGB& r, const char* name) {
    SciImage img(r.px.data(), r.w * 3, r.h, r.w, 3, SCI_IMAGE_8U);  // (data, step=W*3, rows=H, cols=W, ch, depth)
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\barcodes\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

static void putPix(RGB& r, int x, int y, unsigned char B, unsigned char G, unsigned char R) {
    if (x < 0 || x >= r.w || y < 0 || y >= r.h) return;
    size_t i = ((size_t)y * r.w + x) * 3;
    r.px[i + 0] = B; r.px[i + 1] = G; r.px[i + 2] = R;
}

static void rgbBox(RGB& r, int x0, int y0, int x1, int y1, int th,
                   unsigned char B, unsigned char G, unsigned char R) {
    for (int t = 0; t < th; ++t) {
        for (int x = x0; x <= x1; ++x) { putPix(r, x, y0 - t, B, G, R); putPix(r, x, y1 + t, B, G, R); }
        for (int y = y0; y <= y1; ++y) { putPix(r, x0 - t, y, B, G, R); putPix(r, x1 + t, y, B, G, R); }
    }
}

// ---------------------------------------------------------------- 5x7 点阵字库（叠加标签用）
// 每字符 7 行，每行 5 bit（bit4=最左列）；覆盖 0-9 A-Z 与 - _ space : . / #
static int fontRows(char c, unsigned char out[7]) {
    static const struct { char c; unsigned char g[7]; } F[] = {
        {'0',{0x0E,0x11,0x13,0x15,0x19,0x11,0x0E}}, {'1',{0x04,0x0C,0x04,0x04,0x04,0x04,0x0E}},
        {'2',{0x0E,0x11,0x01,0x02,0x04,0x08,0x1F}}, {'3',{0x1F,0x02,0x04,0x02,0x01,0x11,0x0E}},
        {'4',{0x02,0x06,0x0A,0x12,0x1F,0x02,0x02}}, {'5',{0x1F,0x10,0x1E,0x01,0x01,0x11,0x0E}},
        {'6',{0x06,0x08,0x10,0x1E,0x11,0x11,0x0E}}, {'7',{0x1F,0x01,0x02,0x04,0x08,0x08,0x08}},
        {'8',{0x0E,0x11,0x11,0x0E,0x11,0x11,0x0E}}, {'9',{0x0E,0x11,0x11,0x0F,0x01,0x02,0x0C}},
        {'A',{0x0E,0x11,0x11,0x1F,0x11,0x11,0x11}}, {'B',{0x1E,0x11,0x11,0x1E,0x11,0x11,0x1E}},
        {'C',{0x0E,0x11,0x10,0x10,0x10,0x11,0x0E}}, {'D',{0x1E,0x11,0x11,0x11,0x11,0x11,0x1E}},
        {'E',{0x1F,0x10,0x10,0x1E,0x10,0x10,0x1F}}, {'F',{0x1F,0x10,0x10,0x1E,0x10,0x10,0x10}},
        {'G',{0x0E,0x11,0x10,0x17,0x11,0x11,0x0F}}, {'H',{0x11,0x11,0x11,0x1F,0x11,0x11,0x11}},
        {'I',{0x0E,0x04,0x04,0x04,0x04,0x04,0x0E}}, {'J',{0x07,0x02,0x02,0x02,0x02,0x12,0x0C}},
        {'K',{0x11,0x12,0x14,0x18,0x14,0x12,0x11}}, {'L',{0x10,0x10,0x10,0x10,0x10,0x10,0x1F}},
        {'M',{0x11,0x1B,0x15,0x15,0x11,0x11,0x11}}, {'N',{0x11,0x11,0x19,0x15,0x13,0x11,0x11}},
        {'O',{0x0E,0x11,0x11,0x11,0x11,0x11,0x0E}}, {'P',{0x1E,0x11,0x11,0x1E,0x10,0x10,0x10}},
        {'Q',{0x0E,0x11,0x11,0x11,0x15,0x12,0x0D}}, {'R',{0x1E,0x11,0x11,0x1E,0x14,0x12,0x11}},
        {'S',{0x0F,0x10,0x10,0x0E,0x01,0x01,0x1E}}, {'T',{0x1F,0x04,0x04,0x04,0x04,0x04,0x04}},
        {'U',{0x11,0x11,0x11,0x11,0x11,0x11,0x0E}}, {'V',{0x11,0x11,0x11,0x11,0x11,0x0A,0x04}},
        {'W',{0x11,0x11,0x11,0x15,0x15,0x1B,0x11}}, {'X',{0x11,0x11,0x0A,0x04,0x0A,0x11,0x11}},
        {'Y',{0x11,0x11,0x0A,0x04,0x04,0x04,0x04}}, {'Z',{0x1F,0x01,0x02,0x04,0x08,0x10,0x1F}},
        {'-',{0x00,0x00,0x00,0x1F,0x00,0x00,0x00}}, {'_',{0x00,0x00,0x00,0x00,0x00,0x00,0x1F}},
        {':',{0x00,0x04,0x00,0x00,0x00,0x04,0x00}}, {'.',{0x00,0x00,0x00,0x00,0x00,0x0C,0x0C}},
        {'/',{0x01,0x02,0x02,0x04,0x08,0x08,0x10}}, {'#',{0x0A,0x1F,0x0A,0x0A,0x1F,0x0A,0x00}},
        {' ',{0x00,0x00,0x00,0x00,0x00,0x00,0x00}},
    };
    char u = (char)std::toupper((unsigned char)c);
    for (auto& f : F) if (f.c == u) { std::memcpy(out, f.g, 7); return 1; }
    std::memcpy(out, F[40].g, 7); return 0;   // 未知字符按空格
}

// 在彩色图上渲染一行字符串（scale 倍放大），返回绘制宽度
static int rgbString(RGB& r, const std::string& s, int x0, int y0, int scale,
                     unsigned char B, unsigned char G, unsigned char R) {
    int x = x0;
    for (char ch : s) {
        unsigned char g[7]; fontRows(ch, g);
        for (int row = 0; row < 7; ++row)
            for (int col = 0; col < 5; ++col)
                if (g[row] & (1 << (4 - col)))
                    for (int sy = 0; sy < scale; ++sy)
                        for (int sx = 0; sx < scale; ++sx)
                            putPix(r, x + col * scale + sx, y0 + row * scale + sy, B, G, R);
        x += 6 * scale;
    }
    return x - x0;
}

// ---------------------------------------------------------------- 退化操作
static Gray gaussianBlur(Gray& src, double sigma) {
    int k = ((int)(sigma * 6)) | 1; if (k < 3) k = 3;     // 核宽 ~6σ，取奇数
    SciImage img(src.px.data(), src.w, src.h, src.w, 1, SCI_IMAGE_8U);
    SciROI roi; SciPoint tl(0, 0), br(src.w, src.h); roi.GenRect1(tl, br); // 排他端点→(W,H)
    SCIMV::SciSvFilter f; SciImage dst;
    long rc = f.Gaussian(img, roi, &dst, k, k, sigma, sigma);
    if (rc) { std::printf("Gaussian rc=%ld\n", rc); std::exit(1); }
    Gray g; g.w = src.w; g.h = src.h; g.px.resize((size_t)g.w * g.h);
    unsigned char* d = dst.ImageData(); int step = dst.Step();
    for (int r = 0; r < g.h; ++r) std::memcpy(&g.px[(size_t)r * g.w], d + (size_t)r * step, g.w);
    // 已知 SDK 缺陷：Gaussian 损坏输出最右 1-2 列 → 用相邻列修补
    for (int r = 0; r < g.h; ++r) {
        unsigned char v = g.px[(size_t)r * g.w + g.w - 3];
        g.px[(size_t)r * g.w + g.w - 2] = v;
        g.px[(size_t)r * g.w + g.w - 1] = v;
    }
    return g;
}

static Gray addNoise(const Gray& src, double sigma) {
    std::mt19937 rng(42);                                  // 固定种子保证可复现
    std::normal_distribution<double> n(0.0, sigma);
    Gray g = src;
    for (auto& p : g.px) {
        int v = (int)(p + n(rng) + 0.5);
        p = (unsigned char)(v < 0 ? 0 : (v > 255 ? 255 : v));
    }
    return g;
}

static Gray rescale(Gray& src, double f) {
    SciImage img(src.px.data(), src.w, src.h, src.w, 1, SCI_IMAGE_8U);
    SCIMV::SciSvSampling s; SciImage dst;
    int nw = (int)(src.w * f + 0.5), nh = (int)(src.h * f + 0.5);
    long rc = s.Sampling(img, nw, nh, SCI_SV_RESAMPLE_AREA, &dst);   // AREA：抗混叠缩小
    if (rc) { std::printf("Sampling rc=%ld\n", rc); std::exit(1); }
    Gray g; g.w = nw; g.h = nh; g.px.resize((size_t)nw * nh);
    unsigned char* d = dst.ImageData(); int step = dst.Step();
    for (int r = 0; r < nh; ++r) std::memcpy(&g.px[(size_t)r * nw], d + (size_t)r * step, nw);
    return g;
}

static void fillRect(Gray& g, int x0, int y0, int x1, int y1, unsigned char v) {
    if (x0 < 0) x0 = 0; if (y0 < 0) y0 = 0;
    if (x1 > g.w) x1 = g.w; if (y1 > g.h) y1 = g.h;
    for (int r = y0; r < y1; ++r)
        for (int c = x0; c < x1; ++c) g.px[(size_t)r * g.w + c] = v;
}

// ---------------------------------------------------------------- 一维码解码
struct Code1D {
    std::string text; long long type = 0;
    double x0 = 0, y0 = 0, x1 = 0, y1 = 0;
    float orient = 0, ppm = 0;
    SciBarCodeQuality15416 q{};
};

static const char* typeName(long long t) {
    switch (t) {
    case SCI_CODETYPE_CODE39:  return "CODE39";
    case SCI_CODETYPE_CODE128: return "CODE128";
    case SCI_CODETYPE_EAN8:    return "EAN8";
    case SCI_CODETYPE_EAN13:   return "EAN13";
    case SCI_CODETYPE_UPC_A:   return "UPC_A";
    case SCI_CODETYPE_UPC_E:   return "UPC_E";
    case SCI_CODETYPE_CODE93:  return "CODE93";
    case SCI_CODETYPE_ITF:     return "ITF";
    case SCI_CODETYPE_CODABAR: return "CODABAR";
    default:                   return "OTHER";
    }
}

// 标样卡上出现的一维码制（逐一尝试；FindBarcode 的 barcodeType 无"自动"档）
static const struct { int type; const char* name; } TYPES1D[] = {
    { SCI_CODETYPE_CODE39,  "CODE39"  }, { SCI_CODETYPE_CODE128, "CODE128" },
    { SCI_CODETYPE_EAN8,    "EAN8"    }, { SCI_CODETYPE_EAN13,   "EAN13"   },
    { SCI_CODETYPE_UPC_A,   "UPC_A"   }, { SCI_CODETYPE_UPC_E,   "UPC_E"   },
    { SCI_CODETYPE_CODE93,  "CODE93"  }, { SCI_CODETYPE_ITF,     "ITF"     },
};

static long decode1D(Gray& g, int type, int codeNumber, bool quality, std::vector<Code1D>* out) {
    out->clear();
    SciImage img(g.px.data(), g.w, g.h, g.w, 1, SCI_IMAGE_8U);
    SciROI roi; SciPoint tl(0, 0), br(g.w, g.h); roi.GenRect1(tl, br);
    SCIMV::SciSvBarCode bc;
    Sci1DCodeArray res; SciROIArray rects, bad;        // 三个输出都传实体，避免 NULL 崩溃
    long rc = bc.FindBarcode(img, roi, type, /*polarity 深条浅底*/1, /*sampleRate*/0,
                             /*contrastLevel*/2, codeNumber, /*timeOut*/10000,
                             /*codeCheck*/0, /*decodeDirection*/0, /*sendStartEnd*/false,
                             quality, &res, &rects, &bad);
    if (rc) return rc;
    for (int i = 0; i < res.Length(); ++i) {
        Sci1DCode& c = res[i];
        Code1D o;
        o.type = (long long)c.codeType; o.text = varStr(c.codeString);
        o.orient = c.orientation; o.ppm = c.pixelPerModule; o.q = c.qualityLevel_15416;
        o.x0 = 1e18; o.y0 = 1e18; o.x1 = -1e18; o.y1 = -1e18;
        for (int j = 0; j < c.points.Length(); ++j) {
            SciPoint p = c.points[j];
            if (p.x < o.x0) o.x0 = p.x; if (p.x > o.x1) o.x1 = p.x;
            if (p.y < o.y0) o.y0 = p.y; if (p.y > o.y1) o.y1 = p.y;
        }
        out->push_back(o);
    }
    return 0;
}

// 对一幅图逐码制扫描，归并去重，返回所有解码到的一维码
static std::vector<Code1D> decodeAll1D(Gray& g, int perType, bool quality) {
    std::vector<Code1D> all;
    for (auto& t : TYPES1D) {
        std::vector<Code1D> found;
        long rc = decode1D(g, t.type, perType, quality, &found);
        if (rc) continue;
        for (auto& c : found) {
            bool dup = false;
            for (auto& a : all)
                if (a.type == c.type && a.text == c.text &&
                    std::fabs(a.x0 - c.x0) < 15 && std::fabs(a.y0 - c.y0) < 15) dup = true;
            if (!dup) all.push_back(c);
        }
    }
    return all;
}

// 判断退化图是否仍能解出某个期望字符串（按真值核对，发现误读则单独标记）
static std::string row1D(Gray& g, const std::vector<std::string>& truth) {
    std::vector<Code1D> found = decodeAll1D(g, 3, false);
    std::string row;
    for (const auto& e : truth) {
        bool ok = false;
        for (const auto& f : found) if (f.text == e) ok = true;
        row += ok ? "  OK   " : "  --   ";
    }
    char buf[64];
    std::snprintf(buf, sizeof(buf), " (found=%d)", (int)found.size());
    row += buf;
    // 与真值不符的"成功"解码 = 误读
    for (const auto& f : found) {
        bool matched = false;
        for (const auto& e : truth) if (f.text == e) matched = true;
        if (!matched && !f.text.empty()) {
            row += " MISREAD["; row += typeName(f.type); row += "]:\""; row += f.text; row += "\"";
        }
    }
    return row;
}

// ---------------------------------------------------------------- ECC200 DataMatrix 编码器
// SDK 只有解码 API（ReadDM/ReadQR），无生成 API → 依据 ISO/IEC 16022 手写编码器。
// 由 SDK ReadDM 解码回原文即构成编码-解码闭环验证。
static unsigned char gfExp[510], gfLog[256];
static void gfInit() {
    int x = 1;
    for (int i = 0; i < 255; ++i) {
        gfExp[i] = (unsigned char)x; gfLog[x] = (unsigned char)i;
        x <<= 1; if (x & 0x100) x ^= 0x12D;               // ECC200 本原多项式 301
    }
    for (int i = 255; i < 510; ++i) gfExp[i] = gfExp[i - 255];
}
static unsigned char gfMul(unsigned char a, unsigned char b) {
    if (!a || !b) return 0;
    return gfExp[gfLog[a] + gfLog[b]];
}
// RS 校验字：生成多项式 g(x)=∏_{i=1..necc}(x-α^i)
static std::vector<unsigned char> rsEcc(const std::vector<unsigned char>& data, int necc) {
    std::vector<unsigned char> gen(1, 1);
    for (int i = 1; i <= necc; ++i) {
        std::vector<unsigned char> ng(gen.size() + 1, 0);
        for (size_t j = 0; j < gen.size(); ++j) {
            ng[j] = (unsigned char)(ng[j] ^ gen[j]);
            ng[j + 1] = (unsigned char)(ng[j + 1] ^ gfMul(gen[j], gfExp[i]));
        }
        gen.swap(ng);
    }
    std::vector<unsigned char> msg(data);
    msg.resize(data.size() + necc, 0);
    for (size_t k = 0; k < data.size(); ++k) {
        unsigned char coef = msg[k];
        if (!coef) continue;
        for (size_t j = 0; j < gen.size(); ++j)
            msg[k + j] = (unsigned char)(msg[k + j] ^ gfMul(gen[j], coef));
    }
    return std::vector<unsigned char>(msg.end() - necc, msg.end());
}

// ISO 16022 附录 F 标准放置算法（数据区 nrow x ncol）
struct DMPlacer {
    int nrow, ncol;
    const std::vector<unsigned char>& cw;
    std::vector<int> grid;                                // -1 未填，0/1 模块
    int pos = 0;
    DMPlacer(int r, int c, const std::vector<unsigned char>& w)
        : nrow(r), ncol(c), cw(w), grid((size_t)r * c, -1) {}
    bool has(int r, int c) const { return grid[(size_t)r * ncol + c] >= 0; }
    void module(int r, int c, int p, int bit) {           // bit: 1=MSB ... 8=LSB
        if (r < 0) { r += nrow; c += 4 - ((nrow + 4) % 8); }
        if (c < 0) { c += ncol; r += 4 - ((ncol + 4) % 8); }
        grid[(size_t)r * ncol + c] = (cw[p] >> (8 - bit)) & 1;
    }
    void utah(int r, int c, int p) {
        module(r - 2, c - 2, p, 1); module(r - 2, c - 1, p, 2);
        module(r - 1, c - 2, p, 3); module(r - 1, c - 1, p, 4); module(r - 1, c, p, 5);
        module(r, c - 2, p, 6); module(r, c - 1, p, 7); module(r, c, p, 8);
    }
    void corner1(int p) {
        module(nrow - 1, 0, p, 1); module(nrow - 1, 1, p, 2); module(nrow - 1, 2, p, 3);
        module(0, ncol - 2, p, 4); module(0, ncol - 1, p, 5);
        module(1, ncol - 1, p, 6); module(2, ncol - 1, p, 7); module(3, ncol - 1, p, 8);
    }
    void corner2(int p) {
        module(nrow - 3, 0, p, 1); module(nrow - 2, 0, p, 2); module(nrow - 1, 0, p, 3);
        module(0, ncol - 4, p, 4); module(0, ncol - 3, p, 5); module(0, ncol - 2, p, 6);
        module(0, ncol - 1, p, 7); module(1, ncol - 1, p, 8);
    }
    void corner3(int p) {
        module(nrow - 3, 0, p, 1); module(nrow - 2, 0, p, 2); module(nrow - 1, 0, p, 3);
        module(0, ncol - 2, p, 4); module(0, ncol - 1, p, 5);
        module(1, ncol - 1, p, 6); module(2, ncol - 1, p, 7); module(3, ncol - 1, p, 8);
    }
    void corner4(int p) {
        module(nrow - 1, 0, p, 1); module(nrow - 1, ncol - 1, p, 2);
        module(0, ncol - 3, p, 3); module(0, ncol - 2, p, 4); module(0, ncol - 1, p, 5);
        module(1, ncol - 3, p, 6); module(1, ncol - 2, p, 7); module(1, ncol - 1, p, 8);
    }
    void place() {
        int row = 4, col = 0;
        do {
            if (row == nrow && col == 0) corner1(pos++);
            if (row == nrow - 2 && col == 0 && (ncol % 4) != 0) corner2(pos++);
            if (row == nrow - 2 && col == 0 && (ncol % 8) == 4) corner3(pos++);
            if (row == nrow + 4 && col == 2 && (ncol % 8) == 0) corner4(pos++);
            do {
                if (row < nrow && col >= 0 && !has(row, col)) utah(row, col, pos++);
                row -= 2; col += 2;
            } while (row >= 0 && col < ncol);
            row += 1; col += 3;
            do {
                if (row >= 0 && col < ncol && !has(row, col)) utah(row, col, pos++);
                row += 2; col -= 2;
            } while (row < nrow && col >= 0);
            row += 3; col += 1;
        } while (row < nrow || col < ncol);
        if (!has(nrow - 1, ncol - 1)) {                   // 右下角固定 2x2 棋盘
            grid[(size_t)(nrow - 1) * ncol + ncol - 1] = 1;
            grid[(size_t)(nrow - 2) * ncol + ncol - 2] = 1;
        }
    }
};

// 16x16 ECC200（12 数据字 + 12 校验字，可纠 6 个错误码字）
static std::vector<int> encodeDM16(const std::string& text) {
    const int kData = 12, kEcc = 12, kSym = 16, kReg = 14;
    // ASCII 编码：双数字 → 130+数值，其余字符 → ASCII+1
    std::vector<unsigned char> data;
    for (size_t i = 0; i < text.size();) {
        if (i + 1 < text.size() && isdigit((unsigned char)text[i]) && isdigit((unsigned char)text[i + 1])) {
            data.push_back((unsigned char)(130 + (text[i] - '0') * 10 + (text[i + 1] - '0')));
            i += 2;
        } else {
            data.push_back((unsigned char)(text[i] + 1));
            i += 1;
        }
    }
    if ((int)data.size() > kData) { std::printf("DM message too long\n"); std::exit(1); }
    if ((int)data.size() < kData) {
        data.push_back(129);                               // 第一个填充字
        while ((int)data.size() < kData) {                 // 253 态随机化填充
            int p = (int)data.size() + 1;                  // 码字位置（1 起）
            int v = 129 + ((149 * p) % 253) + 1;
            if (v > 254) v -= 254;
            data.push_back((unsigned char)v);
        }
    }
    std::vector<unsigned char> ecc = rsEcc(data, kEcc);
    std::vector<unsigned char> cw(data);
    cw.insert(cw.end(), ecc.begin(), ecc.end());
    DMPlacer pl(kReg, kReg, cw);
    pl.place();
    if (pl.pos != kData + kEcc) { std::printf("DM placement error pos=%d\n", pl.pos); std::exit(1); }
    // 加定位图形：左列/底行实线，顶行/右列交替时钟
    std::vector<int> sym((size_t)kSym * kSym, 0);
    for (int r = 0; r < kSym; ++r)
        for (int c = 0; c < kSym; ++c) {
            int v;
            if (c == 0 || r == kSym - 1) v = 1;
            else if (r == 0) v = (c % 2 == 0) ? 1 : 0;
            else if (c == kSym - 1) v = (r % 2 == 1) ? 1 : 0;
            else v = pl.grid[(size_t)(r - 1) * kReg + (c - 1)];
            sym[(size_t)r * kSym + c] = v;
        }
    return sym;
}

static Gray renderDM(const std::vector<int>& sym, int n, int module, int quiet) {
    Gray g; g.w = g.h = (n + 2 * quiet) * module;
    g.px.assign((size_t)g.w * g.h, 255);
    for (int r = 0; r < n; ++r)
        for (int c = 0; c < n; ++c)
            if (sym[(size_t)r * n + c])
                fillRect(g, (quiet + c) * module, (quiet + r) * module,
                         (quiet + c + 1) * module, (quiet + r + 1) * module, 0);
    return g;
}

static long decodeDM(Gray& g, bool quality, std::string* text, SciDMCode* info) {
    text->clear();
    SciImage img(g.px.data(), g.w, g.h, g.w, 1, SCI_IMAGE_8U);
    SciROI roi; SciPoint tl(0, 0), br(g.w, g.h); roi.GenRect1(tl, br);
    SCIMV::SciSvMatrixCode mc;
    SciDMCodeArray ret; SciVarArray strs; SciROIArray cand;
    long rc = mc.ReadDM(img, roi, /*polarity 深码浅底*/1, /*dmStyle 自动*/-1,
                        /*minSize*/6, /*maxSize*/20, /*minContrast*/30, /*mirror 自动*/0,
                        /*codeNum*/1, /*timeOut*/10000, /*model*/0,
                        quality, false, false, false, false,
                        /*outCandidate*/false, /*outModuleArray*/false,
                        /*decodeStrType UTF-8*/1, /*outStrType UTF-8*/1,
                        &ret, &strs, &cand);
    if (rc) return rc;
    if (ret.Length() < 1) return -1;
    *text = varStr(ret[0].codeString);
    if (text->empty() && strs.Length() > 0) *text = varStr(strs[0]);
    if (info) *info = ret[0];
    return 0;
}

static std::string rowDM(Gray& g, const std::string& expected) {
    std::string text;
    long rc = decodeDM(g, false, &text, nullptr);
    char buf[160];
    if (rc == 0 && text == expected)
        std::snprintf(buf, sizeof(buf), "  OK    \"%s\"", text.c_str());
    else
        std::snprintf(buf, sizeof(buf), "  --    (rc=%ld%s%s)", rc,
                      text.empty() ? "" : " text=", text.c_str());
    return std::string(buf);
}

// ---------------------------------------------------------------- 主流程
int main(int argc, char** argv) {
    const char* srcPath = (argc > 1) ? argv[1] : "sample\\barcodes.jpg";
    gfInit();

    // ===== 1. 真实样图一维码解码（多码制标样卡）=====
    std::printf("===== [1] real image 1D decode (multi-symbology chart) =====\n");
    Gray real = loadGray(srcPath);

    std::vector<Code1D> codes = decodeAll1D(real, 4, true);
    std::printf("\ndecoded %d 1D symbol(s):\n", (int)codes.size());
    for (auto& c : codes) {
        std::printf("  %-8s \"%s\"  orient=%.1fdeg ppm=%.2f bbox=(%.0f,%.0f)-(%.0f,%.0f)\n",
                    typeName(c.type), c.text.c_str(), c.orient, c.ppm, c.x0, c.y0, c.x1, c.y1);
        std::printf("    ISO15416: overall=%.1f decode=%.1f edgeDet=%.1f symContrast=%.1f minRefl=%.1f "
                    "minEdgeContrast=%.1f modulation=%.1f quietZone=%.1f decodability=%.1f defects=%.1f\n",
                    c.q.overallQuality, c.q.decode, c.q.edgeDetermination, c.q.symbolContrast,
                    c.q.minReflectance, c.q.minEdgeContrast, c.q.modulation, c.q.quietZone,
                    c.q.decodability, c.q.defects);
    }
    if (codes.empty()) { std::printf("no 1D barcode decoded on clean image\n"); return 1; }

    // 真值（取自标样卡印刷标注），用于退化实验的误读检测
    std::vector<std::string> truth;
    for (auto& c : codes) truth.push_back(c.text);

    // 叠加：在真实标样卡上画出每个码的检测框 + 解码字符串标签 → 引导图
    RGB vis = grayToRGB(real);
    int lab = real.w > 1400 ? 3 : 2;                       // 标签字号随分辨率
    for (auto& c : codes) {
        rgbBox(vis, (int)c.x0, (int)c.y0, (int)c.x1, (int)c.y1, 3, 0, 0, 255);  // 红框
        std::string label = std::string(typeName(c.type)) + " " + c.text;
        int ty = (int)c.y0 - 7 * lab - 4;
        if (ty < 1) ty = (int)c.y1 + 5;
        rgbString(vis, label, (int)c.x0, ty, lab, 0, 0, 255);
    }
    saveRGB(vis, "real_barcode");

    // ===== 2. 一维码鲁棒性 series =====
    std::printf("\n===== [2] 1D robustness series (multi-symbology) =====\n");
    std::printf("%-12s", "variant");
    for (auto& t : truth) std::printf("%-7s", t.size() > 6 ? t.substr(0, 6).c_str() : t.c_str());
    std::printf("\n");
    std::printf("%-12s%s\n", "clean", row1D(real, truth).c_str());

    double sigmas[] = { 1.0, 2.0, 3.0 };
    for (double s : sigmas) {
        Gray b = gaussianBlur(real, s);
        char name[32]; std::snprintf(name, sizeof(name), "blur_s%.0f", s);
        std::printf("%-12s%s\n", name, row1D(b, truth).c_str());
        if (s == 2.0) saveGray(b, "degraded_blur2");
    }
    double nsig[] = { 10.0, 30.0, 50.0 };
    for (double s : nsig) {
        Gray n = addNoise(real, s);
        char name[32]; std::snprintf(name, sizeof(name), "noise_s%.0f", s);
        std::printf("%-12s%s\n", name, row1D(n, truth).c_str());
        if (s == 30.0) saveGray(n, "degraded_noise30");
    }
    double scales[] = { 0.5, 0.35, 0.25 };
    for (double f : scales) {
        Gray sc = rescale(real, f);
        char name[32]; std::snprintf(name, sizeof(name), "scale_%03.0f", f * 100);
        std::printf("%-12s%s\n", name, row1D(sc, truth).c_str());
        if (f == 0.35) saveGray(sc, "degraded_scale035");
    }
    // 遮挡：竖直白条贯穿每个码全高（占各自码宽 2/5/10%）——一维码无横向纠错，理论上必失败
    double occl1D[] = { 0.02, 0.05, 0.10 };
    for (double frac : occl1D) {
        Gray oc = real;
        for (auto& c : codes) {
            int sw = (int)((c.x1 - c.x0) * frac + 0.5); if (sw < 2) sw = 2;
            int cx = (int)((c.x0 + c.x1) / 2);
            fillRect(oc, cx - sw / 2, (int)c.y0 - 4, cx - sw / 2 + sw, (int)c.y1 + 4, 255);
        }
        char name[32]; std::snprintf(name, sizeof(name), "occl_%02.0fpct", frac * 100);
        std::printf("%-12s%s\n", name, row1D(oc, truth).c_str());
        if (frac == 0.10) {
            RGB ov = grayToRGB(oc);                        // 标出遮挡条位置便于阅读
            for (auto& c : codes) {
                int sw = (int)((c.x1 - c.x0) * frac + 0.5); if (sw < 2) sw = 2;
                int cx = (int)((c.x0 + c.x1) / 2);
                rgbBox(ov, cx - sw / 2, (int)c.y0 - 4, cx - sw / 2 + sw - 1, (int)c.y1 + 4, 2, 0, 0, 255);
            }
            saveRGB(ov, "barcode_occluded10");
        }
    }

    // ===== 3. 二维码：手写 ECC200 DataMatrix 编码 → SDK 解码闭环 =====
    std::printf("\n===== [3] DataMatrix encode->decode loop (hand-written ECC200, 16x16) =====\n");
    const std::string dmText = "MVBOOK CH27";
    const int kModule = 10, kQuiet = 4;
    std::vector<int> sym = encodeDM16(dmText);
    Gray dm = renderDM(sym, 16, kModule, kQuiet);
    saveGray(dm, "dm_clean");

    std::string text; SciDMCode info;
    long rc = decodeDM(dm, true, &text, &info);
    if (rc != 0 || text != dmText) {
        std::printf("clean DM decode FAILED rc=%ld text=\"%s\"\n", rc, text.c_str());
        return 1;
    }
    std::printf("clean DM decoded: \"%s\" symbol=%dx%d moduleSize=%.1fpx contrast=%d orient=%.1fdeg\n",
                text.c_str(), info.symbolRows, info.symbolCols, info.moduleSize, info.contrast,
                info.orientation);
    std::printf("ISO15415: overall=%.1f decode=%.1f contrast=%.1f modulation=%.1f "
                "fixedPatternDamage=%.1f unusedECC=%.1f axialNonUnif=%.1f gridNonUnif=%.1f\n",
                info.qualityLevel_15415.overallQuality, info.qualityLevel_15415.decodeGrade,
                info.qualityLevel_15415.contrastGrade, info.qualityLevel_15415.modulationGrade,
                info.qualityLevel_15415.fixedPatternDamageGrade,
                info.qualityLevel_15415.unusedErrCorrectionGrade,
                info.qualityLevel_15415.axialNonuniformityGrade,
                info.qualityLevel_15415.gridNonuniformityGrade);

    // ===== 4. DataMatrix 鲁棒性 series（与一维码对照）=====
    std::printf("\n===== [4] DataMatrix robustness series =====\n");
    std::printf("%-12s result\n", "variant");
    std::printf("%-12s%s\n", "clean", rowDM(dm, dmText).c_str());
    for (double s : sigmas) {
        Gray b = gaussianBlur(dm, s);
        char name[32]; std::snprintf(name, sizeof(name), "blur_s%.0f", s);
        std::printf("%-12s%s\n", name, rowDM(b, dmText).c_str());
    }
    {
        Gray n = addNoise(dm, 30.0);
        std::printf("%-12s%s\n", "noise_s30", rowDM(n, dmText).c_str());
    }
    // 遮挡：白色方块覆盖符号面积的 5/10/15/20/25%（RS 纠错可吸收适度遮挡）
    const int symPx = 16 * kModule, orgX = kQuiet * kModule, orgY = kQuiet * kModule;
    double occl2D[] = { 0.05, 0.10, 0.15, 0.20, 0.25 };
    for (double frac : occl2D) {
        int side = (int)(std::sqrt(frac) * symPx + 0.5);
        int cx = orgX + symPx / 2 + 5, cy = orgY + symPx / 2 - 6;   // 偏心放置，避开定位 L 边
        Gray oc = dm;
        fillRect(oc, cx - side / 2, cy - side / 2, cx - side / 2 + side, cy - side / 2 + side, 255);
        char name[32]; std::snprintf(name, sizeof(name), "occl_%02.0fpct", frac * 100);
        std::printf("%-12s%s\n", name, rowDM(oc, dmText).c_str());
        if (frac == 0.15) saveGray(oc, "dm_occluded15");
    }

    std::printf("\nCH27 EXAMPLE OK\n");
    return 0;
}
