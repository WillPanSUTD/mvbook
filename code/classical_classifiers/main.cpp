#pragma warning(disable:4828)   // SDK 头文件为 GBK 编码，/utf-8 下抑制 C4828
#pragma warning(disable:4005)   // SCI_DLL_EXPORTS 在多个 SDK 头中重定义
// 注意 include 顺序：dllimport 风格头（Threshold/BlobAnalysis/RegionFeature）在前，
// KNN/MLP/SVM 头无条件 #define DLL_EXPORTS，必须放在最后（见 CONVENTIONS）
#include "SciData.h"
#include "SciSvThreshold.h"
#include "SciSvBlobAnalysis.h"
#include "SciSvRegionFeature.h"
#include "SciSvKNNClassifier.h"
#include "SciSvMLPClassifier.h"
#include "SciSvSVMClassifier.h"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <random>
#include <vector>
#include <functional>
#include <algorithm>

// !! SDK 缺陷（本章实测，均为进程级状态污染）：
// 1) 调用过 SciSvThreshold::ManualThreshold 之后，同进程内 SciSvKNNClassifier::Train
//    必崩溃 (0xC0000005)。因此示例拆成两个阶段、两次进程：
//      demo.exe extract   合成数据集 -> 阈值/blob/特征提取 -> samples/feature_space 图 + features.csv
//      demo.exe classify  读 features.csv -> 训练/评估三个分类器 -> decision_regions 图
// 2) MLP 与 SVM 都训练过之后（缺一不可），再训练 KNN 得到的模型悄悄损坏
//    （cluster 测试样本 0/20，近邻全错）。因此 classify 阶段按"KNN 块 -> MLP 块 -> SVM 块"
//    组织：每个分类器的全部训练+预测做完后才碰下一个分类器。
// 3) KNN Train(treeType=1 暴力搜索) 后 Classify 崩溃 —— 只用 kd-tree(0)。
// 4) MLP/SVM 的 InitializeModel 必须先 LoadModel(可以是不存在的文件) 否则报 122706011/122707003。
// 5) KNN Classify 的 classNames 字符串在 normalization=0/1 时偶发乱码 —— 用 z-score(2) 未观察到。
// 6) ~100 次 KNN Classify 之后，同进程内的下一次 KNN Train 崩溃或悄悄产出坏模型
//    （probe 实测：10 次安全、100 次崩溃）—— 每个块内所有模型先训练完，再开始批量 Classify。
// 7) KNN 的 kd-tree 构建/检索跨进程非确定：同一数据重跑偶发 ±1 个测试样本翻转
//    （手工 z-score + normalization=0 同样复现；brute-force 模式又必崩，见 3）。
//    因此 KNN 的准确率重跑时可能大幅波动（实测 5 次：91.7%～100%，最多翻转 5 样本，非确定性不限于某一训练规模档）；MLP/SVM 完全确定。

// ---------------- 常量 ----------------
static const int SW = 96, SH = 96;           // 单个样本图尺寸
static const int BG = 180, FG = 60;          // 亮背景上的暗目标
static const int NC = 3;                     // 类别数
static const int N_PER = 60;                 // 每类样本数
static const int N_TRAIN = 40, N_TEST = 20;  // 每类 训练/测试 划分
static const int N_AMBIG = 10;               // 边界(模糊)样本数
static const char* CLS[NC] = { "dot", "fiber", "cluster" };
static const char* FEAT[4] = { "area", "aniso", "circ", "comp" };
static const char* CSV_PATH = "out\\features.csv";

#define CK(msg) do { if (rc) { std::printf("%s rc=%ld\n", (msg), rc); std::exit(1); } } while (0)

// ---------------- 形状渲染（96x96 灰度小图，每图一个目标） ----------------
static std::vector<unsigned char> newCanvas() {
    return std::vector<unsigned char>(SW * SH, (unsigned char)BG);
}

// 旋转椭圆（ra>=rb，ang 弧度）
static void fillEllipse(std::vector<unsigned char>& b, double cx, double cy,
                        double ra, double rb, double ang) {
    double ca = std::cos(ang), sa = std::sin(ang);
    for (int y = 0; y < SH; ++y)
        for (int x = 0; x < SW; ++x) {
            double u = (x - cx) * ca + (y - cy) * sa;
            double v = -(x - cx) * sa + (y - cy) * ca;
            if (u * u / (ra * ra) + v * v / (rb * rb) <= 1.0) b[y * SW + x] = (unsigned char)FG;
        }
}

// 胶囊体：到中心线段距离 <= halfW（len 为线段长，总长 = len + 2*halfW）
static void fillCapsule(std::vector<unsigned char>& b, double cx, double cy,
                        double len, double halfW, double ang) {
    double ax = cx - std::cos(ang) * len / 2, ay = cy - std::sin(ang) * len / 2;
    double bx = cx + std::cos(ang) * len / 2, by = cy + std::sin(ang) * len / 2;
    double vx = bx - ax, vy = by - ay, len2 = vx * vx + vy * vy;
    for (int y = 0; y < SH; ++y)
        for (int x = 0; x < SW; ++x) {
            double t = len2 > 0 ? ((x - ax) * vx + (y - ay) * vy) / len2 : 0;
            t = t < 0 ? 0 : (t > 1 ? 1 : t);
            double dx = x - (ax + t * vx), dy = y - (ay + t * vy);
            if (dx * dx + dy * dy <= halfW * halfW) b[y * SW + x] = (unsigned char)FG;
        }
}

static double U(std::mt19937& rng, double a, double b) {
    return std::uniform_real_distribution<double>(a, b)(rng);
}

// 类 0：圆点（近圆椭圆，aniso ~ 1.0-1.5）
static std::vector<unsigned char> genDot(std::mt19937& rng) {
    std::vector<unsigned char> b = newCanvas();
    double cx = 48 + U(rng, -6, 6), cy = 48 + U(rng, -6, 6);
    double rb = U(rng, 4, 9), aspect = U(rng, 1.0, 1.5), ang = U(rng, 0, 3.14159);
    fillEllipse(b, cx, cy, rb * aspect, rb, ang);
    return b;
}

// 类 1：细长纤维（胶囊体，aniso ~ 7-18）
static std::vector<unsigned char> genFiber(std::mt19937& rng) {
    std::vector<unsigned char> b = newCanvas();
    double cx = 48 + U(rng, -6, 6), cy = 48 + U(rng, -6, 6);
    double len = U(rng, 28, 52), halfW = U(rng, 1.5, 2.5), ang = U(rng, 0, 3.14159);
    fillCapsule(b, cx, cy, len, halfW, ang);
    return b;
}

// 类 2：不规则团簇（中心圆盘 + 2~3 个与之重叠的卫星圆盘，面积大、圆度低）
static std::vector<unsigned char> genCluster(std::mt19937& rng) {
    std::vector<unsigned char> b = newCanvas();
    double cx = 48 + U(rng, -4, 4), cy = 48 + U(rng, -4, 4);
    double r0 = U(rng, 8, 12);
    fillEllipse(b, cx, cy, r0, r0, 0);
    int nSat = std::uniform_int_distribution<int>(2, 3)(rng);
    for (int k = 0; k < nSat; ++k) {
        double ri = U(rng, 5, 9), a = U(rng, 0, 6.28318);
        double d = 0.7 * (r0 + ri);          // 与中心盘必然重叠 -> 单连通域
        fillEllipse(b, cx + d * std::cos(a), cy + d * std::sin(a), ri, ri, 0);
    }
    return b;
}

// 边界样本：轻度拉长的"胖胶囊"，aniso ~ 2.5-5.5，落在 dot(<=1.5) 与 fiber(>=7) 的空隙中
static std::vector<unsigned char> genAmbiguous(std::mt19937& rng) {
    std::vector<unsigned char> b = newCanvas();
    double cx = 48 + U(rng, -6, 6), cy = 48 + U(rng, -6, 6);
    double len = U(rng, 10, 22), halfW = U(rng, 2.2, 3.0), ang = U(rng, 0, 3.14159);
    fillCapsule(b, cx, cy, len, halfW, ang);
    return b;
}

static void addGaussianNoise(std::vector<unsigned char>& img, double sigma, unsigned seed) {
    std::mt19937 rng(seed);                  // 固定种子，可复现
    std::normal_distribution<double> n(0.0, sigma);
    for (auto& p : img) {
        int v = (int)(p + n(rng) + 0.5);
        p = (unsigned char)(v < 0 ? 0 : (v > 255 ? 255 : v));
    }
}

// ---------------- 特征提取：阈值 -> blob -> 4 维区域特征 ----------------
// CalRegionFeature 输出矩阵行列方向按维度自动判别（同 blob_analysis）
static double matAt(SciMatrix& m, int nFeat, int f, int b) {
    SciVar v;
    if (m.Rows() == nFeat) m.Select(f, b + 1, &v);
    else                   m.Select(b + 1, f, &v);
    return v.D();
}

static void extractFeatures(SCIMV::SciSvThreshold& th, SCIMV::SciSvBlobAnalysis& ba,
                            SCIMV::SciSvRegionFeature& rf,
                            std::vector<unsigned char>& buf, double f[4]) {
    SciImage img(buf.data(), SW, SH, SW, 1, SCI_IMAGE_8U);
    SciROI roi;
    SciPoint tl(0, 0), br(SW, SH);           // GenRect1 右下角排他，传 (W,H) 覆盖全图
    roi.GenRect1(tl, br);
    SciImage bin;
    SciRegion reg;
    long rc = th.ManualThreshold(img, roi, 0, 120, SCI_THRESHOLD_TYPE_WHITE, 0, &bin, &reg);
    CK("ManualThreshold");

    SciRegion mask;
    SciVarArray minV, maxV, ft, fhF, fhMin, fhMax;
    ft.Append(SciVar((int)SCI_REGION_AREA));
    minV.Append(SciVar(20.0));
    maxV.Append(SciVar((double)SW * SH));
    SciRegionArray blobs;
    SciMatrix feats;
    rc = ba.BlobAnalysis(reg, img, roi, mask, minV, maxV, ft, false,
                         fhF, fhMin, fhMax, false, false, &blobs, &feats);
    CK("BlobAnalysis");
    if (blobs.Length() < 1) { std::printf("no blob in sample\n"); std::exit(1); }

    SciVarArray want;
    const int ids[4] = { SCI_REGION_AREA, SCI_REGION_ANISOMETRY,
                         SCI_REGION_CIRCULARDEGREES, SCI_REGION_COMPACTNESS };
    for (int k = 0; k < 4; ++k) want.Append(SciVar(ids[k]));
    SciMatrix m;
    rc = rf.CalRegionFeature(blobs, want, &m);
    CK("CalRegionFeature");
    int best = 0;                            // 取面积最大的 blob（正常恰为 1 个）
    for (int b = 1; b < blobs.Length(); ++b)
        if (matAt(m, 4, 0, b) > matAt(m, 4, 0, best)) best = b;
    for (int k = 0; k < 4; ++k) f[k] = matAt(m, 4, k, best);
}

// ---------------- 数据集 ----------------
struct Sample {
    int cls;                                 // 0..2；边界样本 = -1
    double f[4];
    std::vector<unsigned char> img;          // classify 阶段为空
};

// 特征空间坐标范围（aniso x circ），两阶段共用同一计算方式
struct Range2 { double x0, x1, y0, y1; };
static Range2 featRange(const std::vector<Sample>& data, const std::vector<Sample>& ambig) {
    Range2 r = { 1e30, -1e30, 1e30, -1e30 };
    auto upd = [&](const Sample& s) {
        if (s.f[1] < r.x0) r.x0 = s.f[1];
        if (s.f[1] > r.x1) r.x1 = s.f[1];
        if (s.f[2] < r.y0) r.y0 = s.f[2];
        if (s.f[2] > r.y1) r.y1 = s.f[2];
    };
    for (const Sample& s : data) upd(s);
    for (const Sample& s : ambig) upd(s);
    double px = 0.05 * (r.x1 - r.x0), py = 0.05 * (r.y1 - r.y0);
    r.x0 -= px; r.x1 += px; r.y0 -= py; r.y1 += py;
    return r;
}

// ---------------- 分类器封装 ----------------
static SciVarArray feaNamesArr() {
    SciVarArray a;
    for (int k = 0; k < 4; ++k) a.Append(SciVar(FEAT[k]));
    return a;
}
static SciVarArray fvArr(const double f[4]) {
    SciVarArray a;
    for (int k = 0; k < 4; ++k) a.Append(SciVar(f[k]));
    return a;
}
static int nameToCls(const char* s) {
    for (int c = 0; c < NC; ++c)
        if (s && std::strcmp(s, CLS[c]) == 0) return c;
    return -1;
}

static void trainKNN(SCIMV::SciSvKNNClassifier& knn, const std::vector<const Sample*>& tr) {
    SciVarArray fn = feaNamesArr();
    long rc = knn.InitializeModel(4, fn);
    CK("KNN InitializeModel");
    for (const Sample* s : tr) {
        SciVarArray fv = fvArr(s->f);
        SciVar cn(CLS[s->cls]);
        rc = knn.AddSample(fv, cn);
        CK("KNN AddSample");
    }
    // treeType 必须 0 (kd-tree)：treeType=1 训练后 Classify 崩溃（实测）
    rc = knn.Train(SCI_KNN_Z_SCORE, SCI_KNN_KDTREE);
    CK("KNN Train");
}
static int predKNN(SCIMV::SciSvKNNClassifier& knn, const double f[4],
                   SciVar* scoreOut = NULL, SciVarArray* cnsOut = NULL,
                   SciVarArray* scsOut = NULL, SciVarArray* simsOut = NULL) {
    SciVarArray fv = fvArr(f);
    SciVar cn, sc;
    SciVarArray cns, scs, sims;              // SDK 可选输出一律传实体，避开 NULL 缺陷
    long rc = knn.Classify(3, SCI_KNN_MAX_COUNT, fv, &cn, &sc, &cns, &scs, &sims);
    CK("KNN Classify");
    if (scoreOut) *scoreOut = sc;
    if (cnsOut) *cnsOut = cns;
    if (scsOut) *scsOut = scs;
    if (simsOut) *simsOut = sims;
    return nameToCls(cn.S());
}

// MLP/SVM 的 InitializeModel 之前必须 LoadModel（文件不存在时返回"已新建空模型"码，可接受）
static void mlpLoadEmpty(SCIMV::SciSvMLPClassifier& mlp, const char* path) {
    SciVar fp(path);
    long rc = mlp.LoadModel(fp);
    if (rc != 0 && rc != 122706018) { std::printf("MLP LoadModel rc=%ld\n", rc); std::exit(1); }
}
static void trainMLP(SCIMV::SciSvMLPClassifier& mlp, const std::vector<const Sample*>& tr,
                     int numHidden, const char* modelPath) {
    mlpLoadEmpty(mlp, modelPath);
    long rc = mlp.InitializeModel(0, 4, numHidden, NC);   // model=0 特征分类
    CK("MLP InitializeModel");
    SciVarArray fn = feaNamesArr(), cnArr;
    for (int c = 0; c < NC; ++c) cnArr.Append(SciVar(CLS[c]));
    rc = mlp.SetNames(fn, cnArr);
    CK("MLP SetNames");
    for (const Sample* s : tr) {
        SciVarArray fv = fvArr(s->f);
        SciVar cn(CLS[s->cls]);
        rc = mlp.AddSample(fv, cn);
        CK("MLP AddSample");
    }
    // maxIter=500, errTol=1e-6, 无正则化, Preprocessing=1(标准化), regularMethod=0
    rc = mlp.Train(500, 1e-6f, 0.0f, 1, 0);
    CK("MLP Train");
}
static int predMLP(SCIMV::SciSvMLPClassifier& mlp, const double f[4],
                   SciVarArray* cnsOut = NULL, SciVarArray* scsOut = NULL) {
    SciVarArray fv = fvArr(f);
    SciVar cn, sc;
    SciVarArray cns, scs;
    long rc = mlp.Classify(fv, &cn, &sc, &cns, &scs);
    CK("MLP Classify");
    if (cnsOut) *cnsOut = cns;
    if (scsOut) *scsOut = scs;
    return nameToCls(cn.S());
}

static void svmLoadEmpty(SCIMV::SciSvSVMClassifier& svm, const char* path) {
    SciVar fp(path);
    long rc = svm.LoadModel(fp);
    if (rc != 0 && rc != 122707001) { std::printf("SVM LoadModel rc=%ld\n", rc); std::exit(1); }
}
static void trainSVM(SCIMV::SciSvSVMClassifier& svm, const std::vector<const Sample*>& tr,
                     const char* modelPath) {
    svmLoadEmpty(svm, modelPath);
    SciVarArray fn = feaNamesArr();
    // NU_SVC + RBF 核，nu=0.01，gamma=1（特征经 min-max 标准化后量纲一致）
    long rc = svm.InitializeModel(fn, 4, SCI_SVM_NU_SVC, 0.01, SCI_SVM_RBF, 1.0, 1.0, 0.0);
    CK("SVM InitializeModel");
    for (const Sample* s : tr) {
        SciVarArray fv = fvArr(s->f);
        SciVar cn(CLS[s->cls]);
        rc = svm.AddSample(fv, cn);
        CK("SVM AddSample");
    }
    rc = svm.Train(1000, 1e-6f, 1);          // min-max 标准化
    CK("SVM Train");
}
static int predSVM(SCIMV::SciSvSVMClassifier& svm, const double f[4],
                   SciVarArray* cnsOut = NULL) {
    SciVarArray fv = fvArr(f);
    SciVar cn;
    SciVarArray cns;
    long rc = svm.Classify(fv, &cn, &cns);
    CK("SVM Classify");
    if (cnsOut) *cnsOut = cns;
    return nameToCls(cn.S());
}

// ---------------- 评估：混淆矩阵 ----------------
static double evalConfusion(const char* name, std::function<int(const double*)> pred,
                            const std::vector<const Sample*>& test) {
    int cm[NC][NC] = {};
    for (const Sample* s : test) {
        int p = pred(s->f);
        if (p < 0) { std::printf("%s: unknown class name returned\n", name); std::exit(1); }
        cm[s->cls][p]++;
    }
    std::printf("--- %s confusion matrix (rows=true, cols=pred) ---\n", name);
    std::printf("            %8s %8s %8s   per-class acc\n", CLS[0], CLS[1], CLS[2]);
    int correct = 0, total = 0;
    for (int t = 0; t < NC; ++t) {
        int rowSum = 0;
        for (int p = 0; p < NC; ++p) rowSum += cm[t][p];
        std::printf("true %-7s %8d %8d %8d   %5.1f%%\n", CLS[t],
                    cm[t][0], cm[t][1], cm[t][2],
                    rowSum ? 100.0 * cm[t][t] / rowSum : 0.0);
        correct += cm[t][t];
        total += rowSum;
    }
    double acc = 100.0 * correct / total;
    std::printf("overall: %d/%d = %.1f%%\n\n", correct, total, acc);
    return acc;
}

// ---------------- 图像输出 ----------------
static void savePng(std::vector<unsigned char>& buf, int w, int h, const char* name) {
    SciImage img(buf.data(), w, h, w, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\classical_classifiers\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

// 标记绘制（灰度散点图用）：type 0=实心圆盘(dot) 1=十字(fiber) 2=空心方框(cluster) 3=实心菱形(ambiguous)
static void drawMarker(std::vector<unsigned char>& buf, int W, int H, int x, int y,
                       int type, unsigned char g) {
    auto set = [&](int px, int py) {
        if (px >= 0 && px < W && py >= 0 && py < H) buf[py * W + px] = g;
    };
    if (type == 0) {
        for (int dy = -3; dy <= 3; ++dy)
            for (int dx = -3; dx <= 3; ++dx)
                if (dx * dx + dy * dy <= 9) set(x + dx, y + dy);
    } else if (type == 1) {
        for (int d = -4; d <= 4; ++d) { set(x + d, y); set(x, y + d); set(x + d, y + 1); set(x + 1, y + d); }
    } else if (type == 2) {
        for (int d = -4; d <= 4; ++d) {
            set(x + d, y - 4); set(x + d, y + 4); set(x - 4, y + d); set(x + 4, y + d);
            set(x + d, y - 3); set(x + d, y + 3); set(x - 3, y + d); set(x + 3, y + d);
        }
    } else {
        for (int dy = -4; dy <= 4; ++dy)
            for (int dx = -4; dx <= 4; ++dx)
                if (std::abs(dx) + std::abs(dy) <= 4) set(x + dx, y + dy);
    }
}

// ================ 阶段 1：数据集生成 + 特征提取 + 数据图 ================
static int runExtract() {
    SCIMV::SciSvThreshold th;
    SCIMV::SciSvBlobAnalysis ba;
    SCIMV::SciSvRegionFeature rf;

    // ---- 生成数据集：3 类 x 60 样本 + 10 个边界样本 ----
    std::vector<Sample> data;
    for (int c = 0; c < NC; ++c) {
        std::mt19937 rng(100 + c);           // 每类独立固定种子
        for (int i = 0; i < N_PER; ++i) {
            Sample s;
            s.cls = c;
            s.img = (c == 0) ? genDot(rng) : (c == 1) ? genFiber(rng) : genCluster(rng);
            addGaussianNoise(s.img, 5.0, 50000u + c * 1000u + i);
            extractFeatures(th, ba, rf, s.img, s.f);
            data.push_back(s);
        }
    }
    std::vector<Sample> ambig;
    {
        std::mt19937 rng(777);
        for (int i = 0; i < N_AMBIG; ++i) {
            Sample s;
            s.cls = -1;
            s.img = genAmbiguous(rng);
            addGaussianNoise(s.img, 5.0, 60000u + i);
            extractFeatures(th, ba, rf, s.img, s.f);
            ambig.push_back(s);
        }
    }

    // ---- 数据集统计 ----
    std::printf("== dataset ==\n");
    std::printf("3 classes x %d samples (train %d / test %d per class), 4-D features: area/aniso/circ/comp\n",
                N_PER, N_TRAIN, N_TEST);
    std::printf("class    feature      mean      std       min       max\n");
    for (int c = 0; c < NC; ++c)
        for (int k = 0; k < 4; ++k) {
            double mn = 1e30, mx = -1e30, sum = 0, sum2 = 0;
            for (int i = 0; i < N_PER; ++i) {
                double v = data[c * N_PER + i].f[k];
                sum += v; sum2 += v * v;
                if (v < mn) mn = v;
                if (v > mx) mx = v;
            }
            double mean = sum / N_PER;
            double sd = std::sqrt(sum2 / N_PER - mean * mean);
            std::printf("%-8s %-8s %9.2f %9.2f %9.2f %9.2f\n", CLS[c], FEAT[k], mean, sd, mn, mx);
        }
    std::printf("ambiguous x%d: fat capsules, aniso between dot(<=1.5) and fiber(>=7)\n\n", N_AMBIG);

    // ---- 样本拼图：4 行（dot/fiber/cluster/ambiguous）x 10 列 ----
    {
        std::vector<unsigned char> mont(SW * 10 * SH * 4, 255);
        for (int r = 0; r < 4; ++r)
            for (int col = 0; col < 10; ++col) {
                const std::vector<unsigned char>& src =
                    (r < NC) ? data[r * N_PER + col].img : ambig[col].img;
                for (int y = 0; y < SH; ++y)
                    for (int x = 0; x < SW; ++x)
                        mont[(r * SH + y) * (SW * 10) + col * SW + x] = src[y * SW + x];
            }
        savePng(mont, SW * 10, SH * 4, "samples");
    }

    // ---- 特征空间散点图：aniso(x) vs circ(y) ----
    Range2 r = featRange(data, ambig);
    const int FW = 480, FH = 360, MX0 = 50, MX1 = 465, MY0 = 15, MY1 = 320;
    auto mapX = [&](double v) { return MX0 + (int)((v - r.x0) / (r.x1 - r.x0) * (MX1 - MX0) + 0.5); };
    auto mapY = [&](double v) { return MY1 - (int)((v - r.y0) / (r.y1 - r.y0) * (MY1 - MY0) + 0.5); };
    {
        std::vector<unsigned char> fig(FW * FH, 255);
        for (int x = MX0; x <= MX1; ++x) fig[MY1 * FW + x] = 0;          // x 轴
        for (int y = MY0; y <= MY1; ++y) fig[y * FW + MX0] = 0;          // y 轴
        for (const Sample& s : data)
            drawMarker(fig, FW, FH, mapX(s.f[1]), mapY(s.f[2]), s.cls, 0);
        for (const Sample& s : ambig)
            drawMarker(fig, FW, FH, mapX(s.f[1]), mapY(s.f[2]), 3, 110);
        savePng(fig, FW, FH, "feature_space");
    }
    std::printf("feature_space.png: x=aniso [%.2f,%.2f], y=circ [%.2f,%.2f]\n",
                r.x0, r.x1, r.y0, r.y1);
    std::printf("markers: dot=filled disk, fiber=cross, cluster=open square, ambiguous=gray diamond\n");

    // ---- 特征写入 CSV，供 classify 阶段（独立进程）使用 ----
    std::FILE* fp = std::fopen(CSV_PATH, "w");
    if (!fp) { std::printf("cannot write %s\n", CSV_PATH); return 1; }
    for (const Sample& s : data)
        std::fprintf(fp, "%d %.10g %.10g %.10g %.10g\n", s.cls, s.f[0], s.f[1], s.f[2], s.f[3]);
    for (const Sample& s : ambig)
        std::fprintf(fp, "%d %.10g %.10g %.10g %.10g\n", s.cls, s.f[0], s.f[1], s.f[2], s.f[3]);
    std::fclose(fp);
    std::printf("features written to %s\n\nEXTRACT PHASE OK\n", CSV_PATH);
    return 0;
}

// ================ 阶段 2：训练 / 评估 / 边界行为 / 决策区域 ================
static const int GRID = 72;                  // 决策区域网格分辨率

// 单个分类器块的全部产出（块结束后才允许碰下一个分类器，见文件头缺陷 2）
struct ClsResult {
    double accFull, accSmall, accTiny;
    char ambig[N_AMBIG][240];                // 每个边界样本的判定 + 置信度描述
    std::vector<unsigned char> grid;         // GRID*GRID 预测类别（用全量模型）
};

static int runClassify() {
    // ---- 读取特征 ----
    std::vector<Sample> data, ambig;
    {
        std::FILE* fp = std::fopen(CSV_PATH, "r");
        if (!fp) { std::printf("cannot read %s (run 'demo.exe extract' first)\n", CSV_PATH); return 1; }
        int cls;
        double f0, f1, f2, f3;
        while (std::fscanf(fp, "%d %lf %lf %lf %lf", &cls, &f0, &f1, &f2, &f3) == 5) {
            Sample s;
            s.cls = cls; s.f[0] = f0; s.f[1] = f1; s.f[2] = f2; s.f[3] = f3;
            (cls < 0 ? ambig : data).push_back(s);
        }
        std::fclose(fp);
    }
    if ((int)data.size() != NC * N_PER || (int)ambig.size() != N_AMBIG) {
        std::printf("bad csv: %d + %d samples\n", (int)data.size(), (int)ambig.size());
        return 1;
    }

    std::vector<const Sample*> train, test, train5, train2;
    for (int c = 0; c < NC; ++c)
        for (int i = 0; i < N_PER; ++i) {
            const Sample* s = &data[c * N_PER + i];
            if (i < N_TRAIN) train.push_back(s); else test.push_back(s);
            if (i < 5) train5.push_back(s);
            if (i < 2) train2.push_back(s);
        }

    Range2 r = featRange(data, ambig);
    double areaFix = 0, compFix = 0;
    for (const Sample* s : train) { areaFix += s->f[0]; compFix += s->f[3]; }
    areaFix /= train.size(); compFix /= train.size();
    auto gridVec = [&](int gx, int gy, double f[4]) {
        f[0] = areaFix;
        f[1] = r.x0 + (gx + 0.5) / GRID * (r.x1 - r.x0);
        f[2] = r.y1 - (gy + 0.5) / GRID * (r.y1 - r.y0);
        f[3] = compFix;
    };

    ClsResult res[3];                        // 0=KNN 1=MLP 2=SVM
    for (int p = 0; p < 3; ++p) res[p].grid.assign(GRID * GRID, 0);

    // ---- KNN 块 ----
    // 两个 KNN 模型先后训练完再做任何 Classify：实测 ~100 次 Classify 之后
    // 同进程内的下一次 KNN Train 会崩溃或悄悄产出坏模型（缺陷 6）
    std::printf("== KNN block ==\n");
    {
        SCIMV::SciSvKNNClassifier knn, knn5, knn2;
        trainKNN(knn, train);
        trainKNN(knn5, train5);
        trainKNN(knn2, train2);
        std::printf("KNN: %d samples, z-score normalization, kd-tree; Classify with K=3, majority vote\n",
                    (int)train.size());
        res[0].accFull = evalConfusion("KNN (k=3, 120 samples)",
                                       [&](const double* f) { return predKNN(knn, f); }, test);
        res[0].accSmall = evalConfusion("KNN (k=3, 15 samples)",
                                        [&](const double* f) { return predKNN(knn5, f); }, test);
        res[0].accTiny = evalConfusion("KNN (k=3, 6 samples)",
                                       [&](const double* f) { return predKNN(knn2, f); }, test);
        for (int i = 0; i < N_AMBIG; ++i) {
            SciVar kScore;
            SciVarArray kCns, kScs, kSims;
            int pk = predKNN(knn, ambig[i].f, &kScore, &kCns, &kScs, &kSims);
            int n = std::snprintf(res[0].ambig[i], sizeof(res[0].ambig[i]),
                                  "KNN -> %-7s score=%.3f  neighbors:", CLS[pk], kScore.D());
            for (int j = 0; j < kCns.Length() && n < (int)sizeof(res[0].ambig[i]); ++j)
                n += std::snprintf(res[0].ambig[i] + n, sizeof(res[0].ambig[i]) - n,
                                   " %s(score=%.3f,sim=%.3f)", kCns[j].S(),
                                   j < kScs.Length() ? kScs[j].D() : -1.0,
                                   j < kSims.Length() ? kSims[j].D() : -1.0);
        }
        for (int gy = 0; gy < GRID; ++gy)
            for (int gx = 0; gx < GRID; ++gx) {
                double f[4];
                gridVec(gx, gy, f);
                res[0].grid[gy * GRID + gx] = (unsigned char)predKNN(knn, f);
            }
    }

    // ---- MLP 块 ----
    std::printf("== MLP block ==\n");
    {
        SCIMV::SciSvMLPClassifier mlp, mlp5, mlp2;
        trainMLP(mlp, train, 6, "out\\ch29_full.mlp");
        trainMLP(mlp5, train5, 6, "out\\ch29_small.mlp");
        trainMLP(mlp2, train2, 6, "out\\ch29_tiny.mlp");
        std::printf("MLP: 4-6-3 (input-hidden-output), maxIter=500, errTol=1e-6, std-normalization, no regularization\n");
        res[1].accFull = evalConfusion("MLP (4-6-3, 120 samples)",
                                       [&](const double* f) { return predMLP(mlp, f); }, test);
        res[1].accSmall = evalConfusion("MLP (4-6-3, 15 samples)",
                                        [&](const double* f) { return predMLP(mlp5, f); }, test);
        res[1].accTiny = evalConfusion("MLP (4-6-3, 6 samples)",
                                       [&](const double* f) { return predMLP(mlp2, f); }, test);
        for (int i = 0; i < N_AMBIG; ++i) {
            SciVarArray mCns, mScs;
            int pm = predMLP(mlp, ambig[i].f, &mCns, &mScs);
            int n = std::snprintf(res[1].ambig[i], sizeof(res[1].ambig[i]),
                                  "MLP -> %-7s soft scores:", CLS[pm]);
            for (int j = 0; j < mCns.Length() && n < (int)sizeof(res[1].ambig[i]); ++j)
                n += std::snprintf(res[1].ambig[i] + n, sizeof(res[1].ambig[i]) - n,
                                   " %s=%.3f", mCns[j].S(), j < mScs.Length() ? mScs[j].D() : -1.0);
        }
        for (int gy = 0; gy < GRID; ++gy)
            for (int gx = 0; gx < GRID; ++gx) {
                double f[4];
                gridVec(gx, gy, f);
                res[1].grid[gy * GRID + gx] = (unsigned char)predMLP(mlp, f);
            }
    }

    // ---- SVM 块 ----
    std::printf("== SVM block ==\n");
    {
        SCIMV::SciSvSVMClassifier svm, svm5, svm2;
        trainSVM(svm, train, "out\\ch29_full.svm");
        trainSVM(svm5, train5, "out\\ch29_small.svm");
        trainSVM(svm2, train2, "out\\ch29_tiny.svm");
        double nu = 0, gamma = 0, deg = 0, c0 = 0;
        long rc = svm.GetParams(&nu, &gamma, &deg, &c0);
        CK("SVM GetParams");
        std::printf("SVM: NU_SVC, RBF kernel(gamma=1 as configured), min-max normalization; "
                    "GetParams: nu=%.4f gamma=%.4f (gamma reported 0 -- SDK quirk)\n", nu, gamma);
        res[2].accFull = evalConfusion("SVM (RBF, 120 samples)",
                                       [&](const double* f) { return predSVM(svm, f); }, test);
        res[2].accSmall = evalConfusion("SVM (RBF, 15 samples)",
                                        [&](const double* f) { return predSVM(svm5, f); }, test);
        res[2].accTiny = evalConfusion("SVM (RBF, 6 samples)",
                                       [&](const double* f) { return predSVM(svm2, f); }, test);
        for (int i = 0; i < N_AMBIG; ++i) {
            int ps = predSVM(svm, ambig[i].f);
            std::snprintf(res[2].ambig[i], sizeof(res[2].ambig[i]),
                          "SVM -> %-7s (no score/margin exposed by SDK Classify)", CLS[ps]);
        }
        for (int gy = 0; gy < GRID; ++gy)
            for (int gx = 0; gx < GRID; ++gx) {
                double f[4];
                gridVec(gx, gy, f);
                res[2].grid[gy * GRID + gx] = (unsigned char)predSVM(svm, f);
            }
    }

    // ---- 边界样本对照表 ----
    std::printf("== ambiguous samples (between dot and fiber) ==\n");
    std::printf("'confidence' per classifier: KNN=neighbor votes+similarity, MLP=soft scores, SVM=hard label only\n");
    for (int i = 0; i < N_AMBIG; ++i) {
        const double* f = ambig[i].f;
        std::printf("#%d  area=%.0f aniso=%.2f circ=%.2f comp=%.2f\n", i, f[0], f[1], f[2], f[3]);
        for (int p = 0; p < 3; ++p) std::printf("    %s\n", res[p].ambig[i]);
    }
    std::printf("\n");

    // ---- 汇总表 ----
    std::printf("==== summary: overall test accuracy ====\n");
    std::printf("classifier   train=120(40/cls)  train=15(5/cls)  train=6(2/cls)\n");
    const char* names[3] = { "KNN  (k=3)  ", "MLP (4-6-3) ", "SVM  (RBF)  " };
    for (int p = 0; p < 3; ++p)
        std::printf("%s        %5.1f%%           %5.1f%%          %5.1f%%\n", names[p],
                    res[p].accFull, res[p].accSmall, res[p].accTiny);
    std::printf("\n");

    // ---- 决策区域图（SaveImage 放最后，所有分类器调用此前已全部完成） ----
    {
        const int G = GRID, SC = 3, GAP = 8;
        const int PW = G * SC, totW = PW * 3 + GAP * 2, totH = G * SC;
        std::vector<unsigned char> fig(totW * totH, 255);
        const unsigned char tone[NC] = { 230, 160, 90 };  // dot/fiber/cluster 三阶灰
        for (int p = 0; p < 3; ++p) {
            int xoff = p * (PW + GAP);
            for (int gy = 0; gy < G; ++gy)
                for (int gx = 0; gx < G; ++gx) {
                    unsigned char t = tone[res[p].grid[gy * G + gx]];
                    for (int dy = 0; dy < SC; ++dy)
                        for (int dx = 0; dx < SC; ++dx)
                            fig[(gy * SC + dy) * totW + xoff + gx * SC + dx] = t;
                }
            // 叠加训练样本点：dot=白块, fiber=黑块, cluster=白色空心框
            for (const Sample* s : train) {
                int px = xoff + (int)((s->f[1] - r.x0) / (r.x1 - r.x0) * (PW - 1) + 0.5);
                int py = (int)((r.y1 - s->f[2]) / (r.y1 - r.y0) * (totH - 1) + 0.5);
                auto set = [&](int x, int y, unsigned char g) {
                    if (x >= xoff && x < xoff + PW && y >= 0 && y < totH) fig[y * totW + x] = g;
                };
                if (s->cls == 0) {
                    for (int dy = -1; dy <= 1; ++dy) for (int dx = -1; dx <= 1; ++dx) set(px + dx, py + dy, 255);
                } else if (s->cls == 1) {
                    for (int dy = -1; dy <= 1; ++dy) for (int dx = -1; dx <= 1; ++dx) set(px + dx, py + dy, 0);
                } else {
                    for (int d = -2; d <= 2; ++d) {
                        set(px + d, py - 2, 255); set(px + d, py + 2, 255);
                        set(px - 2, py + d, 255); set(px + 2, py + d, 255);
                    }
                }
            }
        }
        savePng(fig, totW, totH, "decision_regions");
    }
    std::printf("decision_regions.png: panels = KNN | MLP | SVM over aniso x circ grid,\n");
    std::printf("  area fixed at %.1f, comp fixed at %.2f (train means); tones: dot=230 fiber=160 cluster=90\n",
                areaFix, compFix);
    std::printf("  overlaid train points: dot=white block, fiber=black block, cluster=white open square\n");

    std::printf("\nCH29 EXAMPLE OK\n");
    return 0;
}

// ================ 阶段 3：真实样图特征提取（异物分选演示） ================
// 真实样图 sample\particles.jpg = 奥普特 Smart3 深度学习示例方案"图像分类图片/001.jpg"：
// 一支半透明软管上散落多颗暗色异物（圆点、细长碎屑、块状碎屑团）。本阶段只做一件事——
// 在真实图上分割异物、提取与合成实验完全相同的 4 维区域特征，证明合成的"圆点/纤维/团簇"
// 特征模型确有真实工业对应物。分类器训练仍用合成集（真实异物无标注、数量过少、缺受控
// 边界样本，无法支撑 40/20 切分与置信度对照实验，见正文）。
//
// 本阶段调用 ManualThreshold，与 KNN Train 不能同进程（缺陷 1）——故独立成第三个进程相位，
// 全程不触碰任何分类器。

// 3x5 点阵数字，用于在分割图上标注异物序号
static const unsigned char DIG[10][5] = {
    {0x7,0x5,0x5,0x5,0x7},{0x2,0x6,0x2,0x2,0x7},{0x7,0x1,0x7,0x4,0x7},{0x7,0x1,0x7,0x1,0x7},
    {0x5,0x5,0x7,0x1,0x1},{0x7,0x4,0x7,0x1,0x7},{0x7,0x4,0x7,0x5,0x7},{0x7,0x1,0x1,0x1,0x1},
    {0x7,0x5,0x7,0x5,0x7},{0x7,0x5,0x7,0x1,0x7}
};
static void drawDigit(std::vector<unsigned char>& buf, int W, int H, int x, int y, int d, unsigned char g) {
    if (d < 0 || d > 9) return;
    for (int r = 0; r < 5; ++r)
        for (int c = 0; c < 3; ++c)
            if (DIG[d][r] & (1 << (2 - c))) {
                int px = x + c, py = y + r;
                if (px >= 0 && px < W && py >= 0 && py < H) buf[py * W + px] = g;
            }
}

static int runRealFeat() {
    SCIMV::SciSvThreshold th;
    SCIMV::SciSvBlobAnalysis ba;
    SCIMV::SciSvRegionFeature rf;

    SciImage src;
    if (!src.ReadImage("sample\\particles.jpg")) {
        std::printf("cannot read sample\\particles.jpg\n"); return 1;
    }
    int W = src.Width(), H = src.Height(), step = src.Step(), ch = src.Channels();
    unsigned char* sp = src.ImageData();
    if (!sp || W <= 0 || H <= 0) { std::printf("bad image %dx%d\n", W, H); return 1; }
    std::vector<unsigned char> full((size_t)W * H);
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x)
            full[(size_t)y * W + x] = (ch == 1) ? sp[(size_t)y * step + x]
                                                : sp[(size_t)y * step + x * ch];
    std::printf("== real sample ==\nsample\\particles.jpg  %dx%d ch=%d (Smart3 deep-learning demo 001)\n", W, H, ch);

    // 异物聚集区 ROI（避开管体底部的印刷文字 / 钢印 / 条码）
    const int RX0 = 530, RY0 = 140, RX1 = 930, RY1 = 372;
    const int RW = RX1 - RX0, RH = RY1 - RY0;
    SciImage img(full.data(), W, H, W, 1, SCI_IMAGE_8U);
    SciROI roi;
    SciPoint tl(RX0, RY0), br(RX1, RY1);
    roi.GenRect1(tl, br);

    // 暗目标分割：管体亮（~150+），异物近黑（<100）
    SciImage bin;
    SciRegion reg;
    long rc = th.ManualThreshold(img, roi, 0, 100, SCI_THRESHOLD_TYPE_WHITE, 0, &bin, &reg);
    CK("ManualThreshold(real)");

    // 面积过滤：保留 [80, 8000]，剔除印刷网点与零碎噪声
    SciRegion mask;
    SciVarArray minV, maxV, ft, fhF, fhMin, fhMax;
    ft.Append(SciVar((int)SCI_REGION_AREA));
    minV.Append(SciVar(80.0));
    maxV.Append(SciVar(8000.0));
    SciRegionArray blobs;
    SciMatrix feats;
    rc = ba.BlobAnalysis(reg, img, roi, mask, minV, maxV, ft, false,
                         fhF, fhMin, fhMax, false, false, &blobs, &feats);
    CK("BlobAnalysis(real)");
    int nb = blobs.Length();
    std::printf("ROI [%d,%d]-[%d,%d]; threshold<=100; %d foreign-matter blobs (area in [80,8000])\n\n",
                RX0, RY0, RX1, RY1, nb);
    if (nb < 1) { std::printf("no particle segmented\n"); return 1; }

    // 区域特征：area/aniso/circ/comp + 外接正矩形角点（用于画框）
    const int NF = 8;
    SciVarArray want;
    const int ids[NF] = { SCI_REGION_AREA, SCI_REGION_ANISOMETRY,
                          SCI_REGION_CIRCULARDEGREES, SCI_REGION_COMPACTNESS,
                          SCI_REGION_RECT1_UPPER_LEFT_CORNER_X, SCI_REGION_RECT1_UPPER_LEFT_CORNER_Y,
                          SCI_REGION_RECT1_LOWER_RIGHT_CORNER_X, SCI_REGION_RECT1_LOWER_RIGHT_CORNER_Y };
    for (int k = 0; k < NF; ++k) want.Append(SciVar(ids[k]));
    SciMatrix m;
    rc = rf.CalRegionFeature(blobs, want, &m);
    CK("CalRegionFeature(real)");

    struct P { double area, aniso, circ, comp; int ulx, uly, lrx, lry, cx; };
    std::vector<P> ps(nb);
    for (int b = 0; b < nb; ++b) {
        P& q = ps[b];
        q.area = matAt(m, NF, 0, b); q.aniso = matAt(m, NF, 1, b);
        q.circ = matAt(m, NF, 2, b); q.comp = matAt(m, NF, 3, b);
        q.ulx = (int)(matAt(m, NF, 4, b) + 0.5); q.uly = (int)(matAt(m, NF, 5, b) + 0.5);
        q.lrx = (int)(matAt(m, NF, 6, b) + 0.5); q.lry = (int)(matAt(m, NF, 7, b) + 0.5);
        q.cx = (q.ulx + q.lrx) / 2;
    }
    // 从左到右编号 P1..Pn（与正文表一致）
    std::vector<int> ord(nb);
    for (int i = 0; i < nb; ++i) ord[i] = i;
    std::sort(ord.begin(), ord.end(), [&](int a, int b) { return ps[a].cx < ps[b].cx; });

    std::printf("idx   area   aniso   circ   comp   resembles\n");
    for (int i = 0; i < nb; ++i) {
        const P& q = ps[ord[i]];
        // 形态归类仅为观察性描述（真实异物无标注，非训练真值）
        const char* like = (q.aniso >= 2.5) ? "fiber-like (elongated sliver)"
                         : (q.area >= 600.0 && q.circ < 0.6) ? "cluster-like (irregular chip)"
                         : "dot-like (compact blob)";
        std::printf("P%-2d %6.0f %6.2f %6.3f %6.3f   %s\n",
                    i + 1, q.area, q.aniso, q.circ, q.comp, like);
    }
    std::printf("\nfeatures identical to the synthetic pipeline (area/aniso/circ/comp);\n"
                "real foreign matter populates the same dot/fiber/cluster morphology space.\n");

    // ---- 输出图：左=灰度 ROI；右=灰度 ROI + 分割框 + 序号 ----
    const int GAP = 10;
    const int totW = RW * 2 + GAP, totH = RH;
    std::vector<unsigned char> fig((size_t)totW * totH, 255);
    for (int y = 0; y < RH; ++y)
        for (int x = 0; x < RW; ++x) {
            unsigned char g = full[(size_t)(RY0 + y) * W + (RX0 + x)];
            fig[(size_t)y * totW + x] = g;                       // 左面板
            fig[(size_t)y * totW + (RW + GAP) + x] = g;          // 右面板（底图）
        }
    int xoff = RW + GAP;
    auto setR = [&](int x, int y, unsigned char g) {
        if (x >= 0 && x < RW && y >= 0 && y < RH) fig[(size_t)y * totW + xoff + x] = g;
    };
    for (int i = 0; i < nb; ++i) {
        const P& q = ps[ord[i]];
        int x0 = q.ulx - RX0, y0 = q.uly - RY0, x1 = q.lrx - RX0, y1 = q.lry - RY0;
        for (int x = x0 - 1; x <= x1 + 1; ++x) { setR(x, y0 - 1, 255); setR(x, y1 + 1, 255); setR(x, y0 - 2, 0); setR(x, y1 + 2, 0); }
        for (int y = y0 - 1; y <= y1 + 1; ++y) { setR(x0 - 1, y, 255); setR(x1 + 1, y, 255); setR(x0 - 2, y, 0); setR(x1 + 2, y, 0); }
        // 序号标在框左上方（白底黑字两遍提升对比）
        int lx = x0 - 1, ly = y0 - 8;
        for (int dy = -1; dy <= 5; ++dy) for (int dx = -1; dx <= 3; ++dx) setR(lx + dx, ly + dy, 255);
        drawDigit(fig, totW, totH, xoff + lx, ly, i + 1, 0);
    }
    savePng(fig, totW, totH, "real_particles");
    std::printf("real_particles.png: left = grayscale tube ROI, right = %d segmented particles (boxes P1..P%d left-to-right)\n",
                nb, nb);
    std::printf("\nCH29 REALFEAT OK\n");
    return 0;
}

int main(int argc, char** argv) {
    std::setvbuf(stdout, NULL, _IONBF, 0);   // 无缓冲：SDK 崩溃时仍能看到已打印内容
    const char* phase = argc > 1 ? argv[1] : "";
    if (std::strcmp(phase, "extract") == 0) return runExtract();
    if (std::strcmp(phase, "classify") == 0) return runClassify();
    if (std::strcmp(phase, "realfeat") == 0) return runRealFeat();
    std::printf("usage: demo.exe extract|classify|realfeat\n");
    return 1;
}
