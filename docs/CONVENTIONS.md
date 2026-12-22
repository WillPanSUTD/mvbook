# 章节写作与工程约定（Phase 2+ 必读）

样板章：`zh/spatial_filtering.qmd`（第 6 章）、`zh/geometric_primitives.qmd`（第 14 章）及其 `en/` 镜像。新章节遵循以下约定：

## 章节结构
1. 章首无标题导语（1-2 段，给出工业动机 + 引导图）
2. 原理小节若干（直觉先行，再数学；公式 `$$` 独立成行）
3. 实验小节（结果必须来自 `code/<章名>/` 真实运行，禁止编造数字）
4. `## SciVision 实现`（嵌入与工程一致的代码片段，逐参数解释）
5. `.industry-case` callout 1-2 个（150-250 字）
6. `## 小结`（4-5 条要点 + 延伸阅读引用）

## 标记约定
- 章锚 `{#sec-<文件名>}`，小节锚 `{#sec-<缩写>-<主题>}`；图锚 `#fig-<缩写>-<名>`，子图引用 `@fig-xxx-a`
- margin note `::: {.column-margin}` 每章 ≥2 处
- 工业案例：`::: {.industry-case}` + `[工业案例：标题]{.case-title}`（en 版 `[Industry Case: Title]{.case-title}`）
- 术语首现标英文；核尺寸等"尺寸"符号大写（$K$），求和/运行下标小写（$k,l$）
- 图片路径：`figures/<章名>/x.png`（项目内相对路径，构建脚本负责同步）
- 引用进 `references/all.bib`（会议论文用 @inproceedings + booktitle）

## 双语规则
- 中文先行；en 文件名、全部 `{#sec-*}`/`{#fig-*}` 锚、图路径、公式与 zh 逐一相同
- en 中不得残留 CJK 字符（用 `Select-String -Pattern '[一-鿿]'` 自查）

## C++ 示例工程
- 目录 `code/<章名>/{main.cpp, build.ps1}`，复用 `code/common/sci_env.ps1`
- PS1 文件必须 UTF-8 带 BOM；main.cpp 用 /utf-8 编译可含中文注释
- SciROI 用 Gen* 方法（GenRect1/GenCircle/GenTorus...），非 const 引用参数需具名变量
- 所有 SDK 返回码与 SaveImage 返回值必须检查
- 固定随机种子保证可复现；重跑后 PNG 字节级差异属 SDK 编码噪声，`git restore figures` 即可
- 已知 SDK 缺陷：FitLine fitMethod=1（Huber）的 dstRMSE 输出 NaN——自算内点 RMSE
- `GenRect1` 右下角为**排他**端点：全图 ROI 应传 (W,H)；传 (W-1,H-1) 会留下 W+H-1 个未处理像素。部分 API 也接受默认构造的 UNDEF ROI 表示整图
- 此前观察到的"多个 SciSv 算法（阈值/形态学/阴影补正等）不处理最外 1px 行列"**均源于上一条的 GenRect1 排他端点语义**（误传 (W-1,H-1)）：改传 (W,H) 后该现象在形态学与阴影补正中均消失，SDK 实际处理完整图像——不是 SDK 缺陷
- SDK 头文件为 GBK 编码，cl /utf-8 下产生 C4828 警告，可 `#pragma warning(disable:4828)` 抑制
- SciSvEdgeEnhance::EnhanceEdges 实为边缘图生成器（输出二值边缘）；SciSvHDR 三个 API（FusedPicture/Compose/ToneMapping）均有缺陷（压暗/裁剪/崩溃）——锐化用手写 unsharp mask、HDR 用手写曝光融合
- SciSvHistogram::CaculateHist 的 stdValue 是 bin 计数的 std 而非灰度 std——灰度统计需自算
- SciSvRotationShift 无插值模式参数（实测为双线性）；插值对比需手写 NN/双线性；SciSvSampling 提供 6 种插值模式
- IFFT 输出 8U 时被 min-max 归一化——需请求 SCI_IMAGE_32F 自行钳位；ApplyFFTGeneric 的幅度图为线性归一化（近黑），日志谱自行计算
- SciSvFeatureMatch/SciSvColorMatch 的 Create*Model 的 mask **必须传默认构造的 UNDEF ROI**：传 GenRect1 全图矩形会报"特征点不足"(122406005)或导致后续匹配失败(122407002)。FindFeatureImageModel 即使 matchCount>1 也只返回 1 个实例（多实例需找到→抹除→再找）；matcherThreshold 需降至 10 左右（旋转实例实测）。GetFeatureImagePoints 则相反，需要矩形 ROI（UNDEF 报 122406101）。FindColorImageModel 的 angleExtent=0 会间歇性报 122407002，用 ≥10
- SciSvFilter::Gaussian 无论 ROI 如何都会损坏输出最右 1-2 列（核 3 → 末 2 列置零）——右缘需复制相邻列修补
- SciSvOCV **不是**轮廓匹配（是 OCV 字符缺陷校验）；轮廓匹配与尺度轮廓匹配统一由 SciSvScaleShapeMatch 承担（scaleExtent=0 即纯轮廓匹配）。其 Create 需 preGeneration=1，mask 同样必须 UNDEF；Find 的 subpixel=1 **崩溃**(0xC0000005)、subpixel=2 漂移——用 subpixel=0；coarseScore 须 ≤ minScore。**软边缘真实照片**（如有自然光照渐变的灰度照、经盒式降采样的图）梯度低于对比阈值时，`pyramidLevel=-1`（自动）会回 122411002「匹配失败」——即使在模型自身图上也失败；改 **全分辨率 + `pyramidLevel=2`** 即可（高对比剪影图不受影响，自动金字塔正常）
- EllipseLocator 的可选输出 dstEffectPtArr/dstRejectPtArr 传 NULL 会 rc=120001015——四个输出参数都要传实体
- FitLine 对严格竖直点集返回 x=0 垃圾线——竖直边先交换 x/y 拟合再换回
- SciAxisTransform::Generate2DAlignMatrix 的角度为视觉逆时针（= y 向下像素坐标 atan2 的负值）——直接传 atan2 结果会偏百像素量级
- SciSvCaliper：手册 7.1 的旧 API 被 #if 0 屏蔽；现行 Caliper() 仅 polarity=2 能找到边（语义=沿搜索方向暗→亮，与注释相反）；边缘对模式不输出宽度、mode=1 微分卡尺恒失败——用两次单边调用求宽；其拟合线恒竖直（angle=90）
- FitLine 的 dstPtPositionArr 不是到返回直线的带符号垂距（直线度需自算 devToLine）
- MeasureColor colorSpace=0 返回 R,G,B 序（与存储 BGR 相反）；HSV 色相为 deg×256/360（红色环绕到 256.0）
- PitchMeasurer 的 edgePos 数组每条边输出 2 个端点（带上下端，交错排列）；pitchArr 为 N-1 项
- ContrastContour 仅 outputMode=0 的标量输出可靠（mode=3 的 maxOff/results 为垃圾）；avgPointsOffset 不可靠需自算；allPointsOffset 各模式均完整；配准参考点应来自外部定位（用各自重心会把缺陷引起的重心漂移烘进偏差）
- SampleContour 的 method 0/3 是上采样，method=1 才是目标点数降采样
- VariationModel：CompareModel 的 minLength 必须 ≥1（0 报 120001014）、四个输出都必须非 NULL（NULL 崩溃 0xC0000005）；TrainModel 的 8U 上下限量化跨运行非确定（紧阈值下计数漂移）——阈值扫描实验用手写 mean±max(abs,k·σ) 模型
- 部分 SDK 头文件无条件 #define DLL_EXPORTS（SciSvContourOperation/ContourContrast/BlobAnalysis/BarCode 等）——include 顺序放在 dllimport 风格头之后即可正常链接
- SDK 仅有 1D/2D 码解码 API（FindBarcode/ReadDM/ReadQR/ReadPDF417 都在 SciSvMatrixCode.h/SciSvBarCode.h），**无生成 API**——2D 编码实验需自写编码器（ch27 有 ECC200 实现可复用）
- SciSvOCR::GetCharRegion 手动阈值模式下 polarity 语义与文档相反（深色字符须传 polarity=1+[0,125]）；SegCharacters 的 ignoreEdge=1 会误报 122701003；AutoSegCharacters 的自动宽度界会丢窄字符
- SciSvPhaseMeasure::DecodePatterns（四步相移解码）**静默无输出**：16 种调用变体（8U/32F 输入 × InitPMD × 全图矩形 ROI × 仅 X / X+Y 数组，Stripetype=1、PhaseShiftStep=4）均返回 rc=0 但全部输出图 0x0 空，DLL 还向 stderr 打一句 "Directory does not exist."（疑似缺运行时资源目录）；CalUnPhase 依赖其输出同样不可用——包裹相位手写 atan2(I3-I1, I0-I2)，解包裹手写双频层级法（ch32）
- SciSv3DLaserTriangle（v26.1）**所有入口点 0xC0000005 崩溃**：FindLaserLine（两个重载、各参数组合、无噪图、8U/16U、含 UNDEF 在内的所有 ROI、护栏缓冲区）、AnalysisLaserline、ReconstructeImage 均 20/20 崩溃；偶有一次首跑成功（堆布局运气，不可复现）——示例用子进程探针（demo.exe sdkprobe）记录崩溃，激光线提取改手写 CoG/高斯拟合（ch33）
- Sci3DData.h 核心 3D 数据类型：SciRangeImage（距离图，ushort 数据 + resolutionX/Y/Z + offsetZ，GetValue 返回原始计数非 z 缩放，Save 出 16bit PNG）、SciPointCloud（点+色+法向，PLY/PCD/OBJ）、SciTriangleMesh、SciVector3d/Matrix3-4/Quaternion、Sci3DROI/Sci3DShape（Gen3DBox/Sphere/Cylinder/Plane）
- SciSvPhotometricStereo::CalibratedPhotometricStereo **静默无输出**（不崩溃但 rc=0、Nx/Ny/Nz/albedo 全 0×0 空，同 PhaseMeasure 的 "Directory does not exist." 签名）——光度立体解手写 4 光源最小二乘（ch34）
- SciSv3DFocus（CalGradArray + CalDepthMapByFocusStack）**可用**：返回最近切片量化深度、**无亚像素**（采样点恰读切片整数倍）——手写抛物线插值（亚 μm）严格优于 SDK 的 10μm 量化输出（ch36）
- Part IX 3D 模块逐一实测状态（ch37-42，多数子进程探针确认）：**可用**——Sci3DKdTree FindKNearestNeighbors（与手写一致）、SciSv3DFilter Median/Gaussian（NaN-aware）、SciSv3DMorphology Close、SciSv3DSurfaceCorrection ApplyPlaneCorrection、SciSv3DGeometryMeasure LeastSquarePlaneFit/AngleFromPlanes/LeastSquareCylinderFit、SciSv3DGDTTools ChebyshevFlatness/Parallelism（**返回真实 mm 值**，不同于 ch21 的 2D 归一化）、SciSv3DProfileMeasure ExtractData；**静默无输出**（rc=0 空，"Directory does not exist." 签名）——SciSv3DDataConvert 反向转换、SciSv3DThreshold、SciSv3DPointsMatching（ICP/PCA）、SciSv3DSurfaceMatch、SciSv3DBlobAnalysis、SciSv3DConcentrationDetection、SciSv3DGDTTools ResidualFlatness、SciSv3DGeometryMeasure PlanesDistance(123501017)；**崩溃**——SciSv3DClean SORFILTER(0xC0000409)、Sci3DAxisTransform Transform3DPointArray(0xC0000005)；**非确定/参数敏感**——SciSv3DSampling VoxelSampling（跨运行 4821/0 漂移）、Sci3DKdTree CreateKdTree 部分重载 rc=121106105
- SciPointCloud 的 SciVector3dArray(float*,size) 构造函数惰性（Length=0）——须逐点 Append；点云类算法（ICP/Kabsch/kd-tree/PCA/PPF）多自包含手写，SDK 仅作 IO 与交叉验证
- SciSvCalibration（ch5 标定）实测：`CameraCalibrate`（张氏内参，输出 5×5 矩阵，布局第0行 [_,fx,cx,fy,cy]、第1行 [k1,k2,p1,p2,_]，头文件未注）、`DistortionCalibrate`（单面畸变）、`PointProject`（配畸变标定矩阵时返回**校正后像素坐标**而非世界坐标，与文档不符）、`PointCalibrate`（N≥4 点的 9 点坐标/手眼标定，输出 3×3 平面变换+尺度+残差，type=0/1/2=平面/倾斜/Helmert）均可用。`FindImageCorners`(gridType=0棋盘/1圆点/2自定义) 自动找点在**稀疏靶（如 9 点 3×3 圆点板）上返回 122101001 失败**、在带标注覆盖层的实拍圆点照片上同样失败——点提取改用确定性暗斑连通域质心；质心+PointCalibrate 可复现 Smart3 示例方案 calib_data.xml 里 GUI 算出的标定矩阵/尺度到 1e-6（平移项因 GUI 把圆心取整到半像素相差 ~2e-3）。真实标定板（Smart3「九点标定」CalibImage/0.bmp）做坐标标定可行；相机内参/畸变标定因真实相机真值不可知保持合成黄金实验
- 分类器 SDK 有跨模块内存破坏：ManualThreshold 调用后同进程 KNN Train 崩溃 0xC0000005；MLP+SVM 训练后再 KNN Train 得静默坏模型；~100 次 KNN Classify 后再 Train 崩溃——特征提取与分类训练分两个进程相位，每块先全部 Train 再 Classify；KNN treeType=1 崩溃（只用 kd 树）；MLP/SVM InitializeModel 前须先调一次 LoadModel（文件不存在也行）；KNN 归一化用 z-score(2) 否则类名字符串乱码；KNN kd 树跨运行非确定（±1 样本翻转）

## 真实样图（Smart3 1.9.2.2）
- 源根：`C:\OPT\Smart3\Smart3_1.9.2.2\Samples`（标准格式：JPEG/BMP 单通道灰度、`.srt` magic 0400）。**禁用** `D:\OPT\Smart3_v2.0.0.0_2025.3.20\Samples`（VMProtect 加密，SDK 无法解码 rc=123303103）。
- 每个用真实样图的章节：所用图复制进 `code/<章名>/sample/`（committed，工程自包含）；`main.cpp` 以相对路径 `sample\\xxx` 载入（cwd 为 code/<章名>）。
- 2D：`SciImage::ReadImage("sample\\xxx.jpg")`（返回 bool，必须检查）。
- 3D：`Sci3DFileOperation::LoadRangeImage(SciVar("sample\\xxx.srt"), &ri, false)`（链 Sci3DFileOperation.lib；rc=0 即成功；其向 stderr 打 "Directory does not exist." 为无害噪声）。`GetValue(row,col)` 返回原始计数，物理高度 = 计数×`ResolutionZ()`（`OffsetZ()` 为零点偏移）。
- 数字一律来自真实运行；样图无真值时按测量值叙述，不编造真值对比。样图跑不通该章算法则保持合成并在报告说明。

## 验证门槛（每章完成时）
- `pwsh scripts/build-zh.ps1` 与 `build-en.ps1` 全绿（HTML+PDF）
- 渲染无缺图/缺引用警告、无 "?@" 残留
- `code/<章名>/build.ps1` 可重复运行成功


## 外部数据集与案例图署名规范

凡使用外部公开教材配套样例或学术公开数据集作为实验输入或配图，必须在**中/英/日三版图注**及 `references/all.bib` 中明确注明来源与许可：

| 来源 | BibTeX 键 | 许可/说明 | 使用章节与样例 |
|:--|:--|:--|:--|
| Steger, Ulrich & Wiedemann, *Machine Vision Algorithms and Applications* (2nd ed., 2018) / MVTec HALCON 配套样例 | `@Steger2018` | 教材配套样例图，需署名 | Ch3/Ch12 (`relay_01.png`), Ch4/Ch8 (`bga1_01.png`), Ch8 (`molding_flashes_05.png`), Ch11/Ch25 (`wafer_dies.png`), Ch15 (`punching_sheet_01.png`), Ch22 (`spark_plug_01.png`, `saw_01.png`), Ch25 (`saw_01.png`, `nonwoven_01_01.png`) |
| MVTec AD (Bergmann et al., CVPR 2019) | `@Bergmann2019` | CC BY-NC-SA 4.0 | Ch1/Ch22 (`cable`), Ch12 (`metal_nut`) |
| DiLiGenT Photometric Stereo Benchmark (Shi et al., IEEE TPAMI 2019) | `@Shi2019` | 学术公开基准 | Ch34 (`pot1PNG`) |
