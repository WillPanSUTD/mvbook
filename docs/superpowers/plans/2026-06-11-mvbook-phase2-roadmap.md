# mvbook Phase 2 路线图：其余 40 章（中英双版）

> 执行模式：按 Part 分批，批内并行（示例程序 → 中文章节 → 审查 → 英文翻译），
> 每个 Part 完成后全量构建（zh/en × HTML/PDF）并合并 master。
> 写作规范见 `docs/CONVENTIONS.md`；样板章为第 6、14 章。
> 所有实验数字必须来自 `code/<章名>/` 真实运行；无法用 SDK 演示的理论章可用
> 自包含 C++ 程序合成插图，或经声明后省略实验节。

## 批次与章节清单

素材列：SDK 手册（`G:\SciVisionSDK\latex\SciVision_3280.tex`）章节号 + 主要 SDK 库/头文件。

### Batch 1 — Part I 基础（2 章）
| 章 | 文件 | 素材 | C++ 示例 |
|---|---|---|---|
| 1 | digital_images | 手册 1.1, 5.4；SciData.h | 量化/采样/通道演示图（自合成） |
| 2 | math_preliminaries | 手册 2.1, 2.2 | 无独立工程（数学章；插图可由 ch1 工程或文内公式承担） |

### Batch 2 — Part II 成像与标定（3 章）
| 3 | cameras_and_lenses | 手册 4.1, 4.7, 4.8；SciSvFocus, SciSvResolutionEvaluation | 合成离焦序列 → 清晰度评价曲线 |
| 4 | illumination | 手册 4.4, 4.5；SciSvShadingCorrection, SciSvLightCalibration | 合成渐晕 → 阴影补正 |
| 5 | camera_calibration | 手册 4.2, 4.3；SciSvCalibration, SciSvHandEyeCalibration | 合成点阵靶标定（若 SDK 流程不可行则退化为畸变正/反变换演示） |

### Batch 3 — Part III 图像增强剩余（6 章）
| 7 | thresholding | 手册 5.2, 5.3；SciSvThreshold, SciSvColorThreshold | 全局/自适应/Otsu 对比（testImage\Threshold.bmp 可用） |
| 8 | morphology | 手册 5.5；SciSvMorphology | 腐蚀/膨胀/开闭/顶帽对比 |
| 9 | gray_transforms_histograms | 手册 5.6, 5.7, 5.15；SciSvBrightness, SciSvHistEqualize, SciSvHistogram | 直方图均衡/LUT |
| 10 | geometric_transforms | 手册 5.8–5.12；SciSvRotationShift, SciSvSampling, SciSvMirror, SciSvImageCropping, SciSvStitch | 旋转插值对比（最近邻/双线性） |
| 11 | fourier | 手册 5.14；SciSvFFT | 频谱/低通高通/周期噪声去除 |
| 12 | advanced_enhancement | 手册 5.13, 5.17, 5.18；SciSvEdgeEnhance, SciSvShadingCorrection, SciSvHDR | 边缘增强 + HDR 合成 |

### Batch 4 — Part IV 定位剩余（6 章）
| 13 | edge_detection | （理论）+ SciSvFilter(Sobel/Laplace), SciSvExtractLinesGauss | 梯度算子/Canny 流程对比 |
| 15 | hough_transform | 手册 6.11, 6.12；SciSvHoughLines, SciSvHoughCircles | 霍夫直线/圆 + 参数空间可视化 |
| 16 | template_matching | 手册 6.4；SciSvGreyMatch | NCC 匹配 + 金字塔 |
| 17 | shape_matching | 手册 6.5, 6.8；SciSvOCV, SciSvScaleShapeMatch | 轮廓模型匹配（旋转/遮挡鲁棒性） |
| 18 | feature_color_matching | 手册 6.6, 6.7；SciSvFeatureMatch, SciSvColorMatch | 特征/颜色匹配 |
| 19 | roi_and_fixturing | 手册 6.9, 6.10；SciAxisTransform | 位置补正（跟随定位结果变换 ROI） |

### Batch 5 — Part V 测量（3 章）
| 20 | caliper_measurement | 手册 7.1；SciSvCaliper | 卡尺对边测宽 + 亚像素重复性 |
| 21 | geometric_measurement | 手册 7.2；SciSvGeometryMeasure, SciSvGDTTools | 距离/角度/圆度评定 |
| 22 | intensity_color_gap_measurement | 手册 7.3–7.5；SciSvIntensityMeasurement, SciSvColorMeasurement, SciSvPitchMeasurer | 亮度/颜色/间隙测量 |

### Batch 6 — Part VI 检测（4 章）
| 23 | blob_analysis | 手册 8.1；SciSvBlobAnalysis | Blob 提取与特征筛选 |
| 24 | contour_analysis | 手册 8.2, 8.5–8.8；SciSvContourExtraction/Feature/Operation/Contrast | 轮廓提取/特征/对比 |
| 25 | shape_features | 手册 8.3, 8.4, 8.10；SciSvSkeleton, SciSvGreyFeature, SciSvCornerExtraction | 骨架/角点 |
| 26 | defect_detection | 手册 8.9, 8.11–8.15；SciSvVariationModel, SciSvSingleEdgeDefectDetection, SciSvContourDefectDetection | 变量模型缺陷检测 |

### Batch 7 — Part VII 识别（3 章）
| 27 | barcodes | 手册 9.1, 9.2, 9.4；SciSvBarCode, SciSvQRCode, SciSvDataMatrix | 解码 testImage\BarCode.bmp + 合成二维码退化实验 |
| 28 | ocr | 手册 9.5；SciSvOCR | 合成字符识别（若需训练字库则演示流程） |
| 29 | classical_classifiers | 手册 9.6–9.10；SciSvKNN/MLP/SVMClassifier | 合成特征集三分类器对比 |

### Batch 8 — Part VIII 3D 成像（7 章）
| 30 | 3d_imaging_overview | （理论：技术选型对比） | 无工程；对比表/示意图 |
| 31 | stereo_vision | （理论：对极几何/立体匹配） | 自包含 C++ 块匹配视差演示（SDK 无双目库） |
| 32 | structured_light | 手册相关；SciSvPhaseMeasure | 合成相移条纹 → 解相 |
| 33 | laser_triangulation | 手册 7.7；SciSv3DLaserTriangle | 合成激光线 → 高度剖面 |
| 34 | photometric_stereo | 手册 5.16；SciSvPhotometricStereo | 多光源合成 → 法向/曲率 |
| 35 | deflectometry | 手册 5.19 PMD | 合成条纹反射演示（可借 SciSvPhaseMeasure） |
| 36 | confocal_focus_variation | 手册 7.6；SciSv3DFocus | 聚焦堆栈 → 高度图 |

### Batch 9 — Part IX 3D 处理（6 章）
| 37 | point_cloud_basics | 手册 11.1, 11.5, 11.6；Sci3DData, Sci3DKdTree | 点云生成/KdTree 近邻 |
| 38 | point_cloud_preprocessing | 手册 13 章；SciSv3DFilter/Sampling/Morphology/Threshold | 3D 滤波/采样 |
| 39 | icp_registration | 手册 11.3, 12 章；Sci3DDataOperation, SciSv3DSurfaceCorrection | ICP 配准收敛实验 |
| 40 | 3d_matching | 手册 14 章；SciSv3DSurfaceMatch, SciSv3DPointsMatching | 3D 模型匹配 |
| 41 | 3d_measurement | 手册 15 章；SciSv3DSurfaceMeasurement, SciSv3DGeometryMeasure, SciSv3DGDTTools | 平面度/高度差测量 |
| 42 | 3d_inspection | 手册 16 章；SciSv3DBlobAnalysis, SciSv3DConcentrationDetection, SciSv3DProfileMeasure | 3D Blob/剖面 |

## 批内流水线（每批固定流程）

1. **示例并行**：每章一个子代理写 `code/<章名>/`（main.cpp + build.ps1），运行出图与真实数字；不提交（控制器统一提交，避免 git 锁竞争）。无法实现的按降级策略处理并报告。
2. **中文章节并行**：每章一个子代理写 `zh/<章名>.qmd`（不渲染、不提交），输入为示例报告的真实数字 + 手册素材指引 + CONVENTIONS。
3. **控制器**：`sync-figures` + 渲染 zh HTML，定位错误派修复；批量提交。
4. **审查**：每 2-3 章一个审查代理（规格+事实+文风，禁渲染），修复后复核。
5. **英文并行**：每章一个翻译代理；渲染 en；轻量翻译审查（每批 1 个代理抽查全部）。
6. **收尾**：build-zh + build-en 全量（含 PDF）；合并 master。

## 降级策略（示例不可行时）

按优先级：(a) 换用 SDK 内可用的相邻 API 演示同一原理；(b) 自包含 C++ 实现核心算法（不依赖 SDK 算法库，仅用 SciImage IO）；(c) 纯理论章——实验节改为"原理图解"，在章内明示无配套工程。任何降级必须在批次报告中说明。
