# 用真实样图替换合成图设计文档

日期：2026-06-12
状态：已与作者确认

## 1. 背景与目标

全书 42 章中约 34 章的实验图当前由 C++ 程序合成（固定随机种子、可复现）。
作者提供了工业视觉软件 Smart3 的示例方案图库——真实工业图与若干 3D 距离图。
目标：在样图能干净对应的章节，**把主实验换成真实样图**（用 `G:\SciVisionSDK`
载入真实图、跑 SDK 算法、输出真实结果与真实数字、改写正文），让全书从"合成数据
驱动"转为"真实工业数据驱动"，同时保留全书的诚实工程原则。

**关键素材源（已实测）**：
- ✅ 可用：`C:\OPT\Smart3\Smart3_1.9.2.2\Samples`（旧版 1.9.2.2）——标准格式，
  实测 142 张可视图（135 JPEG + 7 BMP）+ 15 张 `.srt`（magic `0400`）。SDK 实测可加载：
  `SciImage::ReadImage` 读 JPEG（2448×2048×1）与 BMP（1571×1053×1）均 ok=1；
  `Sci3DFileOperation::LoadRangeImage` 读 `.srt` rc=0（1600×1600，resZ=0.001、offZ=32768，
  GetValue 返回真实计数）。LoadRangeImage 会向 stderr 打 "Directory does not exist."
  但 rc=0、数据有效，属无害噪声。
- ❌ 不可用：`D:\OPT\Smart3_v2.0.0.0_2025.3.20\Samples`（新版 2.0）——全部 160 个图像/
  距离文件均为 VMProtect 加密容器（magic `88 7d 1c … 3f 04 1f 00 … e5 4d`），
  SciImage::ReadImage 与 LoadRangeImage 均无法解码（rc=123303103），仅 Smart3.exe 内可解。
  **本项目一律改用上面的 1.9.2.2 源。**

## 2. 范围决策（已确认）

- **覆盖范围**：仅转换有干净对应样图的约 16 章（定位/测量/标定/检测/识别/3D 测量与检测）。
  基础与增强部分、以及依赖已知真值的 3D 成像章节保持合成。
- **章内处理**：替换每章的**主实验**为真实样图（产生新的真实数字、改写引用旧合成数字的
  正文与图），仅保留纯粹图解原理的小型合成示意图（如卷积核草图）。
- **诚实底线**：若某样图实际无法跑通该章的 SDK 流程，则该章**保持合成**，并在批次报告
  与（必要时）正文中如实说明原因。沿用全书"数字必须来自真实运行、禁止编造"的规则。

## 3. 章节 → 样图映射

样图根目录：`C:\OPT\Smart3\Smart3_1.9.2.2\Samples`（下表路径相对此根；旧版 1.9.2.2，标准格式可加载）。

| 章 | 文件 | 样图来源 | 备注 |
|----|------|----------|------|
| 5 | camera_calibration | `标定/九点标定+数据转换`、`标定/定长标定`(cam1/cam2 棋盘格)、`标定/旋转中心标定` | 真实标定板图，含点阵靶与棋盘格 |
| 14 | geometric_primitives | `定位应用/找点_找直线_找圆`(001–004) | |
| 16 | template_matching | `定位应用/匹配示例方案/灰度匹配`(001–005) | NCC 模板匹配 |
| 17 | shape_matching | `定位应用/匹配示例方案/轮廓匹配`(001–005) + `尺度匹配`(001–003) | |
| 18 | feature_color_matching | `定位应用/匹配示例方案/特征匹配`(001–004) | |
| 19 | roi_and_fixturing | `定位应用/ROI校正`(001–008) + `示例工程/贴合对位` | 位置补正 |
| 20 | caliper_measurement | `几何测量/卡尺`(001–005) + `示例工程/尺寸测量` | |
| 21 | geometric_measurement | `几何测量/几何关系`(001–006) | 距离/角度/圆度 |
| 23 | blob_analysis | `检测/blob分析`(001–006) + `示例工程/外观检测`(001–005) | |
| 24 | contour_analysis | `检测/轮廓度+轮廓操作`(001–003) | |
| 26 | defect_detection | `检测/划痕检测`(划痕检测-药片.jpg + 001–005) | |
| 27 | barcodes | `识别/条形码识别`(条形码.jpg) | 仅 1D；2D DataMatrix 保持合成 |
| 28 | ocr | `示例工程/深度学习/字符识别(无角度)`(001–007) | **需先验证 SciSvOCR 可分割/识别，否则保持合成** |
| 29 | classical_classifiers | `示例工程/分类识别`(001–003) | **需验证样本量足够训练/测试，否则仅作特征提取演示或保持合成** |
| 41 | 3d_measurement | `几何测量/高度测量`、`检测/平面度`、`示例工程/3D测量`(均 `.srt`) | `SciRangeImage::Load` 已确认可用 |
| 42 | 3d_inspection | `检测/三维多轮廓检测`(`.srt`) | |
| 37（可选） | point_cloud_basics | 取一幅真实 `.srt` → 点云作为"真实数据"示例 | 不破坏受控噪声教学 |

**保持合成的章节**：Part I 全部（digital_images、math_preliminaries）；Part III 全部
（spatial_filtering、thresholding、morphology、gray_transforms_histograms、
geometric_transforms、fourier、advanced_enhancement）；edge_detection、hough_transform；
Part VIII 中 stereo_vision、structured_light、laser_triangulation、photometric_stereo、
deflectometry、confocal_focus_variation（合成提供已知真值）；Part IX 中
point_cloud_preprocessing、icp_registration、3d_matching（需已知变换/受控噪声做真值对照）；
以及未列入第 3 节映射表的其余章节——cameras_and_lenses、illumination、
intensity_color_gap_measurement、shape_features、3d_imaging_overview（理论章，无独立实验）——
因无干净对应样图，默认保持现状。

## 4. 自包含与素材管理

- `C:\OPT\...` 路径在其它机器不存在，故每个转换章节**所用样图复制进仓库**，
  置于 `code/<章名>/sample/`（committed），`build.ps1` 从该相对路径读取，工程自包含。
- `.srt` 距离图约 1.8 MB/张，仅复制实际使用的少数几张。
- 来源（取自授权的 Smart3 1.9.2.2 示例方案）记入 `docs/CONVENTIONS.md`。仓库为私有。
- 以 `SciImage::ReadImage` 加载 `.jpg`/`.bmp`（已实测 ok）；`.srt` 用
  `Sci3DFileOperation::LoadRangeImage`（已实测 rc=0）。样图多为单通道灰度。

## 5. 执行策略

1. **试点（pilot）**：先端到端完成 **ch14（2D `.jpg`）** 与 **ch41（3D `.srt`）** 各一章，
   分别验证 JPG 与 `.srt` 两条管线，与作者 checkpoint。
2. **批量**：其余章节沿用既有并行子代理管线——
   示例改写（载入真实样图→真实数字）→中文正文改写→渲染+审查（子代理跑 exe 重算/对照/读图）
   →英文翻译→轻量翻译审查→`build-zh`/`build-en` 全量→提交。批次间 checkpoint。
3. 子代理不渲染、不提交；控制器统一渲染与提交，避免 git 锁竞争。

## 6. 已知风险（由诚实底线兜底）

- `.jpg` 的 JPEG 压缩可能令部分亚像素数字相对合成版有偏移——属真实数据，接受。
- OCR / 分类器样图可能样本过少或不被经典 SDK API 支持 → 这两章退回合成并报告原因。
- 2D 码无真实样图 → 保持合成。
- 个别样图内容可能与章节算法不完全契合（如某匹配图无明显遮挡/旋转用例）→
  子代理在改写前先验证；不契合则保留该章合成主实验，仅补充真实样图作定性展示。

## 7. 验证标准

- 每转换章节：`code/<章名>/build.ps1` 可重复运行成功，正文所有数字与 exe 输出一致。
- `pwsh scripts/build-zh.ps1` 与 `build-en.ps1` 全绿（HTML+PDF），无缺图/缺引用警告。
- 中英两版图路径、锚点、公式一一对应；en 无 CJK 残留。
- 每批次报告列出：哪些章成功转真实、哪些退回合成及原因。

相关：[[mvbook-project]]、[[scivision-sdk-quirks]]；写作规范见 `docs/CONVENTIONS.md`。
