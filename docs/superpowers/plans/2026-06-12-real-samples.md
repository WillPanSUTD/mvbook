# 用真实样图重做章节实验 Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** 把约 16 章的主实验从合成图改为 Smart3 1.9.2.2 真实工业样图——用 `G:\SciVisionSDK` 载入真实图、跑 SDK 算法、输出真实结果与真实数字、改写中英正文，并保留全书诚实工程原则。

**Architecture:** 复用 Phase 2 的并行子代理管线（示例改写→中文正文→渲染审查→英文翻译→构建→提交）。每章把样图复制进 `code/<章名>/sample/` 实现工程自包含；`main.cpp` 用 `SciImage::ReadImage`（2D）/`Sci3DFileOperation::LoadRangeImage`（3D `.srt`）载入相对路径样图。先做 2 个试点章（一 2D 一 3D）端到端验证管线，与作者 checkpoint，再分批铺开。

**Tech Stack:** SciVision SDK C++（cl /utf-8 via VsDevCmd）、Quarto（zh/en 双工程）、XeLaTeX、PowerShell。

**素材源（已实测可加载）：** `C:\OPT\Smart3\Smart3_1.9.2.2\Samples`
（135 JPEG + 7 BMP 单通道灰度；15 `.srt` magic `0400`）。
**禁用**：`D:\OPT\Smart3_v2.0.0.0_2025.3.20\Samples`（VMProtect 加密，SDK 无法解码）。
设计 spec：`docs/superpowers/specs/2026-06-12-real-samples-design.md`。写作规范：`docs/CONVENTIONS.md`。

---

## 章节 → 样图映射（源根 = `C:\OPT\Smart3\Smart3_1.9.2.2\Samples`）

| 章 | 文件 | 样图（相对源根） | 图数 |
|----|------|------------------|------|
| 5 | camera_calibration | `标定/九点标定+数据转换示例方案`、`标定/定长标定示例方案`、`标定/旋转中心标定示例方案` | 标定板 |
| 14 | geometric_primitives | `定位应用/找点_找直线_找圆示例方案/Image` (001–004) | 4 |
| 16 | template_matching | `定位应用/匹配示例方案/灰度匹配/Image` (001–005) | 5 |
| 17 | shape_matching | `定位应用/匹配示例方案/轮廓匹配/Image`(001–005) + `尺度匹配/Image`(001–003) | 5+3 |
| 18 | feature_color_matching | `定位应用/匹配示例方案/特征匹配/Image` (001–004) | 4 |
| 19 | roi_and_fixturing | `定位应用/ROI校正示例方案/Image` (001–007) | 7 |
| 20 | caliper_measurement | `几何测量/卡尺示例方案/Image` (001–004) | 4 |
| 21 | geometric_measurement | `几何测量/几何关系示例方案/Image` (001–006) | 6 |
| 23 | blob_analysis | `检测/blob分析示例方案/Image` (001–006) | 6 |
| 24 | contour_analysis | `检测/轮廓度+轮廓操作示例方案/Image` (001–003) | 3 |
| 26 | defect_detection | `检测/划痕检测示例方案/Image` (001–005) | 5 |
| 27 | barcodes | `识别/条形码识别示例方案/Image/条形码.jpg`（含 CODE39/128/EAN8/13/UPC-A/E/CODE93/ITF） | 1 |
| 28 | ocr | `示例工程/分类识别示例方案` 或字符样图 — **先验证 SciSvOCR 可识别，否则保持合成** | 待验 |
| 29 | classical_classifiers | `示例工程/分类识别示例方案/Image` (001–003) — **样本可能过少，验证后决定** | 3 |
| 41 | 3d_measurement | `几何测量/高度测量示例方案/Image` (001–004 `.srt`) + `检测/平面度示例方案`、`示例工程/3D测量示例方案` | `.srt` |
| 42 | 3d_inspection | `检测/三维多轮廓检测示例方案/Image` (001–004 `.srt`) | `.srt` |

保持合成（无干净对应或需已知真值）：Part I、Part III 全部；edge_detection、hough_transform；
cameras_and_lenses、illumination、intensity_color_gap_measurement、shape_features；
stereo/structured_light/laser/photometric/deflectometry/confocal；
point_cloud_basics/preprocessing、icp_registration、3d_matching；3d_imaging_overview（理论章）。

---

## 固定转换配方（每个转换章节通用）

每章子代理执行（**不渲染、不提交**，控制器统一做）：

1. **看图选样**：用 Read 工具查看该类别全部样图，选 1–N 张最契合本章算法的；
   若没有任何样图契合该章算法 → 在报告中说明，**该章保持合成**，跳过后续步骤。
2. **复制样图进仓库**：`Copy-Item <源> code/<章名>/sample/<规范名>`（committed，工程自包含）。
3. **改写 `code/<章名>/main.cpp`**：删除 `makeScene()` 类合成，改为
   `SciImage src; src.ReadImage("sample\\xxx.jpg");`（cwd 为 `code/<章名>`，相对路径）；
   3D 章用 `Sci3DFileOperation::LoadRangeImage(SciVar("sample\\xxx.srt"), &ri, false)`。
   保留纯图解原理的小型合成示意（如核草图）。所有 SDK 返回码与 SaveImage 必须检查。
4. **跑出真实数字**：`pwsh code/<章名>/build.ps1` 成功，记录 stdout 的真实测量值与所有输出图。
   样图无真值标注时，数字按"测量值"叙述（不与真值对比）；若样图含已知标称（如标定板格距、
   条码内容）则可对比。
5. **改写 `zh/<章名>.qmd`**：把引用旧合成数字/场景的正文、图 caption、margin note、
   工业案例改写为真实样图对应内容；锚点/图号尽量保持以减小 diff。导语引导图换成真实样图。
6. **报告**：列出选用样图、真实数字、改了哪些图与段落；若退回合成则说明原因。

**诚实底线**：数字必须来自真实运行，禁止编造；样图跑不通该章算法则保持合成并报告。

---

## Task 0: 共享准备

**Files:**
- Modify: `docs/CONVENTIONS.md`（追加样图来源与约定）

- [ ] **Step 1: 在 CONVENTIONS.md 追加"真实样图"约定段**

在文件末尾"验证门槛"之前插入：

```markdown
## 真实样图（Smart3 1.9.2.2）
- 源根：`C:\OPT\Smart3\Smart3_1.9.2.2\Samples`（标准格式：JPEG/BMP 单通道灰度、`.srt` magic 0400）。
  **禁用** `D:\OPT\Smart3_v2.0.0.0_2025.3.20\Samples`（VMProtect 加密，SDK 无法解码 rc=123303103）。
- 每个用真实样图的章节：所用图复制进 `code/<章名>/sample/`（committed，工程自包含）；
  `main.cpp` 以相对路径 `sample\\xxx` 载入（cwd 为 code/<章名>）。
- 2D：`SciImage::ReadImage("sample\\xxx.jpg")`（返回 bool，必须检查）。
- 3D：`Sci3DFileOperation::LoadRangeImage(SciVar("sample\\xxx.srt"), &ri, false)`（链 Sci3DFileOperation.lib；
  返回 rc=0 即成功；其向 stderr 打 "Directory does not exist." 为无害噪声）。GetValue(row,col) 返回原始计数，
  物理高度 = 计数×resolutionZ（offsetZ 为零点偏移）。
- 数字一律来自真实运行；样图无真值时按测量值叙述，不编造真值对比。
```

- [ ] **Step 2: 提交**

```powershell
cd E:\openSourceProject\mvbook
git add docs/CONVENTIONS.md
git commit -m "docs: add real-sample (Smart3 1.9.2.2) conventions"
```

---

## Task 1 — 试点 A：ch14 geometric_primitives（2D 管线）

**Files:**
- Create: `code/geometric_primitives/sample/connector.jpg`（复制自源）
- Modify: `code/geometric_primitives/main.cpp`、`zh/geometric_primitives.qmd`、`en/geometric_primitives.qmd`
- Regenerate: `figures/geometric_primitives/*.png`

样图：`定位应用/找点_找直线_找圆示例方案/Image/001.jpg`（2448×2048 灰度；金属连接件，
暗背景上一个长圆形件 + 两个圆孔 + 多圈同心轮廓）。天然适配找直线（件的直边/轮廓）与找圆（两孔）。

- [ ] **Step 1: 复制样图**

```powershell
$dst = "E:\openSourceProject\mvbook\code\geometric_primitives\sample"
New-Item -ItemType Directory -Force $dst | Out-Null
Copy-Item "C:\OPT\Smart3\Smart3_1.9.2.2\Samples\定位应用\找点_找直线_找圆示例方案\Image\001.jpg" "$dst\connector.jpg"
```

- [ ] **Step 2: 改写 main.cpp 载入真实图**

把 `makeScene()` 整段删除，`main()` 开头改为载入真实图、取宽高、转出 `scene.png`：

```cpp
SciImage src;
if (!src.ReadImage("sample\\connector.jpg")) { std::printf("ReadImage failed\n"); return 2; }
const int W = src.Width(), H = src.Height();
std::printf("loaded connector.jpg %dx%d ch=%d\n", W, H, src.Channels());
// 存一份 scene.png 作引导/输入图
if (!src.SaveImage("..\\..\\figures\\geometric_primitives\\scene.png")) { std::printf("save scene failed\n"); return 2; }
```

保留 `SaveWithPoints`/`drawCross`/`inlierRMSE` 工具函数，但其从 `src` 取像素缓冲
（用 `src` 的数据指针或先 `GetValue` 到 `std::vector<unsigned char>`）。两孔用 `EllipseLocator`
（isEllipse=false）各定位一次；一条直边用 `LinePointsLocator`+`FitLine`。ROI 坐标按真实图尺寸
（孔在图像中部，半径约几十~上百像素）由执行者查看图后标定，并打印 `rc/pts/半径/圆心/RMSE`。

- [ ] **Step 3: 跑出真实数字**

```powershell
pwsh E:\openSourceProject\mvbook\code\geometric_primitives\build.ps1
```

Expected: 编译链接成功；stdout 打印加载尺寸、两孔圆心/半径、直线 RMSE 等真实值；
`figures/geometric_primitives/` 下 scene/line_edge_points/circle_edge_points 等 PNG 更新。
若某 ROI 找不到边：调整 ROI/strengthThresh/polarity 重试（见 CONVENTIONS 的 EllipseLocator 四输出必传等坑）。

- [ ] **Step 4: 改写 zh 正文**

把 `zh/geometric_primitives.qmd` 中描述合成场景（"暗矩形件 x≈160 …通孔 (430,240) 半径 70…毛刺"）
与所有合成数字的句子、图 caption、margin note、工业案例，改写为真实连接件对应内容（真实孔半径、
圆心、拟合 RMSE，均取自 Step 3 stdout）。导语引导图说明改为真实工业连接件。锚点与图文件名不变。
保留讲解最小二乘 vs Huber 稳健拟合的原理段（数学本体不变）。

- [ ] **Step 5: 渲染 zh 校验**

```powershell
cd E:\openSourceProject\mvbook; pwsh scripts/sync-figures.ps1; quarto render zh\geometric_primitives.qmd
```

Expected: 无缺图/缺引用警告；正文数字与 Step 3 stdout 一致。

- [ ] **Step 6: 翻译 en**

按 zh 改动同步改写 `en/geometric_primitives.qmd`（同锚点/图路径/公式/数字；无 CJK 残留）。
渲染校验：`quarto render en\geometric_primitives.qmd`。

- [ ] **Step 7: 提交**

```powershell
cd E:\openSourceProject\mvbook
git add code/geometric_primitives zh/geometric_primitives.qmd en/geometric_primitives.qmd figures/geometric_primitives
git commit -m "feat(ch14): rebuild geometric-primitives experiment on real connector image"
```

---

## Task 2 — 试点 B：ch41 3d_measurement（3D `.srt` 管线）

**Files:**
- Create: `code/3d_measurement/sample/height01.srt`（复制自源）
- Modify: `code/3d_measurement/main.cpp`、`zh/3d_measurement.qmd`、`en/3d_measurement.qmd`
- Regenerate: `figures/3d_measurement/*.png`

样图：`几何测量/高度测量示例方案/Image/001.srt`（1600×1600 距离图；resolutionZ=0.001、offsetZ=32768；
GetValue 返回原始计数，物理高度 = 计数×resolutionZ）。

- [ ] **Step 1: 复制样图**

```powershell
$dst = "E:\openSourceProject\mvbook\code\3d_measurement\sample"
New-Item -ItemType Directory -Force $dst | Out-Null
Copy-Item "C:\OPT\Smart3\Smart3_1.9.2.2\Samples\几何测量\高度测量示例方案\Image\001.srt" "$dst\height01.srt"
```

- [ ] **Step 2: 改写 main.cpp 载入真实距离图**

把名义几何 + `synthesize()` 合成点云整段删除，改为载入真实距离图，转有效点为 mm 点云：

```cpp
#include "Sci3DFileOperation.h"   // 链 Sci3DFileOperation.lib
SCIMV::Sci3DFileOperation fop;
SciRangeImage ri; SciVar fp("sample\\height01.srt");
long rc = fop.LoadRangeImage(fp, &ri, false);
if (rc != 0) { std::printf("LoadRangeImage rc=%ld\n", rc); return 2; }
const int RW = ri.Width(), RH = ri.Height();
const double rz = ri.ResolutionZ();
std::printf("range %dx%d resZ=%g offZ=%g\n", RW, RH, rz, ri.OffsetZ());
// 逐像素取高度（无效点跳过：GetValue 通常用 0 或特定值标记无效，执行者打印直方图确认）
std::vector<V3> pts;
for (int r = 0; r < RH; r += 2) for (int c = 0; c < RW; c += 2) {
    double cnt = ri.GetValue(r, c);
    if (cnt <= 0) continue;            // 背景/无效
    pts.push_back({ c * 1.0, r * 1.0, cnt * rz });
}
```

保留手写平面/圆柱最小二乘拟合（数学本体）。在真实点云上：拟合主参考平面→出平面度（残差范围）、
若图中有台阶/斜面则测高度差/夹角。把高度图渲染成灰度 PNG（`part_3d.png`），拟合结果叠加图各一张。
打印所有真实测量值（平面度 μm、台阶高 mm 等）。SDK 的 3D GDTTools/GeometryMeasure 仍按子进程探针
对照（见 CONVENTIONS：多数静默/崩溃）。

- [ ] **Step 3: 跑出真实数字**

```powershell
pwsh E:\openSourceProject\mvbook\code\3d_measurement\build.ps1
```

Expected: LoadRangeImage rc=0；打印距离图尺寸/分辨率、有效点数、平面度与高度/角度测量真实值；
`figures/3d_measurement/` PNG 更新。若全图单一平面无台阶 → 仅做平面度 + 表面形貌，正文相应调整。

- [ ] **Step 4–7:** 同 Task 1 的 Step 4–7（改写 zh→渲染→翻译 en→提交），
  commit message：`feat(ch41): rebuild 3D measurement on real Smart3 range image`。
  把 zh/en 中"解析合成机加工块、已知真值 50/30/20mm…"改写为真实距离图测量；
  保留 GD&T（平面度/最小区域 vs 最小二乘基准）原理段。

---

## ⛔ Checkpoint（试点后必停）

两个试点章提交后停下，向作者汇报：2D 与 3D 管线是否均跑通、真实图算法效果、
样图契合度问题（若有），再决定批量推进。**作者确认后**才继续 Task 3+。

---

## Task 3–8：批量转换（按 Part 分批并行）

每批用固定转换配方，每章一个子代理并行（不渲染不提交）；控制器统一 sync-figures + 渲染 zh +
派错修复 + 提交；每 2–3 章一个审查代理（跑 exe 重算/对照/读图）；英文并行翻译 + 轻量审查。
批间 checkpoint。

- [ ] **Task 3 — Batch 定位剩余（ch16/17/18/19）**
  - 16 template_matching ← 灰度匹配（NCC + 金字塔；模型取一张、实例取其余）
  - 17 shape_matching ← 轮廓匹配 + 尺度匹配（SciSvScaleShapeMatch；mask 必须 UNDEF，subpixel=0，见坑）
  - 18 feature_color_matching ← 特征匹配（CreateModel mask 必须 UNDEF；多实例需找到-抹除-再找；见坑）
  - 19 roi_and_fixturing ← ROI校正（定位结果驱动 SciAxisTransform 变换 ROI）

- [ ] **Task 4 — Batch 测量（ch20/21）**
  - 20 caliper_measurement ← 卡尺（polarity=2 找边、两次单边求宽、亚像素重复性；见 Caliper 坑）
  - 21 geometric_measurement ← 几何关系（距离/角度/圆度拟合评定）

- [ ] **Task 5 — Batch 检测（ch23/24/26）**
  - 23 blob_analysis ← blob分析（提取 + 特征筛选）
  - 24 contour_analysis ← 轮廓度+轮廓操作（ContrastContour outputMode=0；外部配准参考点，见坑）
  - 26 defect_detection ← 划痕检测（VariationModel 四输出非 NULL、minLength≥1；或手写 mean±kσ，见坑）

- [ ] **Task 6 — Batch 识别（ch27；ch28/29 验证后决定）**
  - 27 barcodes ← 条形码.jpg（FindBarcode 解码 CODE39/128/EAN/UPC/CODE93/ITF；2D DataMatrix 仍合成）
  - 28 ocr ← **先验证 SciSvOCR 能分割/识别样图字符**（GetCharRegion polarity 语义反，见坑）；不行则保持合成并报告
  - 29 classical_classifiers ← 分类识别（3 图，**验证样本量**；不足则仅作特征提取演示或保持合成；KNN 跨模块内存坑见 CONVENTIONS）

- [ ] **Task 7 — Batch 标定（ch5）**
  - 5 camera_calibration ← 九点/定长/旋转中心标定真实标定板（畸变正/反变换、标定残差；
    若 SDK 标定全流程不可行则降级为畸变演示 + 真实标定板展示，按报告说明）

- [ ] **Task 8 — Batch 3D 检测（ch42）**
  - 42 3d_inspection ← 三维多轮廓检测 `.srt`（剖面提取/3D 轮廓；SciSv3DProfileMeasure 可用，
    3DBlobAnalysis 静默——按 CONVENTIONS 用可用 API 或手写，报告说明）

---

## Task 9：全量构建与合并

- [ ] **Step 1: 全量双语构建**

```powershell
cd E:\openSourceProject\mvbook
pwsh scripts/build-zh.ps1
pwsh scripts/build-en.ps1
```

Expected: 两版 HTML+PDF 全绿，无缺图/缺引用/"?@" 残留。

- [ ] **Step 2: 推送**

```powershell
cd E:\openSourceProject\mvbook
git push
```

- [ ] **Step 3: 更新 memory** `mvbook-project.md`：记录"已用 Smart3 1.9.2.2 真实样图重做 N 章实验"，列出退回合成的章及原因。

---

## 验证标准（每章 + 全书）

- `code/<章名>/build.ps1` 可重复运行成功；正文所有数字与 exe stdout 一致。
- `build-zh.ps1`/`build-en.ps1` 全绿（HTML+PDF）；中英锚点/图路径/公式一一对应；en 无 CJK。
- 每批报告列出：哪些章成功转真实、哪些退回合成及原因。
