# mvbook Phase 1 实施计划：双语脚手架 + 两个样章

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** 搭建 mvbook（机器视觉算法书）的中英双 Quarto 工程脚手架（9 Part / 42 章占位），并完成两个完整样章（第 6 章空间滤波、第 14 章几何基元检测），验证公式、伪代码、SciVision C++ 示例、工业案例 callout、双语 HTML+PDF 全链路。

**Architecture:** 仓库 `E:\openSourceProject\mvbook`，`zh\` 与 `en\` 是两个独立 Quarto book 工程（章节文件同名镜像），共享 `figures\`、`references\all.bib`、`code\`（SciVision SDK C++ 示例）。C++ 示例用 VS2022 cl.exe 直接编译，链接 `G:\SciVisionSDK\lib\x64`，运行时依赖 `G:\SciVisionSDK\bin\x64`。

**Tech Stack:** Quarto 1.7.29、MiKTeX（xelatex，中文 PDF）、VS2022 Community（VsDevCmd.bat 已确认存在）、SciVision SDK（头文件 `G:\SciVisionSDK\h`，库 `G:\SciVisionSDK\lib\x64`，DLL `G:\SciVisionSDK\bin\x64`）。

---

## 已核实的环境事实（执行者无需重新探索）

- `quarto --version` → 1.7.29；`xelatex`/`pdflatex` 在 PATH（MiKTeX）。
- VsDevCmd：`C:\Program Files\Microsoft Visual Studio\2022\Community\Common7\Tools\VsDevCmd.bat`（已验证存在）。
- SDK 头文件中 `SciData.h` 的类（SciImage/SciROI/SciPoint/SciPointArray 等）在**全局命名空间**；`SciSv*.h` 的算法类在 `namespace SCIMV`。
- 关键 API（均已从头文件核实）：
  - `SciImage(unsigned char* data, int step, int rows, int cols, int channel, SciImageType depth)`；`bool ReadImage(const char*)`；`bool SaveImage(const char*, int compression=60)`。`SciImageType` 枚举：`SCI_IMAGE_8U = 0` 等（`SciDataDef.h`）。
  - `SciPoint(double x, double y)`，公有成员 `x`、`y`；`SciPointArray`：`Length()`、`operator[]`、`Append()`。
  - `SciROI`：`GenRect1(SciPoint& topLeft, SciPoint& bottomRight)`、`GenRect2(中心,宽,高,角度)`、`GenCircle(SciPoint& center, double radius)`、`GenTorus(中心,内径,外径,...)`（注意是 Gen* 系列；Task 5 实测 AddRect1 不存在）。
  - `SCIMV::SciSvFilter`：`Mean(src, ROI, &dst, kx, ky)`、`Gaussian(src, ROI, &dst, kx, ky, sigmaX, sigmaY)`、`Median(src, ROI, &dst, kx, ky)`、`Bilateral(src, ROI, &dst, kernelSize, space_sigma, color_sigma)`，返回 `long`（0=成功）。
  - `SCIMV::SciSvLineLocator`：
    - `LineLocator(srcImg, ROI, region, strengthThresh, direction, polarity, edgeWidth, projectWidth, edgeType, fitMethod, searchLineCount, rejectRatio, rejectDist, findPointType, SciOverlay* dstLine, float* dstAngleDeg, SciPointArray* dstPtArr, SciPointArray* dstEffectPtArr, SciPointArray* dstRejectPtArr)`；direction: 0上→下 1下→上 2左→右 3右→左；polarity: 0黑→白 1白→黑 2所有；fitMethod: 0最小二乘 1Huber 2局部拟合。
    - `LinePointsLocator(srcImg, ROI, region, strengthThresh, direction, polarity, edgeWidth, projectWidth, edgeType, searchLineCount, findPointType, SciPointArray* dstPtArr)`（旧版简单重载）。
    - `FitLine(srcPtArr, fitMethod, rejectRatio, rejectDist, expectAngleDeg, angleDegRange, SciOverlay* dstLine, float* dstRMSE, SciVarArray* dstPtPositionArr)`。
  - `SCIMV::SciSvEllipseLocator`：`EllipseLocator(srcImg, ROI, region, isEllipse, strengthThresh, direction, polarity, edgeWidth, projectWidth, edgeType, fitMethod, searchLineCount, rejectRatio, rejectDist, expectRadius, radiusRange, SciOverlay* dstShape, SciPointArray* dstPtArr, SciPointArray* dstEffectPtArr, SciPointArray* dstRejectPtArr)`。
- `SciRegion`/`SciOverlay` 默认构造即可作"空"参数传入（与 SDK 手册示例一致；若编译期发现需要显式初始化，查 `SciData.h` 对应类的注释）。
- 素材：SDK 手册 LaTeX 源 `G:\SciVisionSDK\latex\SciVision_3280.tex`（滤波=5.1 节，找点/线/圆=6.1–6.3 节，卡尺=7.1）；测试图仅 `G:\SciVisionSDK\testImage\{BarCode,Threshold}.bmp`，样章示例**自行合成测试图**。
- 模板参考：`E:\openSourceProject\visionBook\visionbook\_quarto.yml`（book 结构）、`blurring_2.qmd`（章节写法：`{#sec-xxx}` 锚、`::: {.column-margin}`、`@fig-` 交叉引用、多图 layout）。

## 文件结构（Phase 1 落成后）

```
E:\openSourceProject\mvbook\
├── .gitignore
├── README.md
├── zh\
│   ├── _quarto.yml          # 中文版书配置（9 Part / 42 章）
│   ├── index.qmd  notations.qmd  references.qmd
│   ├── part_*.qmd           # 9 个 Part 引言页
│   ├── spatial_filtering.qmd       # 第 6 章样章（完整）
│   ├── geometric_primitives.qmd    # 第 14 章样章（完整）
│   ├── <其余 40 章>.qmd            # 占位
│   ├── mvbook.css           # 工业案例 callout 样式
│   └── figures -> ..\figures（用相对路径 ../figures 引用，不做链接）
├── en\                      # 与 zh 完全镜像（英文内容）
├── figures\                 # 共享图片（含示例程序输出）
│   ├── spatial_filtering\
│   └── geometric_primitives\
├── code\
│   ├── common\sci_env.ps1   # 编译/运行公共脚本
│   ├── smoke\               # SDK 链路冒烟测试
│   ├── spatial_filtering\   # 第 6 章示例 main.cpp + build.ps1
│   └── geometric_primitives\# 第 14 章示例
├── references\all.bib
├── scripts\build-zh.ps1  build-en.ps1
└── docs\superpowers\{specs,plans}\
```

章节文件名（zh/en 同名）按 spec 目录：
`digital_images, math_preliminaries | cameras_and_lenses, illumination, camera_calibration | spatial_filtering, thresholding, morphology, gray_transforms_histograms, geometric_transforms, fourier, advanced_enhancement | edge_detection, geometric_primitives, hough_transform, template_matching, shape_matching, feature_color_matching, roi_and_fixturing | caliper_measurement, geometric_measurement, intensity_color_gap_measurement | blob_analysis, contour_analysis, shape_features, defect_detection | barcodes, ocr, classical_classifiers | 3d_imaging_overview, stereo_vision, structured_light, laser_triangulation, photometric_stereo, deflectometry, confocal_focus_variation | point_cloud_basics, point_cloud_preprocessing, icp_registration, 3d_matching, 3d_measurement, 3d_inspection`
对应 Part 文件：`part_foundations, part_imaging, part_enhancement, part_locating, part_measurement, part_inspection, part_recognition, part_3d_imaging, part_3d_processing`。

---

### Task 1: 仓库基础文件

**Files:**
- Create: `E:\openSourceProject\mvbook\.gitignore`
- Create: `E:\openSourceProject\mvbook\README.md`

- [ ] **Step 1: 写 .gitignore**

```gitignore
/zh/_book/
/en/_book/
/zh/.quarto/
/en/.quarto/
*.exe
*.obj
*.pdb
*.ilk
/code/**/out/
index_files/
```

- [ ] **Step 2: 写 README.md**

```markdown
# 机器视觉算法书（mvbook）

工业机器视觉算法原理教材，中英双版（`zh/`、`en/`），Quarto 构建。
设计文档：`docs/superpowers/specs/2026-06-10-mvbook-design.md`。

## 构建
- 中文版：`pwsh scripts/build-zh.ps1`（HTML+PDF，输出 `zh/_book/`）
- 英文版：`pwsh scripts/build-en.ps1`
- C++ 示例：各 `code/<章名>/build.ps1`，依赖 G:\SciVisionSDK 与 VS2022
```

- [ ] **Step 3: 提交**

```powershell
git -C E:\openSourceProject\mvbook add -A
git -C E:\openSourceProject\mvbook commit -m "chore: repo scaffolding (.gitignore, README)"
```

---

### Task 2: 中文版 Quarto 工程骨架（42 章占位，渲染通过）

**Files:**
- Create: `zh\_quarto.yml`、`zh\index.qmd`、`zh\notations.qmd`、`zh\references.qmd`、`zh\mvbook.css`
- Create: `zh\part_foundations.qmd` 等 9 个 part 文件
- Create: 42 个章节 `.qmd` 占位文件
- Create: `references\all.bib`

- [ ] **Step 1: 写 `zh\_quarto.yml`**（完整内容如下；chapters 列表与上文文件名清单一一对应，此处给出完整结构）

```yaml
project:
  type: book

lang: zh

book:
  title: 机器视觉算法——原理与工业实践
  chapters:
    - index.qmd
    - notations.qmd
    - part: part_foundations.qmd
      chapters: [digital_images.qmd, math_preliminaries.qmd]
    - part: part_imaging.qmd
      chapters: [cameras_and_lenses.qmd, illumination.qmd, camera_calibration.qmd]
    - part: part_enhancement.qmd
      chapters: [spatial_filtering.qmd, thresholding.qmd, morphology.qmd,
                 gray_transforms_histograms.qmd, geometric_transforms.qmd,
                 fourier.qmd, advanced_enhancement.qmd]
    - part: part_locating.qmd
      chapters: [edge_detection.qmd, geometric_primitives.qmd, hough_transform.qmd,
                 template_matching.qmd, shape_matching.qmd,
                 feature_color_matching.qmd, roi_and_fixturing.qmd]
    - part: part_measurement.qmd
      chapters: [caliper_measurement.qmd, geometric_measurement.qmd,
                 intensity_color_gap_measurement.qmd]
    - part: part_inspection.qmd
      chapters: [blob_analysis.qmd, contour_analysis.qmd, shape_features.qmd,
                 defect_detection.qmd]
    - part: part_recognition.qmd
      chapters: [barcodes.qmd, ocr.qmd, classical_classifiers.qmd]
    - part: part_3d_imaging.qmd
      chapters: [3d_imaging_overview.qmd, stereo_vision.qmd, structured_light.qmd,
                 laser_triangulation.qmd, photometric_stereo.qmd,
                 deflectometry.qmd, confocal_focus_variation.qmd]
    - part: part_3d_processing.qmd
      chapters: [point_cloud_basics.qmd, point_cloud_preprocessing.qmd,
                 icp_registration.qmd, 3d_matching.qmd, 3d_measurement.qmd,
                 3d_inspection.qmd]
    - references.qmd
  sidebar:
    style: floating
    collapse-level: 2
    search: true
  page-navigation: true

bibliography:
  - ../references/all.bib

format:
  html:
    css: mvbook.css
    toc-depth: 3
    fig-align: center
    lightbox: true
    theme:
      light: cosmo
      dark: darkly
  pdf:
    pdf-engine: xelatex
    documentclass: scrreprt
    toc: true
    toc-depth: 2
    keep-tex: false
    include-in-header:
      text: |
        \usepackage{ctex}
```

- [ ] **Step 2: 写 `zh\index.qmd`（前言）**

```markdown
# 前言 {.unnumbered}

本书系统讲解工业机器视觉的算法原理：从成像与标定、图像增强、定位、
测量、检测、识别，到 3D 成像与 3D 处理。每章先讲直觉与数学原理，
配伪代码与可运行的 SciVision SDK C++ 示例，并以「工业案例」呈现
真实产线场景中的参数经验。

全书配套代码位于仓库 `code/` 目录。
```

- [ ] **Step 3: 写 `zh\notations.qmd`（符号约定）**

```markdown
# 符号约定 {.unnumbered}

| 符号 | 含义 |
|------|------|
| $f[n,m]$ | 离散图像，$n$ 为行（向下），$m$ 为列（向右） |
| $g[n,m]$ | 输出图像 |
| $h[n,m]$ | 卷积核 / 滤波器 |
| $\circ$ | 卷积运算 |
| $\sigma$ | 高斯标准差或噪声标准差（按上下文） |
| $\mathbf{x} = (x, y)^\top$ | 连续坐标点 |
| $\theta$ | 角度（度或弧度，按上下文标明） |
```

- [ ] **Step 4: 写 `zh\references.qmd`**

```markdown
# 参考文献 {.unnumbered}

::: {#refs}
:::
```

- [ ] **Step 5: 写 `references\all.bib`（先放样章会引用的 4 条）**

```bibtex
@article{Tomasi1998Bilateral,
  author  = {Tomasi, Carlo and Manduchi, Roberto},
  title   = {Bilateral Filtering for Gray and Color Images},
  journal = {Proc. IEEE ICCV},
  year    = {1998}
}
@article{Huber1964,
  author  = {Huber, Peter J.},
  title   = {Robust Estimation of a Location Parameter},
  journal = {Annals of Mathematical Statistics},
  volume  = {35},
  pages   = {73--101},
  year    = {1964}
}
@article{Fischler1981RANSAC,
  author  = {Fischler, Martin A. and Bolles, Robert C.},
  title   = {Random Sample Consensus: A Paradigm for Model Fitting},
  journal = {Communications of the ACM},
  volume  = {24},
  number  = {6},
  year    = {1981}
}
@book{Steger2018,
  author    = {Steger, Carsten and Ulrich, Markus and Wiedemann, Christian},
  title     = {Machine Vision Algorithms and Applications},
  publisher = {Wiley-VCH},
  edition   = {2},
  year      = {2018}
}
```

- [ ] **Step 6: 写 `zh\mvbook.css`（工业案例 callout 样式）**

```css
/* 工业案例 callout：与 Quarto 自带 callout 风格一致的自定义块 */
div.industry-case {
  border-left: 4px solid #d97706;
  background: #fff7ed;
  border-radius: 4px;
  padding: 0.6em 1em;
  margin: 1em 0;
}
div.industry-case > .case-title {
  font-weight: 700;
  color: #b45309;
  margin-bottom: 0.4em;
}
.dark div.industry-case { background: #3b2f1e; }
```

章内使用方式（写样章时遵循此格式）：

```markdown
::: {.industry-case}
[工业案例]{.case-title}

（案例正文……）
:::
```

- [ ] **Step 7: 写 9 个 part 文件**，每个内容为一段引言。模板（以 `part_enhancement.qmd` 为例，其余 8 个按 spec 第 5 节的 Part 名与主题替换标题和文字）：

```markdown
# 图像增强 {.unnumbered}

本部分讲解改善图像质量、为后续定位与测量做准备的算法：
空间滤波、阈值分割、形态学、灰度变换、几何变换、频域处理与高级增强。
```

9 个 part 的标题依次：基础 / 成像与标定 / 图像增强 / 定位 / 测量 / 检测 / 识别 / 3D 成像 / 3D 处理。

- [ ] **Step 8: 写 42 个章节占位文件**，统一模板（以 `digital_images.qmd` 为例，标题按 spec 第 5 节目录逐章替换；`{#sec-<文件名>}` 锚与文件名一致）：

```markdown
# 数字图像基础 {#sec-digital_images}

::: {.callout-note}
本章尚未撰写。规划内容见设计文档第 5 节。
:::
```

其中 `spatial_filtering.qmd` 与 `geometric_primitives.qmd` 也先放占位（Task 7/10 重写）。

- [ ] **Step 9: 渲染验证 HTML**

Run: `quarto render E:\openSourceProject\mvbook\zh --to html`
Expected: 成功，`zh\_book\index.html` 存在，侧边栏出现 9 个 Part、42 章。

- [ ] **Step 10: 渲染验证 PDF**

Run: `quarto render E:\openSourceProject\mvbook\zh --to pdf`
Expected: 成功生成 `zh\_book\机器视觉算法——原理与工业实践.pdf`（MiKTeX 首次运行可能自动装包，耐心等待；若 MiKTeX 弹出安装确认导致卡住，先运行 `initexmf --set-config-value [MPM]AutoInstall=1`）。

- [ ] **Step 11: 提交**

```powershell
git -C E:\openSourceProject\mvbook add -A
git -C E:\openSourceProject\mvbook commit -m "feat(zh): Quarto book skeleton with 9 parts / 42 chapter stubs"
```

---

### Task 3: 英文版 Quarto 工程镜像

**Files:**
- Create: `en\_quarto.yml` 及 `en\` 下与 `zh\` 同名的全部 `.qmd`、`mvbook.css`

- [ ] **Step 1: 复制 zh 工程到 en**

```powershell
Copy-Item E:\openSourceProject\mvbook\zh E:\openSourceProject\mvbook\en -Recurse -Exclude _book,.quarto
```

- [ ] **Step 2: 改 `en\_quarto.yml`**：`lang: en`；`title: "Machine Vision Algorithms: Principles and Industrial Practice"`；PDF 段删除 `include-in-header` 的 ctex（英文不需要），`documentclass: scrreprt` 保留。

- [ ] **Step 3: 翻译骨架页**：`index.qmd`（Preface）、`notations.qmd`（Notation）、`references.qmd`（References）、9 个 part 文件标题与引言（Foundations / Imaging and Calibration / Image Enhancement / Locating / Measurement / Inspection / Recognition / 3D Imaging / 3D Processing）、42 个占位章标题用英文（如 `# Digital Image Fundamentals {#sec-digital_images}`，占位 callout 文字 "This chapter has not been written yet."）。锚名保持与中文版一致。

- [ ] **Step 4: 渲染验证**

Run: `quarto render E:\openSourceProject\mvbook\en --to html` 和 `--to pdf`
Expected: 双格式成功。

- [ ] **Step 5: 提交**

```powershell
git -C E:\openSourceProject\mvbook add -A
git -C E:\openSourceProject\mvbook commit -m "feat(en): English book skeleton mirroring zh"
```

---

### Task 4: 构建脚本

**Files:**
- Create: `scripts\build-zh.ps1`、`scripts\build-en.ps1`

- [ ] **Step 1: 写 `scripts\build-zh.ps1`**

```powershell
$ErrorActionPreference = 'Stop'
$root = Split-Path $PSScriptRoot -Parent
quarto render (Join-Path $root 'zh') --to html
quarto render (Join-Path $root 'zh') --to pdf
Write-Host "zh build done -> $root\zh\_book"
```

- [ ] **Step 2: 写 `scripts\build-en.ps1`**

```powershell
$ErrorActionPreference = 'Stop'
$root = Split-Path $PSScriptRoot -Parent
quarto render (Join-Path $root 'en') --to html
quarto render (Join-Path $root 'en') --to pdf
Write-Host "en build done -> $root\en\_book"
```

- [ ] **Step 3: 运行两个脚本验证**

Run: `pwsh E:\openSourceProject\mvbook\scripts\build-zh.ps1`；`pwsh E:\openSourceProject\mvbook\scripts\build-en.ps1`
Expected: 均成功。

- [ ] **Step 4: 提交**

```powershell
git -C E:\openSourceProject\mvbook add scripts
git -C E:\openSourceProject\mvbook commit -m "feat: build scripts for zh/en books"
```

---

### Task 5: C++ 示例基础设施 + SDK 链路冒烟测试

**Files:**
- Create: `code\common\sci_env.ps1`
- Create: `code\smoke\main.cpp`、`code\smoke\build.ps1`

- [ ] **Step 1: 写 `code\common\sci_env.ps1`（公共编译/运行函数）**

```powershell
# 公共：SciVision SDK 路径与编译函数
$script:SDK = 'G:\SciVisionSDK'
$script:VsDevCmd = 'C:\Program Files\Microsoft Visual Studio\2022\Community\Common7\Tools\VsDevCmd.bat'

function Build-SciExample {
    param(
        [Parameter(Mandatory)] [string]$SrcDir,     # 含 main.cpp 的目录
        [Parameter(Mandatory)] [string[]]$Libs      # 如 @('SciData.lib','SciSvFilter.lib')
    )
    $out = Join-Path $SrcDir 'out'
    New-Item -ItemType Directory -Force $out | Out-Null
    $libArgs = $Libs -join ' '
    $cmd = "`"$script:VsDevCmd`" -arch=amd64 -no_logo && " +
           "cl /nologo /EHsc /MD /utf-8 /I `"$script:SDK\h`" `"$SrcDir\main.cpp`" " +
           "/Fo`"$out\\`" /Fe`"$out\demo.exe`" " +
           "/link /LIBPATH:`"$script:SDK\lib\x64`" $libArgs"
    cmd /c $cmd
    if ($LASTEXITCODE -ne 0) { throw "compile failed" }
    return Join-Path $out 'demo.exe'
}

function Invoke-SciExample {
    param([Parameter(Mandatory)] [string]$Exe, [string[]]$Args = @())
    $env:PATH = "$script:SDK\bin\x64;$env:PATH"
    & $Exe @Args
    if ($LASTEXITCODE -ne 0) { throw "run failed ($LASTEXITCODE)" }
}
```

- [ ] **Step 2: 写冒烟测试 `code\smoke\main.cpp`**（验证编译、链接、运行、读图、滤波、存图全链路）

```cpp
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
```

- [ ] **Step 3: 写 `code\smoke\build.ps1`**

```powershell
$ErrorActionPreference = 'Stop'
. (Join-Path (Split-Path $PSScriptRoot -Parent) 'common\sci_env.ps1')
$exe = Build-SciExample -SrcDir $PSScriptRoot -Libs @('SciData.lib','SciSvFilter.lib')
Push-Location $PSScriptRoot
try { Invoke-SciExample -Exe $exe } finally { Pop-Location }
```

- [ ] **Step 4: 编译并运行**

Run: `pwsh E:\openSourceProject\mvbook\code\smoke\build.ps1`
Expected: 输出 `Gaussian rc=0` 和 `SMOKE OK`，生成 `code\smoke\out\smoke_gauss.png`。
排错提示：若链接报 unresolved external，按报错符号在 `G:\SciVisionSDK\lib\x64` 里找对应 `.lib` 追加到 `-Libs`（如 `SciBaseUtils.lib`、`SciCore.lib`）；若运行时报找不到 DLL，确认 `Invoke-SciExample` 已把 `bin\x64` 加进 PATH；若 `SciImage` 构造的 step 含义有歧义（按字节行距），对 8U 单通道图 step=W 正确。

- [ ] **Step 5: 提交**

```powershell
git -C E:\openSourceProject\mvbook add code
git -C E:\openSourceProject\mvbook commit -m "feat(code): C++ build infra + SciVision SDK smoke test"
```

---

### Task 6: 第 6 章示例程序（空间滤波）

**Files:**
- Create: `code\spatial_filtering\main.cpp`、`code\spatial_filtering\build.ps1`
- Output: `figures\spatial_filtering\*.png`（8 张图，供 zh/en 章节共用）

- [ ] **Step 1: 写 `main.cpp`**：合成测试图（含平坦区、阶跃边缘、细线条），分别加高斯噪声与椒盐噪声，跑 Mean/Gaussian/Median/Bilateral 并保存对比图。

```cpp
#include "SciData.h"
#include "SciSvFilter.h"
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>

static const int W = 480, H = 360;

// 合成场景：亮背景 + 暗矩形（阶跃边缘）+ 一条 2px 细亮线
static std::vector<unsigned char> makeScene() {
    std::vector<unsigned char> img(W * H, 180);
    for (int r = 100; r < 260; ++r)
        for (int c = 120; c < 360; ++c) img[r * W + c] = 60;
    for (int r = 40; r < 42; ++r)
        for (int c = 20; c < 460; ++c) img[r * W + c] = 250;
    return img;
}

static std::vector<unsigned char> addGaussianNoise(const std::vector<unsigned char>& src, double sigma) {
    std::mt19937 rng(42);
    std::normal_distribution<double> n(0.0, sigma);
    auto out = src;
    for (auto& p : out) {
        int v = (int)(p + n(rng) + 0.5);
        p = (unsigned char)(v < 0 ? 0 : (v > 255 ? 255 : v));
    }
    return out;
}

static std::vector<unsigned char> addSaltPepper(const std::vector<unsigned char>& src, double ratio) {
    std::mt19937 rng(7);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    auto out = src;
    for (auto& p : out) {
        double x = u(rng);
        if (x < ratio / 2) p = 0;
        else if (x < ratio) p = 255;
    }
    return out;
}

static void save(const std::vector<unsigned char>& buf, const char* name) {
    std::vector<unsigned char> copy = buf;          // SciImage 不持有内存时的安全做法
    SciImage img(copy.data(), W, H, W, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\spatial_filtering\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

static void runFilter(SciImage& src, const char* tag) {
    SciROI roi;
    SciPoint tl(0, 0), br(W - 1, H - 1);
    roi.GenRect1(tl, br);
    SCIMV::SciSvFilter f;
    SciImage dst;
    char path[512];
    long rc;

    rc = f.Mean(src, roi, &dst, 5, 5);
    std::printf("Mean(%s) rc=%ld\n", tag, rc); if (rc) std::exit(1);
    std::snprintf(path, sizeof(path), "..\\..\\figures\\spatial_filtering\\%s_mean5.png", tag);
    dst.SaveImage(path);

    rc = f.Gaussian(src, roi, &dst, 5, 5, 1.2, 1.2);
    std::printf("Gauss(%s) rc=%ld\n", tag, rc); if (rc) std::exit(1);
    std::snprintf(path, sizeof(path), "..\\..\\figures\\spatial_filtering\\%s_gauss5.png", tag);
    dst.SaveImage(path);

    rc = f.Median(src, roi, &dst, 5, 5);
    std::printf("Median(%s) rc=%ld\n", tag, rc); if (rc) std::exit(1);
    std::snprintf(path, sizeof(path), "..\\..\\figures\\spatial_filtering\\%s_median5.png", tag);
    dst.SaveImage(path);

    rc = f.Bilateral(src, roi, &dst, 9, 3.0, 30.0);
    std::printf("Bilateral(%s) rc=%ld\n", tag, rc); if (rc) std::exit(1);
    std::snprintf(path, sizeof(path), "..\\..\\figures\\spatial_filtering\\%s_bilateral.png", tag);
    dst.SaveImage(path);
}

int main() {
    auto clean = makeScene();
    auto gauss = addGaussianNoise(clean, 18.0);
    auto sp    = addSaltPepper(clean, 0.04);

    save(clean, "clean");
    save(gauss, "noisy_gauss");
    save(sp,    "noisy_sp");

    SciImage imgG(gauss.data(), W, H, W, 1, SCI_IMAGE_8U);
    SciImage imgS(sp.data(),    W, H, W, 1, SCI_IMAGE_8U);
    runFilter(imgG, "gnoise");
    runFilter(imgS, "spnoise");
    std::printf("CH06 EXAMPLE OK\n");
    return 0;
}
```

- [ ] **Step 2: 写 `code\spatial_filtering\build.ps1`**

```powershell
$ErrorActionPreference = 'Stop'
. (Join-Path (Split-Path $PSScriptRoot -Parent) 'common\sci_env.ps1')
$figDir = Join-Path (Split-Path (Split-Path $PSScriptRoot -Parent) -Parent) 'figures\spatial_filtering'
New-Item -ItemType Directory -Force $figDir | Out-Null
$exe = Build-SciExample -SrcDir $PSScriptRoot -Libs @('SciData.lib','SciSvFilter.lib')
Push-Location $PSScriptRoot
try { Invoke-SciExample -Exe $exe } finally { Pop-Location }
```

- [ ] **Step 3: 编译运行**

Run: `pwsh E:\openSourceProject\mvbook\code\spatial_filtering\build.ps1`
Expected: 打印 8 个 `rc=0` 与 `CH06 EXAMPLE OK`；`figures\spatial_filtering\` 生成 11 张 png（clean、2 张噪声图、2 组 × 4 种滤波）。

- [ ] **Step 4: 人工查看图片**（用 Read 工具打开几张 png 确认内容合理：椒盐噪声下中值明显优于均值；双边滤波边缘保持）。

- [ ] **Step 5: 提交**

```powershell
git -C E:\openSourceProject\mvbook add code figures
git -C E:\openSourceProject\mvbook commit -m "feat(ch06): spatial filtering C++ example and result figures"
```

---

### Task 7: 第 6 章中文样章正文

**Files:**
- Modify: `zh\spatial_filtering.qmd`（替换占位内容为完整章节）

- [ ] **Step 1: 撰写正文**。要求与结构（写作时对照模板 `E:\openSourceProject\visionBook\visionbook\blurring_2.qmd` 的形态——margin 注释、`@fig-` 引用、多图 layout）：

1. `# 空间滤波 {#sec-spatial_filtering}`
2. **开篇导语**：产线图像为何有噪声（传感器噪声、照明波动），滤波是定位/测量前的第一步；引用 `@fig-sf-noise` 展示 clean/noisy 对比。
3. **图像噪声模型**：高斯噪声 $g[n,m]=f[n,m]+\eta$，$\eta\sim\mathcal N(0,\sigma^2)$；椒盐噪声定义。
4. **线性滤波与卷积**：卷积定义式
   $$g[n,m]=\sum_{k,l} f[n-k,m-l]\,h[k,l]$$
   均值滤波核、归一化（DC 增益=1）；高斯核
   $$h[n,m]=\frac{1}{2\pi\sigma^2}\exp\!\Big(-\frac{n^2+m^2}{2\sigma^2}\Big)$$
   可分离性与计算量（margin 注释：$O(k^2)\to O(2k)$）。
5. **非线性滤波**：中值滤波（伪代码块，用 fenced code 标 `pseudocode` 或普通代码块）；双边滤波公式
   $$g[\mathbf p]=\frac{1}{W_{\mathbf p}}\sum_{\mathbf q\in S} G_{\sigma_s}(\|\mathbf p-\mathbf q\|)\,G_{\sigma_r}(|f[\mathbf p]-f[\mathbf q]|)\,f[\mathbf q]$$
   引用 [@Tomasi1998Bilateral]。
6. **实验对比**：两组图（高斯噪声组、椒盐组）各一个 `layout-ncol=2` 多图 figure，图片路径 `../figures/spatial_filtering/xxx.png`；正文分析：均值 vs 高斯（振铃/各向异性）、中值对椒盐的压倒性优势、双边的边缘保持。
7. **SciVision 实现**：嵌入 `code/spatial_filtering/main.cpp` 的关键片段（`runFilter` 函数，用 ```` ```cpp ```` 块），说明 `SciSvFilter` 四个接口的参数含义（kernelSize、sigma、space_sigma/color_sigma）。
8. **工业案例 callout**（用 Task 2 Step 6 的 `.industry-case` 语法）：素材取自 SDK 手册 5.1 节（`G:\SciVisionSDK\latex\SciVision_3280.tex` 中搜 `Median\}` 或 `双边` 定位）。案例主题：金属件划痕检测的预处理——为何选中值而非高斯（保边），核尺寸过大导致细划痕被抹掉的陷阱；引出参数经验：核尺寸 ≈ 噪声颗粒的 2–3 倍且小于最小缺陷宽度。
9. **小结与延伸阅读**：要点 4 条；引用 [@Steger2018]。

- [ ] **Step 2: 渲染验证**

Run: `quarto render E:\openSourceProject\mvbook\zh --to html`，再 `--to pdf`
Expected: 无错误、无 missing cross-reference 警告；打开 `zh\_book\spatial_filtering.html` 人工检查图片显示、公式、callout 样式。

- [ ] **Step 3: 提交**

```powershell
git -C E:\openSourceProject\mvbook add zh references
git -C E:\openSourceProject\mvbook commit -m "feat(zh/ch06): spatial filtering chapter"
```

---

### Task 8: 第 6 章英文版

**Files:**
- Modify: `en\spatial_filtering.qmd`

- [ ] **Step 1: 按 zh 版逐节翻译**（标题 "Spatial Filtering"，锚 `{#sec-spatial_filtering}` 不变，图片路径相同，公式相同，callout 标题用 "Industry Case"）。术语对照：滤波 filtering、核 kernel、椒盐噪声 salt-and-pepper noise、保边 edge-preserving。
- [ ] **Step 2: 渲染验证**

Run: `quarto render E:\openSourceProject\mvbook\en --to html`，再 `--to pdf`
Expected: 成功。

- [ ] **Step 3: 提交**

```powershell
git -C E:\openSourceProject\mvbook add en
git -C E:\openSourceProject\mvbook commit -m "feat(en/ch06): spatial filtering chapter (English)"
```

---

### Task 9: 第 14 章示例程序（几何基元检测：找点/找线/找圆）

**Files:**
- Create: `code\geometric_primitives\main.cpp`、`build.ps1`
- Output: `figures\geometric_primitives\*.png`

- [ ] **Step 1: 写 `main.cpp`**：合成"零件"图（亮背景、暗矩形件产生直线边缘 + 暗圆孔），加噪声与边缘毛刺（异常点源），用 `LinePointsLocator` 提取边缘点 → `FitLine`（最小二乘 vs Huber 对比 RMSE）→ `EllipseLocator` 找圆；把边缘点/有效点/剔除点画到结果图上保存。

```cpp
#include "SciData.h"
#include "SciSvLineLocator.h"
#include "SciSvEllipseLocator.h"
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>

static const int W = 640, H = 480;

// 暗矩形件（左边缘 x=160，带毛刺）+ 暗圆孔（圆心 (430,240) 半径 70）
static std::vector<unsigned char> makeScene() {
    std::vector<unsigned char> img(W * H, 200);
    std::mt19937 rng(3);
    std::normal_distribution<double> burr(0.0, 1.2);
    for (int r = 60; r < 420; ++r) {
        int edge = 160 + (int)(burr(rng) + 0.5);      // 边缘微小起伏
        if (r > 180 && r < 200) edge += 12;            // 一段毛刺（异常点源）
        for (int c = edge; c < 620; ++c) img[r * W + c] = 70;
    }
    for (int r = 0; r < H; ++r)
        for (int c = 0; c < W; ++c) {
            double dx = c - 430.0, dy = r - 240.0;
            if (dx * dx + dy * dy < 70.0 * 70.0) img[r * W + c] = 200; // 孔露出背景亮度
        }
    std::normal_distribution<double> noise(0.0, 8.0);
    for (auto& p : img) {
        int v = (int)(p + noise(rng) + 0.5);
        p = (unsigned char)(v < 0 ? 0 : (v > 255 ? 255 : v));
    }
    return img;
}

static void drawCross(std::vector<unsigned char>& buf, double x, double y, unsigned char v) {
    int cx = (int)(x + 0.5), cy = (int)(y + 0.5);
    for (int d = -3; d <= 3; ++d) {
        if (cx + d >= 0 && cx + d < W && cy >= 0 && cy < H) buf[cy * W + cx + d] = v;
        if (cy + d >= 0 && cy + d < H && cx >= 0 && cx < W) buf[(cy + d) * W + cx] = v;
    }
}

static void saveWithPoints(std::vector<unsigned char> base, SciPointArray& pts,
                           unsigned char v, const char* name) {
    for (int i = 0; i < pts.Length(); ++i) drawCross(base, pts[i].x, pts[i].y, v);
    SciImage img(base.data(), W, H, W, 1, SCI_IMAGE_8U);
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\geometric_primitives\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); std::exit(2); }
}

int main() {
    auto buf = makeScene();
    {
        std::vector<unsigned char> c = buf;
        SciImage img(c.data(), W, H, W, 1, SCI_IMAGE_8U);
        img.SaveImage("..\\..\\figures\\geometric_primitives\\scene.png");
    }
    SciImage src(buf.data(), W, H, W, 1, SCI_IMAGE_8U);
    SciRegion emptyRegion;

    // --- 找线：ROI 横跨左边缘，从左到右扫描 ---
    SciROI lineROI;
    SciPoint lineTL(100, 70), lineBR(240, 410);
    lineROI.GenRect1(lineTL, lineBR);
    SCIMV::SciSvLineLocator lineLoc;
    SciPointArray edgePts;
    long rc = lineLoc.LinePointsLocator(src, lineROI, emptyRegion,
        /*strengthThresh*/ 25, /*direction 左->右*/ 2, /*polarity 白->黑*/ 1,
        /*edgeWidth*/ 3, /*projectWidth*/ 5, /*edgeType 最佳*/ 2,
        /*searchLineCount*/ 60, /*findPointType 一阶导*/ 1, &edgePts);
    std::printf("LinePointsLocator rc=%ld pts=%d\n", rc, edgePts.Length());
    if (rc != 0 || edgePts.Length() < 10) return 1;
    saveWithPoints(buf, edgePts, 255, "line_edge_points");

    SciOverlay lineLSQ, lineHuber;
    float rmseLSQ = 0, rmseHuber = 0;
    rc = lineLoc.FitLine(edgePts, /*fitMethod LSQ*/ 0, 10, 5, 0, 0, &lineLSQ, &rmseLSQ, NULL);
    std::printf("FitLine LSQ rc=%ld RMSE=%.3f\n", rc, rmseLSQ);
    if (rc != 0) return 1;
    rc = lineLoc.FitLine(edgePts, /*fitMethod Huber*/ 1, 10, 5, 0, 0, &lineHuber, &rmseHuber, NULL);
    std::printf("FitLine Huber rc=%ld RMSE=%.3f\n", rc, rmseHuber);
    if (rc != 0) return 1;

    // --- 找圆：圆形 ROI 罩住孔 ---
    SciROI circleROI;
    SciPoint center(430, 240);
    circleROI.GenCircle(center, 95);
    SCIMV::SciSvEllipseLocator circleLoc;
    SciOverlay circleShape;
    SciPointArray circlePts, circleEffect, circleReject;
    rc = circleLoc.EllipseLocator(src, circleROI, emptyRegion, /*isEllipse*/ false,
        /*strengthThresh*/ 25, /*direction 顺时针*/ 0, /*polarity*/ 2,
        /*edgeWidth*/ 3, /*projectWidth*/ 5, /*edgeType*/ 2, /*fitMethod Huber*/ 1,
        /*searchLineCount*/ 48, /*rejectRatio*/ 10, /*rejectDist*/ 5,
        /*expectRadius*/ 70, /*radiusRange*/ 25,
        &circleShape, &circlePts, &circleEffect, &circleReject);
    std::printf("EllipseLocator rc=%ld pts=%d effect=%d reject=%d\n",
                rc, circlePts.Length(), circleEffect.Length(), circleReject.Length());
    if (rc != 0) return 1;
    saveWithPoints(buf, circlePts, 255, "circle_edge_points");
    saveWithPoints(buf, circleReject, 0, "circle_reject_points");

    std::printf("CH14 EXAMPLE OK (LSQ RMSE=%.3f vs Huber RMSE=%.3f)\n", rmseLSQ, rmseHuber);
    return 0;
}
```

- [ ] **Step 2: 写 `code\geometric_primitives\build.ps1`**（缺符号按 Task 5 Step 4 的排错提示补 lib）

```powershell
$ErrorActionPreference = 'Stop'
. (Join-Path (Split-Path $PSScriptRoot -Parent) 'common\sci_env.ps1')
$figDir = Join-Path (Split-Path (Split-Path $PSScriptRoot -Parent) -Parent) 'figures\geometric_primitives'
New-Item -ItemType Directory -Force $figDir | Out-Null
$exe = Build-SciExample -SrcDir $PSScriptRoot -Libs @('SciData.lib','SciSvLineLocator.lib','SciSvEllipseLocator.lib')
Push-Location $PSScriptRoot
try { Invoke-SciExample -Exe $exe } finally { Pop-Location }
```

- [ ] **Step 3: 编译运行**

Run: `pwsh E:\openSourceProject\mvbook\code\geometric_primitives\build.ps1`
Expected: 各 `rc=0`，`pts` 数量 ≥ 40，`CH14 EXAMPLE OK` 且 Huber RMSE < LSQ RMSE（毛刺段被降权/剔除）；`figures\geometric_primitives\` 生成 4 张 png。
排错提示：若 `LinePointsLocator` 找不到点，把 `strengthThresh` 降到 15 或 `polarity` 改 2；若 EllipseLocator 对圆 ROI 报参数错误，改用 `GenTorus(中心, 内径45, 外径95)` 圆环 ROI 或 `GenRect1` 矩形 ROI 罩住整孔再试。

- [ ] **Step 4: 人工查看图片**（边缘点应贴合矩形左边缘与圆孔轮廓；剔除点集中在毛刺段）。

- [ ] **Step 5: 提交**

```powershell
git -C E:\openSourceProject\mvbook add code figures
git -C E:\openSourceProject\mvbook commit -m "feat(ch14): geometric primitives C++ example (line/circle locating)"
```

---

### Task 10: 第 14 章中文样章正文

**Files:**
- Modify: `zh\geometric_primitives.qmd`

- [ ] **Step 1: 撰写正文**。结构：

1. `# 几何基元检测 {#sec-geometric_primitives}`
2. **开篇导语**：工业定位的核心问题——在 ROI 内以亚像素精度找到点、直线、圆；引 `@fig-gp-scene`（scene.png）。
3. **边缘点提取（找点）**：搜索线机制（ROI 内布设 N 条搜索线 → 沿线灰度剖面 → 投影平均抑噪 → 一阶导数极值定位边缘）；亚像素插值（抛物线拟合极值点）公式：
   $$\delta = \frac{g_{-1}-g_{+1}}{2(g_{-1}-2g_0+g_{+1})}$$
   关键参数语义（来自 SDK 手册 6.1/6.2 节的参数表，重写为原理性解释）：边缘强度阈值、极性（黑→白/白→黑）、边缘宽度、投影宽度、边缘类型（第一条/最后一条/最佳）。
4. **直线拟合**：最小二乘及其对异常点的敏感性（公式：点到直线距离平方和最小化）；稳健拟合——Huber 加权 [@Huber1964]
   $$w(r)=\begin{cases}1 & |r|\le k\\ k/|r| & |r|>k\end{cases}$$
   迭代重加权（IRLS）伪代码块；剔除比例/剔除距离参数的含义；与 RANSAC [@Fischler1981RANSAC] 的关系（margin 注释）。
5. **圆/椭圆拟合**：径向搜索线布设；代数拟合 vs 几何拟合，期望半径与半径容差的作用。
6. **实验**：`line_edge_points.png`、`circle_edge_points.png`、`circle_reject_points.png` 多图 figure；正文给出实测 RMSE 对比（运行 Task 9 时的实际数字），解释毛刺段为何被 Huber 降权。
7. **SciVision 实现**：嵌入 main.cpp 中 `LinePointsLocator`→`FitLine` 与 `EllipseLocator` 调用片段，逐参数注释。
8. **工业案例 callout**：素材取自 SDK 手册 6.2 找直线一节。主题：电池极片边缘定位——搜索线数量与节拍的权衡（数量↑精度↑但耗时↑）、毛边工件必须用 Huber/局部拟合、edgeType 选"最佳边缘"防止油污假边缘。
9. **小结与延伸阅读**：[@Steger2018] 第 3 章。

- [ ] **Step 2: 渲染验证**（同 Task 7 Step 2，HTML+PDF）。

- [ ] **Step 3: 提交**

```powershell
git -C E:\openSourceProject\mvbook add zh
git -C E:\openSourceProject\mvbook commit -m "feat(zh/ch14): geometric primitives chapter"
```

---

### Task 11: 第 14 章英文版

**Files:**
- Modify: `en\geometric_primitives.qmd`

- [ ] **Step 1: 翻译**（标题 "Detecting Geometric Primitives"；术语：搜索线 search line、边缘极性 edge polarity、稳健拟合 robust fitting、剔除 outlier rejection）。
- [ ] **Step 2: 渲染验证**（en HTML+PDF）。
- [ ] **Step 3: 提交**

```powershell
git -C E:\openSourceProject\mvbook add en
git -C E:\openSourceProject\mvbook commit -m "feat(en/ch14): geometric primitives chapter (English)"
```

---

### Task 12: 全量构建与收尾验证

- [ ] **Step 1: 跑两个构建脚本**

Run: `pwsh scripts\build-zh.ps1`；`pwsh scripts\build-en.ps1`
Expected: 4 个产物（zh/en × HTML/PDF）全部成功，无 unresolved crossref / missing citation 警告。

- [ ] **Step 2: 验收检查清单**（对照 spec 第 8 节）
  - zh/en HTML 侧边栏 9 Part / 42 章齐全，两个样章完整可读；
  - 样章内公式、伪代码、cpp 代码块、工业案例 callout、参考文献全部正常渲染；
  - PDF 中文无乱码（ctex 生效）、图片清晰；
  - `code\smoke`、`code\spatial_filtering`、`code\geometric_primitives` 三个 build.ps1 可重复运行成功。

- [ ] **Step 3: 最终提交**

```powershell
git -C E:\openSourceProject\mvbook add -A
git -C E:\openSourceProject\mvbook commit -m "chore: phase 1 complete - bilingual skeleton + two sample chapters"
```


---

## 执行后记（Phase 2 计划者请读）

1. 图片引用约定已变更：章节内用项目内路径 `figures/<章名>/x.png`（非计划正文中的 `../figures/`）；构建脚本先运行 `scripts/sync-figures.ps1` 把根目录 `figures/` 镜像进 `zh/figures/`、`en/figures/`（两者已 gitignore）。
2. Task 9 预期中"用 SDK dstRMSE 对比 LSQ/Huber"不可行：该版本 SDK 在 fitMethod=1（Huber）时 dstRMSE 输出 NaN。实际做法：从 FitLine 的距离数组输出自算统一内点 RMSE（|d|≤5px），并在 LSQ 侧用 rejectRatio=1/rejectDist=20 关闭剔除以展示拉偏。见 `code/geometric_primitives/main.cpp` 与第 14 章正文。
3. 其他坑：SciROI 用 Gen* 系列方法；PS1 文件必须 UTF-8 带 BOM；SDK PNG 编码字节级不确定（重跑后 `git restore figures`）；MiKTeX 默认包仓库不可达会让 xelatex 挂死，本机已切换 TUNA 镜像并开 AutoInstall。
