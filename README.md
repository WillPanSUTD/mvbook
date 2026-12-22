# 机器视觉算法——原理与工业实践
# Machine Vision Algorithms: Principles and Industrial Practice

> A trilingual (Chinese / English / Japanese) open-source algorithm-principles textbook on industrial machine vision,
> built with [Quarto](https://quarto.org).
> **42 chapters · 9 parts · HTML + PDF output · runnable SciVision SDK C++ examples**
>
> **Read Online & Download PDF:**
> [English](https://willpan.xyz/book/en/) ([PDF](https://willpan.xyz/book/machine-vision-algorithms-en.pdf)) ·
> [中文](https://willpan.xyz/book/zh/) ([PDF](https://willpan.xyz/book/machine-vision-algorithms-zh.pdf)) ·
> [日本語](https://willpan.xyz/book/ja/) ([PDF](https://willpan.xyz/book/machine-vision-algorithms-ja.pdf)) ·
> [Language Chooser](https://willpan.xyz/book/)

---

## Introduction

工业机器视觉是现代制造业的眼睛——它在毫秒内完成人眼无法实现的精度与速度。
本书系统讲解工业机器视觉的**算法原理**：从成像物理、图像增强、定位与测量、检测与识别，
到全系列三维视觉。每章先讲直觉与数学，配伪代码与可运行的 SciVision SDK C++ 示例，
并以「工业案例」callout 呈现真实产线场景中的参数经验。

Industrial machine vision is the eye of modern manufacturing — achieving precision and speed
impossible for human inspection. This book systematically covers the **algorithmic principles**
of industrial machine vision: from imaging physics, image enhancement, locating and measurement,
inspection and recognition, to the full suite of 3D vision. Each chapter leads with intuition
and mathematics, accompanied by pseudocode and runnable SciVision SDK C++ examples, and
presents "Industry Case" callouts with real parameter experience from production lines.

**Positioning:** Algorithm-principles textbook (not an API manual). Principles are written
to be readable independent of any specific SDK.

**Audience:** Industrial vision engineers, graduate students in computer vision and
mechatronics.

---

## Table of Contents

### Part I — Foundations（基础）
| # | Chapter | File |
|---|---------|------|
| 1 | Digital Images — sampling, quantisation, colour spaces, image data structures | `digital_images` |
| 2 | Mathematical Preliminaries — linear algebra, least-squares fitting, probability | `math_preliminaries` |

### Part II — Imaging and Calibration（成像与标定）
| # | Chapter | File |
|---|---------|------|
| 3 | Cameras and Lenses — imaging model, depth of field, telecentric, focus scoring | `cameras_and_lenses` |
| 4 | Illumination — lighting modes, light calibration, radiometric self-calibration | `illumination` |
| 5 | Camera Calibration — distortion model, calibration algorithm, hand-eye calibration | `camera_calibration` |

### Part III — Image Enhancement（图像增强）
| # | Chapter | File |
|---|---------|------|
| 6 | Spatial Filtering — mean / Gaussian / median / bilateral | `spatial_filtering` |
| 7 | Thresholding — global / adaptive / Otsu / colour binarisation | `thresholding` |
| 8 | Morphology — erosion, dilation, opening, closing, top-hat | `morphology` |
| 9 | Grey Transforms and Histograms — brightness, LUT, histogram equalisation | `gray_transforms_histograms` |
| 10 | Geometric Transforms — rotation, sampling, mirror, crop, stitching | `geometric_transforms` |
| 11 | Fourier and Frequency Domain — FFT, low/high-pass, periodic-noise removal | `fourier` |
| 12 | Advanced Enhancement — edge enhancement, shading correction, HDR fusion | `advanced_enhancement` |

### Part IV — Locating（定位）
| # | Chapter | File |
|---|---------|------|
| 13 | Edge Detection — gradient operators, Canny, sub-pixel edges | `edge_detection` |
| 14 | Geometric Primitive Detection — find point / line / circle, robust fitting | `geometric_primitives` |
| 15 | Hough Transform — Hough lines and circles, parameter-space visualisation | `hough_transform` |
| 16 | Template Matching — NCC, pyramid acceleration | `template_matching` |
| 17 | Shape Matching — contour matching, scale-invariant shape matching | `shape_matching` |
| 18 | Feature and Colour Matching | `feature_color_matching` |
| 19 | ROI Generation and Fixturing — position correction, coordinate transform | `roi_and_fixturing` |

### Part V — Measurement（测量）
| # | Chapter | File |
|---|---------|------|
| 20 | Caliper Measurement — edge-pair width, sub-pixel repeatability | `caliper_measurement` |
| 21 | Geometric Measurement — distance, angle, roundness, least-squares vs Chebyshev fitting | `geometric_measurement` |
| 22 | Intensity, Colour and Gap Measurement | `intensity_color_gap_measurement` |

### Part VI — Inspection（检测）
| # | Chapter | File |
|---|---------|------|
| 23 | Blob Analysis — connected-component extraction and feature filtering | `blob_analysis` |
| 24 | Contour Analysis — extraction, features, operations, contour contrast | `contour_analysis` |
| 25 | Shape Features — skeleton, grey-level features, corner extraction | `shape_features` |
| 26 | Defect Detection — variation model, edge defects, contour defects | `defect_detection` |

### Part VII — Recognition（识别）
| # | Chapter | File |
|---|---------|------|
| 27 | Barcodes — 1D/2D code principles, decoding algorithms, Data Matrix ECC200 | `barcodes` |
| 28 | OCR — character segmentation, recognition pipeline | `ocr` |
| 29 | Classical Classifiers — KNN / MLP / SVM, feature-set design | `classical_classifiers` |

### Part VIII — 3D Imaging（3D 成像）
| # | Chapter | File |
|---|---------|------|
| 30 | 3D Imaging Overview — technology comparison and selection guide | `3d_imaging_overview` |
| 31 | Stereo Vision — epipolar geometry, block matching, disparity-to-depth | `stereo_vision` |
| 32 | Structured Light — fringe projection, phase-shift decoding, phase unwrapping | `structured_light` |
| 33 | Laser Triangulation — laser-line extraction, height-profile reconstruction | `laser_triangulation` |
| 34 | Photometric Stereo — 4-source normal estimation, albedo and curvature | `photometric_stereo` |
| 35 | Deflectometry (PMD) — specular surface slope integration, fringe reflection | `deflectometry` |
| 36 | Confocal and Focus-Variation — focus stack → height map, sub-pixel parabola fit | `confocal_focus_variation` |

### Part IX — 3D Processing（3D 处理）
| # | Chapter | File |
|---|---------|------|
| 37 | Point Cloud Basics — range image, point cloud, kd-tree, SOR noise removal | `point_cloud_basics` |
| 38 | Point Cloud Preprocessing — 3D filtering, sampling, morphology, thresholding | `point_cloud_preprocessing` |
| 39 | ICP Registration — point-to-point / point-to-plane ICP, Kabsch SVD | `icp_registration` |
| 40 | 3D Matching — PCA coarse alignment, PPF descriptor matching | `3d_matching` |
| 41 | 3D Measurement — surface measurement, geometry fitting, GD&T (flatness, parallelism) | `3d_measurement` |
| 42 | 3D Inspection — 3D profile measurement, height-deviation inspection | `3d_inspection` |

---

## Chapter Anatomy

Every chapter follows the same structure:

1. **Motivating lead** — one or two paragraphs stating the industrial problem, with a lead figure.
2. **Principles** — intuition-first, then mathematics; numbered equations; pseudocode blocks.
3. **Experiment** — real numbers produced by compiling and running `code/<chapter>/main.cpp`; no fabricated results.
4. **SciVision Implementation** — key code snippets from the companion example, with per-parameter explanation.
5. **Industry Case** callout — 150–250 words on real production-line parameter choices and pitfalls.
6. **Summary** — 4–5 bullet take-aways and extended reading references.

---

## Prerequisites

### Build tools
| Tool | Version | Purpose |
|------|---------|---------|
| [Quarto](https://quarto.org/docs/download/) | ≥ 1.4 | Book rendering (HTML + PDF) |
| [MiKTeX](https://miktex.org/) | current | XeLaTeX PDF (Chinese version) |
| Visual Studio 2022 | with C++ workload | Compiling C++ examples |
| PowerShell | ≥ 7 | Build scripts |

### SDK (required for code examples)
- **SciVision SDK** (configured via `$env:SCIVISION_SDK`, defaulting to `G:\SciVisionSDK\sdk\` or `G:\SciVisionSDK\`):
  - Headers: `<SDK>\h\`
  - Import libraries: `<SDK>\lib\x64\`
  - DLLs (automatically prepended to `PATH` by `sci_env.ps1`): `<SDK>\bin\x64\`

The book text and HTML output are readable without the SDK; examples only need it to recompile.

---

## Project Structure

```
mvbook/
├── zh/                     # Chinese Quarto book
│   ├── _quarto.yml
│   ├── index.qmd           # Preface
│   ├── part_*.qmd          # Part dividers
│   └── <chapter>.qmd       # 42 chapter files
├── en/                     # English Quarto book (mirror structure)
├── ja/                     # Japanese Quarto book (mirror structure)
├── figures/                # Shared figures (zh/, en/, and ja/ all reference these)
│   └── <chapter>/          # Per-chapter sub-directories
├── code/                   # SciVision SDK C++ examples
│   ├── common/
│   │   └── sci_env.ps1     # Shared build helpers (Build-SciExample, Invoke-SciExample)
│   └── <chapter>/
│       ├── main.cpp
│       ├── build.ps1
│       └── sample/         # Self-contained industrial sample images (where used)
├── references/
│   └── all.bib             # Shared BibTeX database
└── scripts/
    ├── build-zh.ps1        # Full Chinese build (HTML + PDF)
    ├── build-en.ps1        # Full English build (HTML + PDF)
    ├── build-ja.ps1        # Full Japanese build (HTML + PDF)
    ├── sync-figures.ps1    # Mirror figures/ into zh/, en/, and ja/
    └── deploy-homepage.ps1 # Render all 3 editions and deploy to homepage static/book/
```

---

## Building the Book

### HTML + PDF (recommended)

```powershell
# Chinese version   →  zh/_book/
pwsh scripts/build-zh.ps1

# English version   →  en/_book/
pwsh scripts/build-en.ps1

# Japanese version  →  ja/_book/
pwsh scripts/build-ja.ps1
```

Each script runs `sync-figures` then `quarto render`, producing both an HTML website and a PDF.

### HTML only (faster iteration)

```powershell
# sync figures first, then render
pwsh scripts/sync-figures.ps1
quarto render zh --to html
quarto render en --to html
quarto render ja --to html
```

---

## Running the Code Examples

Each chapter's example lives in `code/<chapter>/`. To build and run one example:

```powershell
cd code/spatial_filtering
pwsh build.ps1
```

The script uses helpers from `code/common/sci_env.ps1`:
- `Build-SciExample` — calls `VsDevCmd.bat` + `cl.exe`, links the SDK libraries automatically.
- `Invoke-SciExample` — runs the compiled exe and prints stdout/stderr.

All examples:
- Fix the random seed for reproducibility.
- Check every SDK return code.
- Write output images to `figures/<chapter>/` so they are picked up by the book renderer.

> **Note:** Some SDK modules are inert or crash-prone on this SDK version.
> Every chapter documents the exact behaviour observed and falls back to
> a hand-written reference implementation where needed.
> See `docs/CONVENTIONS.md` for the complete per-module status table.

---

## Known SDK Behaviour

A representative subset of documented quirks (full list in `docs/CONVENTIONS.md`):

- **`SciSvFilter::Gaussian`** corrupts the rightmost 1–2 columns regardless of ROI — copy adjacent columns to patch.
- **`SciSvPhaseMeasure::DecodePatterns`** silently returns empty output; phase decoding is hand-written (atan2 + dual-frequency unwrapping) in ch32.
- **`SciSv3DLaserTriangle`** crashes 0xC0000005 on all entry points; laser-line extraction is hand-written (CoG / Gaussian fit) in ch33.
- **`SciSv3DClean::SORFILTER`** crashes 0xC0000409; SOR filtering is hand-written in ch37.
- **`SciSv3DGDTTools`** — 3D Chebyshev flatness and parallelism return real mm values (unlike the normalised 2D counterpart in ch21).
- **`GenRect1` exclusive endpoint** — full-image ROI must pass `(W, H)`, not `(W-1, H-1)`.

All numbers cited in the book come from actually running the programs; none are fabricated.

---

## Writing Conventions

For contributors or authors extending the book, see **`docs/CONVENTIONS.md`** for:

- Chapter structure rules and anchor naming (`{#sec-*}`, `{#fig-*}`)
- Margin note placement (≥ 2 per chapter)
- Industry Case callout format
- Bilingual rules (Chinese leads; English mirrors all anchors, figure paths, and equations)
- C++ example engineering rules (UTF-8 BOM for `.ps1`, return-code checking, reproducibility)
- Complete SDK quirk list (per-module, with crash codes and workarounds)

---

## Design Documents

| Document | Description |
|----------|-------------|
| `docs/superpowers/specs/2026-06-10-mvbook-design.md` | Approved design spec: scope, TOC, chapter anatomy, build strategy |
| `docs/superpowers/plans/2026-06-10-mvbook-phase1.md` | Phase 1 plan: scaffold + 2 sample chapters |
| `docs/superpowers/plans/2026-06-11-mvbook-phase2-roadmap.md` | Phase 2 roadmap: all 40 remaining chapters, 9 batches |
| `docs/CONVENTIONS.md` | Writing and engineering conventions (required reading before adding any chapter) |

---

## Statistics

| Item | Count |
|------|-------|
| Chinese chapters | 42 / 42 |
| English chapters | 42 / 42 |
| Japanese chapters | 42 / 42 |
| Runnable C++ example projects | 41 |
| Figure directories | 41 |
| Stub chapters | 0 |
| Bibliography entries | 96 |


---

## Image and Dataset Attributions

Several real-world industrial and benchmark figures in this book are adapted from publicly available academic and textbook companion datasets, each explicitly cited in the corresponding figure captions and `references/all.bib`:

- **MVTec HALCON Companion Dataset (*Machine Vision Algorithms and Applications*)** — Steger, Ulrich & Wiedemann (Wiley-VCH, 2nd ed., 2018, `@Steger2018`):
  - Ch. 3 (`cameras_and_lenses`), Ch. 12 (`advanced_enhancement`): `print_inspection/relay_01.png`
  - Ch. 4 (`illumination`), Ch. 8 (`morphology`): `bga_inspection/bga1_01.png`
  - Ch. 8 (`morphology`): `molding_flash_detection/molding_flashes_05.png`
  - Ch. 11 (`fourier`), Ch. 25 (`shape_features`): `wafer_dicing/wafer_dies.png`
  - Ch. 15 (`hough_transform`): `punching_sheet_inspection/punching_sheet_01.png`
  - Ch. 22 (`intensity_color_gap_measurement`): `spark_plug_measuring/spark_plug_01.png`, `saw_blade_inspection/saw_01.png`
  - Ch. 25 (`shape_features`): `saw_blade_inspection/saw_01.png`, `classification_of_nonwoven_fabrics/nonwoven_01_01.png`
- **MVTec AD Dataset** — Bergmann, Fauser, Sattlegger & Steger (CVPR 2019, `@Bergmann2019`, licensed under [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/)):
  - Ch. 1 (`digital_images`), Ch. 22 (`intensity_color_gap_measurement`): `cable/train/good/000.png`
  - Ch. 12 (`advanced_enhancement`): `metal_nut/train/good/000.png`
- **DiLiGenT Photometric Stereo Benchmark** — Shi et al. (IEEE TPAMI 2019, `@Shi2019`):
  - Ch. 34 (`photometric_stereo`): `pot1PNG` directional captures and ground-truth normal map
- **OPT Industrial Captures & Author Lab Hardware**:
  - Ch. 3, 5, 6, 9, 10, 13, 27, 28, 30, 31, 32, 33, 35, 36, 37, 38, 39, 40, 42: real industrial 2D/3D hardware captures (OPT LPF2-050-01 3D line-laser profiler, phase-shifting structured light, speckle RGB-D, PMD deflectometry, USAF-1951 focus stacks, industrial bin-picking point clouds).
