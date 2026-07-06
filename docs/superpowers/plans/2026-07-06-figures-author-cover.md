# Figure Upgrades + Author Metadata + Cover Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Add author metadata (潘威 / Will Pan) to both language books, add an AI-generated cover shared by HTML + PDF, and upgrade the named synthetic "beginner" figures to real public-licensed images where a compliant dataset exists, else remaster the synthetic figure to publication quality.

**Architecture:** Bilingual Quarto book (`zh/`, `en/`) built via `scripts/build-zh.ps1` / `build-en.ps1`. Figures are produced by per-chapter C++ programs (`code/<ch>/main.cpp` + `build.ps1`) compiled against the SciVision SDK at `G:\SciVisionSDK` (VS2022), then synced into `zh/figures` & `en/figures` by `scripts/sync-figures.ps1`. Real input images live in `code/<ch>/sample/` (committed, self-contained). "Verification" is not unit tests: it is (a) `build.ps1` reruns and text numbers match exe output, and (b) `build-zh`/`build-en` render green with no missing-figure/citation warnings.

**Tech Stack:** Quarto 1.7.29, XeLaTeX, C++/MSVC (VS2022) + SciVision SDK, PowerShell 7, `paper-illustration` skill for the cover.

## Global Constraints

- **Honest numbers:** every number in prose must come from a real exe run; never fabricate. (`docs/CONVENTIONS.md`)
- **Ground truth preserved:** do NOT replace a synthetic figure whose value is its known ground truth with a real image that lacks ground truth. Use the A1/A2 rule (below).
- **Public-deploy licensing gate:** any NEW real image added must be CC0 / CC-BY / public-domain / explicitly commercial-use. Verify license per image before use; if in doubt, discard and fall back to A2. Record source URL + author + license in `docs/CONVENTIONS.md` "图片来源" table; add `@misc`/`@dataset` to `references/all.bib` and cite in caption when attribution is required.
- **Self-contained:** copy each used dataset image into `code/<ch>/sample/` (committed); `build.ps1` reads the relative path.
- **Bilingual parity:** Chinese first, then English mirror. `{#sec-*}`/`{#fig-*}` anchors, figure paths, and formulas identical across zh/en. No CJK characters in `en/` files (check: `Select-String -Pattern '[一-鿿]'`).
- **PS1 files UTF-8 with BOM;** `main.cpp` compiled `/utf-8`.
- **Subagents do NOT render or commit.** The controller runs `build-zh`/`build-en` and commits, to avoid git-lock races.
- **A1/A2 rule per figure:** A1 = compliant public dataset WITH usable ground truth exists → swap in real image, recompute real numbers, cite. A2 = no compliant+GT dataset → keep synthetic input but remaster the figure to publication quality (real textures/materials, de-"toy", higher resolution, honest caption "合成，用于受控真值对照").

---

### Task 1: Author metadata (zh + en)

**Files:**
- Modify: `zh/_quarto.yml` (book: block, after `title:`)
- Modify: `en/_quarto.yml` (book: block, after `title:`)
- Modify: `zh/index.qmd` (append 作者简介), `en/index.qmd` (append About the Author)

**Interfaces:**
- Produces: author renders in HTML title banner + PDF title page for both langs.

- [ ] **Step 1: Add author to `zh/_quarto.yml`**

Insert directly after line `  title: 机器视觉算法——原理与工业实践`:

```yaml
  author:
    - name: 潘威 (Will Pan)
      orcid: 0000-0002-0933-2453
      affiliations:
        - name: OPT Machine Vision
```

- [ ] **Step 2: Add author to `en/_quarto.yml`**

Insert directly after line `  title: "Machine Vision Algorithms: Principles and Industrial Practice"`:

```yaml
  author:
    - name: Will Pan
      orcid: 0000-0002-0933-2453
      affiliations:
        - name: OPT Machine Vision
```

- [ ] **Step 3: Append 作者简介 to `zh/index.qmd`**

Append at end of file:

```markdown

## 关于作者 {.unnumbered}

潘威（Will Pan），机器视觉与 3D 成像研究者，研究方向为工业 3D 成像、点云与网格处理、
测量与检测、机器人视觉。新加坡科技设计大学（SUTD）工学博士。
```

- [ ] **Step 4: Append About the Author to `en/index.qmd`**

Append at end of file:

```markdown

## About the Author {.unnumbered}

Will Pan is a researcher in machine vision and 3D imaging — industrial 3D imaging,
point-cloud and mesh processing, measurement and inspection, and robot vision.
Ph.D. from the Singapore University of Technology and Design (SUTD).
```

- [ ] **Step 5: Render both books (HTML fast pass)**

Run: `pwsh scripts/build-zh.ps1` then `pwsh scripts/build-en.ps1`
Expected: both complete with exit 0, no YAML/schema errors.

- [ ] **Step 6: Verify author appears**

Run: `Select-String -Path zh/_book/index.html -Pattern 'Will Pan|潘威'` and same for `en/_book/index.html`.
Expected: at least one match in each (author name in title block).

- [ ] **Step 7: Commit**

```bash
git add zh/_quarto.yml en/_quarto.yml zh/index.qmd en/index.qmd
git commit -m "feat: add author metadata (潘威 / Will Pan) to both books"
```

---

### Task 2: Generate cover concepts (checkpoint for author pick)

**Files:**
- Create: `figures/_cover/concepts/` (2–3 candidate PNGs)

**Interfaces:**
- Produces: candidate cover images; author selects one before Task 3.

- [ ] **Step 1: Generate concepts via `paper-illustration` skill**

Invoke `paper-illustration` to produce **3** cover concepts. Brief: machine-vision motif — industrial camera / laser-line profile / point-cloud / precision-metrology aesthetic; portrait orientation ~1600×2200; leave a clear top band for the bilingual title and a lower band for the author name (title/name will be overlaid by template in Task 3, so generate **text-free** backgrounds plus one optional variant with title baked in as a fallback). Coherent palette, printable (avoid pure-black flood / thin light text).

Save to `figures/_cover/concepts/concept_{1,2,3}.png`.

- [ ] **Step 2: Present concepts to author, get selection**

STOP. Show the 3 concepts (paths) and ask the author to pick one (or request a revision round). Do not proceed until chosen. Record the chosen file.

- [ ] **Step 3: Promote chosen concept**

Copy chosen file → `figures/_cover/cover.png` (text-free master) and, if a baked-title variant was chosen, also `figures/_cover/cover_titled.png`.

- [ ] **Step 4: Commit**

```bash
git add figures/_cover
git commit -m "feat: add AI-generated cover concepts and chosen cover"
```

---

### Task 3: Wire cover into HTML + PDF (both langs)

**Files:**
- Modify: `zh/_quarto.yml`, `en/_quarto.yml` (add `cover-image` + PDF cover include)
- Create: `zh/_cover-pdf.tex`, `en/_cover-pdf.tex` (LaTeX cover page)
- Modify: `scripts/sync-figures.ps1` is unaffected (figures already synced); ensure `figures/_cover` is included in the mirror.

**Interfaces:**
- Consumes: `figures/_cover/cover.png` from Task 2.
- Produces: cover on page 1 of PDF and as HTML book cover, both langs.

- [ ] **Step 1: Add HTML cover-image to both `_quarto.yml`**

Under `book:` add (both files):

```yaml
  cover-image: figures/_cover/cover.png
```

- [ ] **Step 2: Create PDF cover include `zh/_cover-pdf.tex`** (identical file for `en/`)

```latex
\begin{titlepage}
\centering
\thispagestyle{empty}
\includegraphics[width=\paperwidth,height=\paperheight,keepaspectratio]{figures/_cover/cover.png}
\clearpage
\end{titlepage}
```

- [ ] **Step 3: Reference the cover include in PDF format (both `_quarto.yml`)**

Under `format: pdf:` add:

```yaml
    include-before-body: _cover-pdf.tex
```

- [ ] **Step 4: Sync figures and render**

Run: `pwsh scripts/sync-figures.ps1` then `pwsh scripts/build-zh.ps1` and `pwsh scripts/build-en.ps1`.
Expected: exit 0; PDF page 1 is the cover; HTML shows the cover.

- [ ] **Step 5: Verify cover present**

Run: `Test-Path zh/_book/*.pdf` and visually open page 1 (read the generated PDF page 1 image) to confirm the cover renders and the title/author band is legible.
Expected: cover on page 1, no overfull-hbox blow-ups, title legible.

- [ ] **Step 6: Commit**

```bash
git add zh/_quarto.yml en/_quarto.yml zh/_cover-pdf.tex en/_cover-pdf.tex
git commit -m "feat: wire cover into HTML and PDF for both books"
```

---

### Task 4: Figure 9.1 — gray_transforms low-contrast scene (pilot A1/A2)

**Files:**
- Possibly create: `code/gray_transforms_histograms/sample/<img>` (if A1)
- Modify: `code/gray_transforms_histograms/main.cpp` (load real image if A1, or improve synthetic if A2)
- Modify: `zh/gray_transforms_histograms.qmd` + `en/gray_transforms_histograms.qmd` (numbers/caption)
- Regenerates: `figures/gray_transforms_histograms/scene_lowcontrast.png`, `hist_before.png`, etc.

**Interfaces:**
- Produces: the pilot pipeline both figure pilots reuse (dataset→license gate→A1/A2→rebuild→prose→render).

- [ ] **Step 1: Dataset search + license gate**

Search for a public, commercial-use (CC0/CC-BY/public-domain), grayscale, genuinely low-contrast real image (e.g. faint-marked part, backlit glass, low-key industrial photo). Verify license explicitly. If none compliant → declare **A2** and skip to Step 3b.

- [ ] **Step 2 (A1): Wire real image**

Copy image → `code/gray_transforms_histograms/sample/`. Edit `main.cpp` to `SciImage::ReadImage` the sample (grayscale), replacing the procedurally-generated `scene_lowcontrast` buffer. Keep all downstream SDK calls (histogram, stretch, equalize) unchanged.

- [ ] **Step 3a (A1): Rebuild and capture real numbers**

Run: `pwsh code/gray_transforms_histograms/build.ps1`
Expected: exit 0; capture printed mean / std / range from stdout.

- [ ] **Step 3b (A2): Remaster synthetic**

If A2: improve the synthetic scene generator in `main.cpp` for realism (real-material texture, softer gradients, higher resolution, de-"toy"), keep known-value anchors so ground truth holds. Rebuild via `build.ps1`, capture numbers.

- [ ] **Step 4: Update prose numbers + caption (zh then en)**

In both `.qmd`: replace the old synthetic numbers (mean 114.78, std 12.55, range [90,150]) with the newly captured values; update the figure caption (A1: add source/license credit; A2: label "合成，用于受控真值对照"). Ensure en has no CJK.

- [ ] **Step 5: Render + read figure**

Run: `pwsh scripts/sync-figures.ps1` then `pwsh scripts/build-zh.ps1` + `build-en.ps1`.
Read the regenerated `figures/gray_transforms_histograms/scene_lowcontrast.png` to confirm it is not a toy image and matches the prose.
Expected: green build, numbers in HTML match exe output.

- [ ] **Step 6: Commit**

```bash
git add code/gray_transforms_histograms zh/gray_transforms_histograms.qmd en/gray_transforms_histograms.qmd figures/gray_transforms_histograms
git commit -m "feat(ch9): upgrade Fig 9.1 low-contrast scene (A1/A2 per license)"
```

---

### Task 5: Figure 10.1 — geometric_transforms fine-structure scene

**Files:**
- Possibly create: `code/geometric_transforms/sample/<img>`
- Modify: `code/geometric_transforms/main.cpp`, `zh/geometric_transforms.qmd`, `en/geometric_transforms.qmd`
- Regenerates: `figures/geometric_transforms/scene.png`, `rot17_nn.png`, `rot17_bilinear.png`, zoom crops

**Interfaces:**
- Consumes: pilot pipeline from Task 4.

- [ ] **Step 1: Dataset search + license gate**

Find a public commercial-use real image rich in fine structure (thin lines, text, checker, edges) suitable for interpolation/resampling comparison (e.g. PCB with fine traces, printed ruler/scale, resolution target). Verify license. None compliant → **A2**.

- [ ] **Step 2 (A1): Wire real image**

Copy → `code/geometric_transforms/sample/`; `ReadImage` in `main.cpp` replacing the synthetic `scene` buffer. Keep NN vs bilinear rotate-17° and the central-crop zoom logic unchanged.

- [ ] **Step 3: Rebuild**

Run: `pwsh code/geometric_transforms/build.ps1`
Expected: exit 0; capture any printed comparison metrics.

- [ ] **Step 4: Update prose + caption (zh then en)**

Update `.qmd` narrative describing the scene's structures to match the real/remastered image; update caption with credit (A1) or honest synthetic label (A2). No CJK in en.

- [ ] **Step 5: Render + read figures**

Run sync + both builds; read `figures/geometric_transforms/scene.png` and one rotated output.
Expected: green build; interpolation differences still visible on the new fine structures.

- [ ] **Step 6: Commit**

```bash
git add code/geometric_transforms zh/geometric_transforms.qmd en/geometric_transforms.qmd figures/geometric_transforms
git commit -m "feat(ch10): upgrade Fig 10.1 fine-structure scene (A1/A2 per license)"
```

---

### Task 6: stereo_vision

**Files:**
- Modify: `code/stereo_vision/main.cpp`, `zh/stereo_vision.qmd`, `en/stereo_vision.qmd`; possibly `code/stereo_vision/sample/`
- Regenerates: `figures/stereo_vision/*.png`

**Interfaces:**
- Consumes: pilot pipeline. Note: stereo NEEDS ground-truth disparity for the book's MAE numbers.

- [ ] **Step 1: Dataset search + license gate (strict)**

Find a rectified stereo pair WITH ground-truth disparity that is **commercial-use** licensed. Middlebury/most academic sets are research-only → disqualified. If none compliant+GT → **A2** (keep synthetic pair which supplies exact GT; remaster the input scene's realism only if it can be done without losing GT).

- [ ] **Step 2: Apply A1 or A2**

A1: copy `left/right/gt_disparity` → `sample/`, `ReadImage` in `main.cpp`, keep SAD block-match + LR-check + Z=fB/d pipeline; recompute MAE from real GT. A2: remaster synthetic textures/lighting, keep GT-derived disparity.

- [ ] **Step 3: Rebuild + capture numbers**

Run: `pwsh code/stereo_vision/build.ps1`
Expected: exit 0; capture MAE (raw / checked), reconstructed box height.

- [ ] **Step 4: Update prose numbers + captions (zh then en)**

Replace the MAE numbers (0.362→0.134 px etc.) and box-height (200.1 mm) with captured values; caption credit or honest synthetic label. No CJK in en.

- [ ] **Step 5: Render + read figures**

Sync + both builds; read `disp_checked.png`, `depth.png`.
Expected: green; numbers consistent.

- [ ] **Step 6: Commit**

```bash
git add code/stereo_vision zh/stereo_vision.qmd en/stereo_vision.qmd figures/stereo_vision
git commit -m "feat: stereo_vision figures (A1 real / A2 remaster per license)"
```

---

### Task 7: laser_triangulation

**Files:**
- Modify: `code/laser_triangulation/main.cpp`, `zh/laser_triangulation.qmd`, `en/laser_triangulation.qmd`
- Regenerates: `figures/laser_triangulation/*.png`

- [ ] **Step 1: Dataset search + license gate**

Find a public commercial-use line-laser camera image or profile/range dataset with usable ground truth (the chapter reports extraction bias + reconstructed heights vs truth). Rare → likely **A2**. Note real `.srt` range scans already exist in-repo (`code/3d_*/sample/`) and may seed a realistic range-image figure if it fits without breaking GT.

- [ ] **Step 2: Apply A1 or A2**

Keep CoG-vs-Gaussian extraction, saturation/occlusion handling, and Z reconstruction pipeline unchanged; only the input scene source changes.

- [ ] **Step 3: Rebuild + capture numbers**

Run: `pwsh code/laser_triangulation/build.ps1`
Expected: exit 0; capture extraction-error stats and reconstructed heights (prism 50 mm, arc 30 mm).

- [ ] **Step 4: Update prose + captions (zh then en).** No CJK in en.

- [ ] **Step 5: Render + read figures** (`profile.png`, `range_image.png`). Expected: green; numbers consistent.

- [ ] **Step 6: Commit**

```bash
git add code/laser_triangulation zh/laser_triangulation.qmd en/laser_triangulation.qmd figures/laser_triangulation
git commit -m "feat: laser_triangulation figures (A1 real / A2 remaster per license)"
```

---

### Task 8: 3D-processing synthetic chapters (batch)

**Scope:** `point_cloud_basics`, `point_cloud_preprocessing`, `icp_registration`, `3d_matching` — chapters kept synthetic for controlled noise / known transform ground truth.

**Files (per chapter):** `code/<ch>/main.cpp`, `zh/<ch>.qmd`, `en/<ch>.qmd`, `figures/<ch>/*`

- [ ] **Step 1: Per-chapter dataset search + license gate**

For each: look for CC0/CC-BY commercial-use industrial point-cloud / range data. Where a compliant real cloud can seed the "real data" example WITHOUT removing the controlled-noise / known-transform GT the chapter teaches with → **A1** for that input only; otherwise **A2** remaster. Preserve GT-based error tables (RMS curves, registration residuals).

- [ ] **Step 2: Apply A1/A2 per chapter; rebuild each**

Run: `pwsh code/<ch>/build.ps1` for each; capture numbers.
Expected: exit 0 each.

- [ ] **Step 3: Update prose + captions (zh then en) per chapter.** No CJK in en.

- [ ] **Step 4: Render + read a key figure per chapter**

Run sync + both builds; read one regenerated figure per chapter.
Expected: green; numbers consistent.

- [ ] **Step 5: Commit (one commit per chapter)**

```bash
git add code/<ch> zh/<ch>.qmd en/<ch>.qmd figures/<ch>
git commit -m "feat(<ch>): upgrade figures (A1 real / A2 remaster per license)"
```

---

### Task 9: structured_light / photometric_stereo / deflectometry / confocal (A2 remaster batch)

**Scope:** these modalities almost certainly lack public+commercial+GT datasets → default **A2**: remaster synthetic figures to publication quality (real-material appearance, realistic capture artifacts, higher resolution) while preserving known ground truth. Still run the Step-1 license gate in case a compliant dataset surfaces.

**Files (per chapter):** `code/<ch>/main.cpp`, `zh/<ch>.qmd`, `en/<ch>.qmd`, `figures/<ch>/*`

- [ ] **Step 1: Per-chapter license gate (quick), then A2 remaster**

Confirm no compliant+GT dataset; remaster the synthetic scene generator in `main.cpp` for realism, keeping GT.

- [ ] **Step 2: Rebuild each**

Run: `pwsh code/<ch>/build.ps1`; capture numbers.
Expected: exit 0 each.

- [ ] **Step 3: Update captions to honest synthetic label + any changed numbers (zh then en).** No CJK in en.

- [ ] **Step 4: Render + read a key figure per chapter.** Expected: green; numbers consistent.

- [ ] **Step 5: Commit (one per chapter)**

```bash
git add code/<ch> zh/<ch>.qmd en/<ch>.qmd figures/<ch>
git commit -m "feat(<ch>): remaster figures to publication quality (A2)"
```

---

### Task 10: Licensing bookkeeping + final full build + report

**Files:**
- Modify: `docs/CONVENTIONS.md` (add "图片来源 / Image Credits" table)
- Modify: `references/all.bib` (add `@dataset`/`@misc` entries for any A1 images)

- [ ] **Step 1: Add image-credits table to `docs/CONVENTIONS.md`**

For every NEW real image (A1): row with chapter, file, source URL, author, license. If no A1 images were adopted, add a one-line note stating all upgraded figures remained synthetic (A2) and why.

- [ ] **Step 2: Add bib entries + verify citations resolve**

Add `@dataset`/`@misc` entries for A1 images; ensure captions `@key` references match.

- [ ] **Step 3: Full clean build both langs**

Run: `pwsh scripts/sync-figures.ps1`, `pwsh scripts/build-zh.ps1`, `pwsh scripts/build-en.ps1`.
Expected: both green (HTML+PDF), zero missing-figure and zero unresolved-citation warnings.

- [ ] **Step 4: en CJK check**

Run: `Select-String -Path en/*.qmd -Pattern '[一-鿿]'`
Expected: no matches.

- [ ] **Step 5: Write batch report**

Summarize per chapter: A1 (real, dataset+license) or A2 (remastered synthetic, reason). List author + cover outcomes. Save inline in the final message to the author.

- [ ] **Step 6: Commit**

```bash
git add docs/CONVENTIONS.md references/all.bib
git commit -m "docs: image credits and dataset citations for figure upgrades"
```

---

## Self-Review

**Spec coverage:** Task 1 = author (spec §2-B). Tasks 2–3 = cover (§2-C). Tasks 4–9 = figure A1/A2 across all named chapters (§2-A, §3). Task 10 = licensing/citation mechanics (§4) + verification (§6). Existing-proprietary-images cleanup is explicitly out-of-scope per spec §4 — not a task here (correct). All spec sections covered.

**Placeholder scan:** Dataset URLs are intentionally not hardcoded — they are discovered under a license gate in each task's Step 1 (research-dependent by nature, not a placeholder failure). All config edits (author YAML, cover YAML/TeX) contain exact final content.

**Type consistency:** File paths, `build.ps1` invocation, `sync-figures.ps1`, and the A1/A2 rule are used identically across tasks. Figure paths match `figures/<ch>/` convention.
