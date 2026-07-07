# Design: Deploy the rendered book to the personal homepage

**Date:** 2026-07-07
**Status:** Approved (brainstorming)
**Author:** 潘威 (Will Pan), with Claude

## Goal

Publish the bilingual machine-vision textbook (rendered HTML + PDF, zh and en)
on the author's personal homepage, **without open-sourcing the book source
code** (the `.qmd` prose and the C++ figure-generation programs must remain
private).

## Context

Three repositories are involved:

| Repo | Visibility | Role |
|---|---|---|
| `github.com/WillPanSUTD/mvbook` | **PRIVATE** | Book authoring source (`.qmd` + C++). Stays private. |
| `github.com/WillPanSUTD/WillPAN` | **PRIVATE** | Hugo Blox homepage **source**. |
| `github.com/WillPanSUTD/WillPanSUTD.github.io` | **PUBLIC** | Published site output. What the world sees. |

The homepage is a Hugo Blox site (Hugo 0.126.3), multilingual (`en` default,
`zh` under `content/zh`, `ja` under `content/ja`), baseURL
`https://WillPanSUTD.github.io/`. It builds with `hugo --gc --minify` into
`public/`, which is deployed to the public `github.io` repo. Anything placed in
`F:\WillPAN\static\` is copied verbatim to the site root at build time (e.g.
`static/uploads/resume.pdf` → `/uploads/resume.pdf`).

The book renders (via `scripts/build-zh.ps1` and `scripts/build-en.ps1`) to
self-contained static sites at `zh/_book/` and `en/_book/`, each with its own
Quarto navigation, Pagefind-style search, lightbox, and one PDF:

- `zh/_book/机器视觉算法——原理与工业实践.pdf`
- `en/_book/Machine-Vision-Algorithms--Principles-and-Industrial-Practice.pdf`

## Privacy model (the core requirement)

Only **rendered output** crosses the public boundary. The sync step copies the
rendered `_book/` HTML and the PDFs into the **private** `WillPAN` repo's
`static/`. Hugo folds `static/` into `public/`, which is pushed to the
**public** `github.io` repo. The `.qmd` prose and C++ programs never leave the
private `mvbook` repo.

→ "不要开源源代码" is satisfied structurally, with no extra secrecy machinery:
the public artifact is HTML + PDF only; the authoring source is in a separate
private repo.

**Stale-link cleanup:** the existing SciVision project page
(`F:\WillPAN\content\project\opt-scivision-sdk\index.md`) has
`url_book: "https://github.com/WillPanSUTD/mvbook"` — a link to the now-private
repo (visitors get a 404). It must be repointed to the hosted book (`/book/`).

## Integration approach (chosen)

**Self-contained sub-site.** The rendered Quarto books are hosted verbatim
under `/book/en/` and `/book/zh/`, keeping their own Quarto theme, sidebar, and
search — a polished "site within the site." No re-theming into Hugo (rejected:
huge effort, loses cross-refs / figure numbering / math / PDF). No separate
external deploy (rejected: user wants it inside the homepage).

## Layout on the homepage

```
F:\WillPAN\static\book\
  ├─ index.html                         → /book/            bilingual chooser page
  ├─ en\   (contents of en\_book\)      → /book/en/         full Quarto site
  ├─ zh\   (contents of zh\_book\)      → /book/zh/         full Quarto site
  ├─ machine-vision-algorithms-en.pdf   → /book/machine-vision-algorithms-en.pdf
  └─ machine-vision-algorithms-zh.pdf   → /book/machine-vision-algorithms-zh.pdf
```

- PDFs are **ASCII-renamed** on copy (original names are long / contain CJK,
  which makes ugly, fragile URLs).
- Rendered HTML + PDF are **committed directly** into the `WillPAN` repo's
  `static/book\`, matching the existing pattern (`static/uploads/resume*.pdf`
  are already committed as plain files). No Git LFS. The public Hugo build runs
  Hugo only (not Quarto), so the rendered book **must** be committed to be
  served. Repo grows ~44 MB (two PDFs) plus the HTML/figure payload.

## Entry points

1. **Top-nav "Book" menu item.** Add to `F:\WillPAN\config\_default\menus.yaml`:
   ```yaml
   - name: Book
     url: /book/
     weight: 35        # between Projects & Products (30) and Teaching (40)
   ```
   Bilingual label via Hugo i18n (`i18n/` files): English "Book", 中文 "教材",
   日本語 "教科書" (best-effort; falls back to "Book").

2. **Chooser page `/book/index.html`.** A small standalone HTML page: book
   title, one-line blurb, and four buttons — *Read online (EN)*, *在线阅读
   (中文)*, *Download PDF (EN)*, *下载 PDF (中文)*. This page is also where the
   AI-generated cover image will be displayed once it exists (see below).

3. **SciVision project page fix.** Change `url_book` from the private GitHub URL
   to `/book/`.

No Projects/Products card, no language-aware deep-linking (both explicitly out
of scope per the user's choice — a single top-nav item is the only entry).

## Sync automation

New script `scripts/deploy-homepage.ps1` in the `mvbook` repo. Steps:

1. Render both books: `scripts/build-zh.ps1` + `scripts/build-en.ps1`
   (each produces HTML + PDF; sync-figures runs inside them).
2. Mirror each rendered site with `robocopy /MIR`:
   - `zh\_book\` → `F:\WillPAN\static\book\zh\`
   - `en\_book\` → `F:\WillPAN\static\book\en\`
   (`/MIR` so deleted pages don't linger.)
   - **Guard:** the two ASCII-renamed PDFs and `index.html` live at
     `static\book\` (the parent), not inside the mirrored `zh\`/`en\`
     subfolders, so `/MIR` on the subfolders never deletes them.
3. Copy + ASCII-rename the two PDFs to `static\book\`.
4. Write/refresh `static\book\index.html` (the chooser) from a template held in
   the `mvbook` repo (`scripts\homepage\book-index.html`), so the chooser is
   version-controlled with the book, not hand-edited on the homepage.
5. Print (do **not** execute) the git commands to stage/commit/push in the
   `WillPAN` repo. The script never auto-commits or pushes the homepage repo —
   the author controls when the site actually publishes.

**Idempotent / re-runnable.** The book is mid-upgrade (figure Tasks 4–9 and the
AI cover, Task 2, are pending in a separate plan). This deploy does **not**
block on them: run it now to publish the current book, and re-run it after those
land to refresh the published copy. `robocopy /MIR` makes re-runs clean.

## Cover interaction (non-blocking)

The AI cover is tracked in a separate plan/spec
(`2026-07-06-figures-author-cover-design.md`). When it exists, it will be:
(a) set as the Quarto `cover-image` inside each book, and (b) shown on the
`/book/` chooser page. Until then, the chooser page renders without a cover
image (graceful degradation). Deployment ships regardless.

## Verification

- `pwsh scripts/deploy-homepage.ps1` exits 0; `static\book\{en,zh}\index.html`
  and both ASCII-named PDFs exist.
- `hugo --gc --minify` in `F:\WillPAN` exits 0 with the new `menus.yaml` and
  `static\book\` present; `public/book/en/index.html`, `public/book/zh/index.html`,
  `public/book/*.pdf`, and `public/book/index.html` all exist.
- Local `hugo server` (or opening `public/book/index.html`): the "Book" nav item
  appears; the chooser's four links resolve to the two Quarto sites and two PDFs.
- SciVision project page `url_book` now points to `/book/` (no 404).
- No `.qmd` or `.cpp` file appears anywhere under `F:\WillPAN\static\` or
  `public/`.

## Out of scope

- Re-theming the book into the Hugo look.
- A Projects/Products card or language-aware deep-linking.
- Changing repo visibility (`mvbook` is already private).
- The figure upgrades and AI cover generation (separate plan).
- Auto-committing/pushing the homepage repo (author does this manually).
