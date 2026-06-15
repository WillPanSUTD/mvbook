# SciVision SDK 文档子站（mvbook/sdk）— 设计文档

- 日期：2026-06-16
- 目标：把 recon（SciVision 清洁室重构，仓库 `G:/SciVisionSDK/recon`）的文档做成一个 **Quarto 双语文档子站**，放在 mvbook 仓库的 `sdk/` 下，与现有原理教材（`zh/`、`en/`）并存但分开。
- 决策（用户已拍板）：
  1. **关系**：独立子站，放 mvbook 下（不并入原理书 — mvbook 定位为"原理教材、非 API 手册"）。
  2. **工具**：Quarto（与 mvbook 一致；本机 quarto 1.7.29）。
  3. **覆盖**：全量（110 模块参考 + Python API + 验证报告 + 开发流程）。
  4. **双语**：复用现有内容，**不做 112 文档的新翻译**；zh/en 子站套各自 Quarto 外壳，正文用 recon 现有的中文为主+双语标题内容；Python API 本就英文。

## 背景

- recon 文档现状：`docs/modules/*.md`（112 个逐模块文档，中文正文 + 双语标题/术语）、`docs/COMPARISON.md`/`PERFORMANCE.md`/`PRECISION_ALIGNMENT.md`/`SPEC_COMPLIANCE.md`/`API_COVERAGE.md`/`DEVELOPMENT.md`、`README.md`、`bindings/USAGE.md`+`API_REFERENCE.md`（英文为主）。
- recon 已有 `docs/build_site.py`（markdown→HTML）——本方案**不复用**它，改用 Quarto。
- mvbook 双语 = `zh/` 与 `en/` 两个独立 Quarto book 项目（各自 `_quarto.yml` + `.qmd`），`scripts/build-zh.ps1`/`build-en.ps1` 跑 `quarto render <dir>` → `<dir>/_book`（html+pdf 在 `_quarto.yml` 定义）。

## 硬约束（防泄漏 — 不可违反）

sync 脚本只搬**白名单**内的可发布 `.md`。**永不**复制：
- `docs/DISCLOSURE_*`（技术交底书，LOCAL only）。
- 专有 OPT 二进制/头/lib/dll、`scire_data/src/*.cpp`、任何 `build*/`/`dist/` 产物。
脚本内置黑名单 grep 守卫：若目标内容命中 `DISCLOSURE`/专有符号/SDK 头路径，立即报错中止（与 recon `ci/leak_scan.ps1` 同理）。

## 1. 目录结构

```
mvbook/
  zh/ en/                         # 现有原理教材（本方案不改）
  sdk/                            # 新增 SDK 文档子站
    zh/
      _quarto.yml                 # project:book, lang:zh, html+pdf
      index.qmd                   # 概览（来自 recon README）
      python_api.qmd              # Python 接口（USAGE + API_REFERENCE 合并）
      part_modules_2d.qmd         # Part 引导页：2D 模块
      part_modules_3d.qmd         # Part 引导页：3D 模块
      modules/<Module>.qmd        # 每模块一页（来自 docs/modules/*.md）
      part_validation.qmd         # Part 引导页
      comparison.qmd performance.qmd precision.qmd spec_compliance.qmd api_coverage.qmd
      development.qmd
      _assets/  figures/
    en/                           # 同 zh 结构，lang:en（内容复用，见 §4）
  scripts/
    sync-sdk-from-recon.ps1       # recon → sdk/{zh,en} 同步+转换（含防泄漏守卫）
    build-sdk-zh.ps1  build-sdk-en.ps1
```

`sdk/zh`、`sdk/en` 各是独立 Quarto book，互不依赖；输出到各自 `_book/`。

## 2. 内容映射

| sdk 页面 | recon 来源 | 转换处理 |
|---|---|---|
| `index.qmd` | `README.md` | 裁掉指向 recon 内部源码/构建的链接；保留项目概览、覆盖率、对比摘要 |
| `python_api.qmd` | `bindings/USAGE.md` + `bindings/API_REFERENCE.md` | 合并为一页（USAGE 在前作指南，API_REFERENCE 作附录小节）|
| `modules/<Module>.qmd` | `docs/modules/<Module>.md`（112）| 加 Quarto frontmatter（title=模块名）；改内部链接为 sdk 内链；源码/测试路径引用保留为纯文本（不链外）|
| `part_modules_2d/3d.qmd` | 自动生成 | 按模块名前缀分组（`3D*`/`RangeImage*` → 3D，其余 → 2D），各 Part 引导页含该组模块清单 |
| `comparison/performance/precision/spec_compliance/api_coverage.qmd` | 对应 `docs/*.md` | frontmatter + 内链修正 |
| `development.qmd` | `docs/DEVELOPMENT.md` | 同上；删任何指向 DISCLOSURE 的引用 |

排除：`DISCLOSURE_*`、`REPORT_reimpl_vs_original.{html,pdf}`（保留其 `.md` 版作为 comparison 的一部分或独立 report.qmd）、`docs/site/`（旧 HTML 产物）、`docs/superpowers/`。

## 3. `_quarto.yml`（sdk/zh，en 同构 lang:en）

```yaml
project:
  type: book
lang: zh
book:
  title: "SciVision 重构 SDK — 文档与模块参考"
  chapters:
    - index.qmd
    - python_api.qmd
    - part: part_modules_2d.qmd
      chapters: [modules/Threshold.qmd, modules/Filter.qmd, ...]   # 自动生成
    - part: part_modules_3d.qmd
      chapters: [modules/3DThreshold.qmd, ...]                     # 自动生成
    - part: part_validation.qmd
      chapters: [comparison.qmd, performance.qmd, precision.qmd, spec_compliance.qmd, api_coverage.qmd]
    - development.qmd
  sidebar: { style: floating, collapse-level: 2, search: true }
  page-navigation: true
format:
  html:
    theme: cosmo
    toc: true
  # pdf 可选（章节多，默认先只 html；后续加 pdf format 即可）
```

章节清单（modules 两个 Part）由 sync 脚本扫 `docs/modules/` 自动写入，避免手维护 112 条。

## 4. 双语处理

- **不新翻译 112 模块文档**。`sdk/zh` 与 `sdk/en` 复用同一份转换后的 `.qmd`（中文正文 + 双语标题/术语），仅 `_quarto.yml` 的 `lang` 与 UI（导航/搜索/"上一页"等）不同。
- `python_api.qmd` 内容英文为主，天然适配 en。
- 后续若要精翻某页：直接改 `sdk/en/<page>.qmd`；sync 脚本对**已存在且被标记 `# manual-edit` 的文件不覆盖**（frontmatter 加 `sync: manual` 即跳过）。
- index/part 引导页提供 zh、en 两版（短，手写，sync 脚本不覆盖）。

## 5. sync 脚本行为（`sync-sdk-from-recon.ps1`）

参数：`-ReconRoot G:/SciVisionSDK/recon`（默认）。步骤：
1. **防泄漏守卫**：对每个候选源文件内容 grep 黑名单（`DISCLOSURE`、`SciData.dll`、SDK `h/` 头路径、`lib/x64`）；命中即 `throw`。
2. 转换：每个白名单 `.md` → 目标 `.qmd`：加 YAML frontmatter（title 取首个 `#` 标题）、把 recon 相对链接（`scisv/...`、`docs/...`）转为纯文本或 sdk 内链、保留代码块。
3. 写到 `sdk/zh/` 与 `sdk/en/`（标记 `sync: manual` 的目标跳过）。
4. 扫 `docs/modules/*.md`，按 2D/3D 分组排序，生成两个 Part 的章节清单，注入 `_quarto.yml`（用标记块 `# BEGIN auto-modules ... # END` 之间替换，保留手写部分）。
5. 打印摘要（搬了 N 个模块 + M 个报告页）。

幂等：重跑覆盖自动页、保留手写页。recon 文档更新后重跑即同步。

## 6. 构建脚本

- `build-sdk-zh.ps1`：`quarto render sdk/zh` → `sdk/zh/_book`（html）。
- `build-sdk-en.ps1`：同 en。
- 与 mvbook 现有 `build-zh.ps1` 风格一致（`$ErrorActionPreference='Stop'`，相对 `$PSScriptRoot`）。
- `.gitignore` 加 `/sdk/zh/_book/`、`/sdk/en/_book/`、`/sdk/*/.quarto/`（产物不提交）。

## 7. 与原理书互链（轻量）

- `sdk/{zh,en}/index.qmd` 顶部加一行链回原理书（`../../zh/_book/` 或部署后的相对路径）。
- 可选后续：mvbook 根加一个落地 `README`/`index` 同时指向"原理书"与"SDK 文档"。本期只做 SDK 子站 + 互链占位。

## 验收标准

1. `mvbook/sdk/zh` 与 `sdk/en` 各能 `quarto render` 成功，出 `_book/index.html`，侧栏含：概览、Python 接口、2D 模块（~80）、3D 模块（~30）、验证报告（5 页）、开发流程。
2. sync 脚本幂等、防泄漏守卫生效（含一个"注入 DISCLOSURE 即中止"的自测）。
3. **零专有内容**进入 sdk/（无 DISCLOSURE、无二进制、无 SDK 头/lib 引用泄漏）。
4. 产物（`_book/`、`.quarto/`）gitignore，不提交。
5. 在 mvbook 仓库内分主题 commit。

## 不做（YAGNI）

- 不并入原理书、不改现有 zh/en 教材内容。
- 不做 112 模块文档的英文精翻（复用现有双语内容）。
- 本期不强制 PDF（章节多；先 html，pdf 后续按需加 format）。
- 不做 recon 与 mvbook 的 CI 自动同步（手动跑 sync 脚本；后续可加）。
