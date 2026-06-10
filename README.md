# 机器视觉算法书（mvbook）

工业机器视觉算法原理教材，中英双版（`zh/`、`en/`），Quarto 构建。
设计文档：`docs/superpowers/specs/2026-06-10-mvbook-design.md`。

## 构建
- 中文版：`pwsh scripts/build-zh.ps1`（HTML+PDF，输出 `zh/_book/`）
- 英文版：`pwsh scripts/build-en.ps1`
- C++ 示例：各 `code/<章名>/build.ps1`，依赖 G:\SciVisionSDK 与 VS2022
- 注意：直接运行 `quarto render zh|en`（绕过构建脚本）前需先执行一次 `pwsh scripts/sync-figures.ps1`，否则缺图
