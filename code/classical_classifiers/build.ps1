$ErrorActionPreference = 'Stop'
. (Join-Path (Split-Path $PSScriptRoot -Parent) 'common\sci_env.ps1')
$figDir = Join-Path (Split-Path (Split-Path $PSScriptRoot -Parent) -Parent) 'figures\classical_classifiers'
New-Item -ItemType Directory -Force $figDir | Out-Null
$exe = Build-SciExample -SrcDir $PSScriptRoot -Libs @('SciData.lib','SciSvThreshold.lib','SciSvBlobAnalysis.lib','SciSvRegionFeature.lib','SciSvKNNClassifier.lib','SciSvMLPClassifier.lib','SciSvSVMClassifier.lib')
Push-Location $PSScriptRoot
try {
    # SDK 缺陷规避：ManualThreshold 之后同进程内 KNN Train 必崩溃（见 main.cpp 头注释），
    # 因此特征提取与分类器训练拆成两次进程运行
    Invoke-SciExample -Exe $exe -Args @('extract')
    Invoke-SciExample -Exe $exe -Args @('classify')
    # 真实样图特征提取（独立进程：也用到 ManualThreshold，与分类器同进程会触发缺陷 1）
    Invoke-SciExample -Exe $exe -Args @('realfeat')
} finally { Pop-Location }
# 注意：SDK 的 PNG 编码字节级不确定（像素内容相同）。重跑后若 git 显示 figures 变更，
# 可用 git restore figures 恢复，不必提交字节差异。