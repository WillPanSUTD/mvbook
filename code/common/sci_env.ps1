# 公共：SciVision SDK 路径与编译函数
$script:SDK = if ($env:SCIVISION_SDK) {
    $env:SCIVISION_SDK
} elseif (Test-Path 'G:\SciVisionSDK\sdk\h\SciData.h') {
    'G:\SciVisionSDK\sdk'
} else {
    'G:\SciVisionSDK'
}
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
    cmd /c $cmd | Out-Host   # 编译输出直接显示，避免混入函数返回值
    if ($LASTEXITCODE -ne 0) { throw "compile failed" }
    return Join-Path $out 'demo.exe'
}

function Invoke-SciExample {
    param([Parameter(Mandatory)] [string]$Exe, [string[]]$Args = @())
    $sdkBin = "$script:SDK\bin\x64"
    if (($env:PATH -split ';') -notcontains $sdkBin) {
        $env:PATH = "$sdkBin;$env:PATH"
    }
    & $Exe @Args
    if ($LASTEXITCODE -ne 0) { throw "run failed ($LASTEXITCODE)" }
}
