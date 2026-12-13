# 从这里开始。DSSAT 算每天长多少，ArchiCrop 生成三维小麦，Blender 把每天的模型连成动画。
param(
    # 安装了 ArchiCrop 的 Python 环境目录。
    [Parameter(Mandatory)][string]$PythonRoot,
    # 1994–1995 年小麦示例的气象、土壤和田间管理文件所在目录。
    [Parameter(Mandatory)][string]$InputDir,
    # 放有 dscsm048.exe 和品种参数的 DSSAT 4.8.6 目录。
    [Parameter(Mandatory)][string]$EngineDir,
    # 小麦株型参数文件（JSON），决定叶片数、出叶间隔和分蘖数等。
    [Parameter(Mandatory)][string]$ArchitectureFile,
    # 每次试跑用新目录，避免覆盖上次的结果。
    [Parameter(Mandatory)][string]$OutputDir,
    # 选择 blender.exe 文件。
    [Parameter(Mandatory)][string]$BlenderExe
)
$ErrorActionPreference = "Stop"
$env:PYTHONUTF8 = "1"
$env:WHEAT_INPUT_DIR = (Resolve-Path -LiteralPath $InputDir).Path
$env:DSSAT_ENGINE_DIR = (Resolve-Path -LiteralPath $EngineDir).Path
$env:WHEAT_ARCH_PARAMS = (Resolve-Path -LiteralPath $ArchitectureFile).Path
$env:DSSAT_RUN_DIR = $ExecutionContext.SessionState.Path.GetUnresolvedProviderPathFromPSPath($OutputDir)
$env:PATH = "$PythonRoot\Library\bin;$PythonRoot;" + $env:PATH
foreach ($script in @("prepare_run.py","analyse_and_reconstruct.py")) {
    & "$PythonRoot\python.exe" -B (Join-Path $PSScriptRoot $script)
    if ($LASTEXITCODE -ne 0) { throw "$script failed with exit code $LASTEXITCODE" }
}
& $BlenderExe --background --python-exit-code 1 --python (Join-Path $PSScriptRoot "render_dssat.py")
if ($LASTEXITCODE -ne 0) { throw "Blender failed with exit code $LASTEXITCODE" }
