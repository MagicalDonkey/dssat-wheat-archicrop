# 入口脚本。按顺序运行 DSSAT、生成逐日小麦网格、调用 Blender 制作动画。
# 本仓库只包含实验脚本，原始数据、模型程序和株型参数由下面的本地路径提供。
# Run with the archived 1994-95 wheat inputs and a fresh output directory.
# PythonRoot must contain the ArchiCrop environment, including PlantGL, NumPy and pandas.
# InputDir contains the wheat management, soil, initial state and weather inputs.
# EngineDir is the flat DSSAT 4.8.6 directory with dscsm048.exe and parameter files.
# ArchitectureFile is the original fixed wheat parameters JSON, supplied locally.
param(
    # 包含 python.exe 和 Library\bin 的 ArchiCrop 环境目录。
    [Parameter(Mandatory)][string]$PythonRoot,
    # 官方小麦示例的输入根目录，保留 plant 子目录及两年的气象文件。
    [Parameter(Mandatory)][string]$InputDir,
    # 包含 dscsm048.exe、品种库及模型配置的 DSSAT 目录。
    [Parameter(Mandatory)][string]$EngineDir,
    # ArchiCrop 的固定株型 JSON，控制叶节数、出叶间隔和分蘖等。
    [Parameter(Mandatory)][string]$ArchitectureFile,
    # 本次试验的输出根目录。若其中已有 run 子目录，准备脚本会拒绝覆盖。
    [Parameter(Mandatory)][string]$OutputDir,
    # 指向 blender.exe 文件。最后一步使用 Blender 自带的 Python。
    [Parameter(Mandatory)][string]$BlenderExe
)
$ErrorActionPreference = "Stop"
$env:PYTHONUTF8 = "1"
# 子进程通过环境变量共享绝对路径，避免工作目录变化导致读取错误。
$env:WHEAT_INPUT_DIR = (Resolve-Path -LiteralPath $InputDir).Path
$env:DSSAT_ENGINE_DIR = (Resolve-Path -LiteralPath $EngineDir).Path
$env:WHEAT_ARCH_PARAMS = (Resolve-Path -LiteralPath $ArchitectureFile).Path
$env:DSSAT_RUN_DIR = $ExecutionContext.SessionState.Path.GetUnresolvedProviderPathFromPSPath($OutputDir)
# 将当前环境的动态库目录放在前面，供 PlantGL 等本地扩展加载。
$env:PATH = "$PythonRoot\Library\bin;$PythonRoot;" + $env:PATH
# 第一步写入 run 并运行 CERES-Wheat，第二步读取 .OUT 并导出网格和核对表。
# 任一阶段失败即停止，避免拿不完整的结果继续渲染。
foreach ($script in @("prepare_run.py","analyse_and_reconstruct.py")) {
    & "$PythonRoot\python.exe" -B (Join-Path $PSScriptRoot $script)
    if ($LASTEXITCODE -ne 0) { throw "$script failed with exit code $LASTEXITCODE" }
}
# 后台生成 .blend 和三个日期的 PNG。--python-exit-code 让脚本异常返回非零退出码。
& $BlenderExe --background --python-exit-code 1 --python (Join-Path $PSScriptRoot "render_dssat.py")
if ($LASTEXITCODE -ne 0) { throw "Blender failed with exit code $LASTEXITCODE" }
