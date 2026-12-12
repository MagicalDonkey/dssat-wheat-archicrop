# Run with the archived 1994-95 wheat inputs and a fresh output directory.
# PythonRoot must contain the ArchiCrop environment, including PlantGL, NumPy and pandas.
# InputDir contains the wheat management, soil, initial state and weather inputs.
# EngineDir is the flat DSSAT 4.8.6 directory with dscsm048.exe and parameter files.
# ArchitectureFile is the original fixed wheat parameters JSON, supplied locally.
param(
    [Parameter(Mandatory)][string]$PythonRoot,
    [Parameter(Mandatory)][string]$InputDir,
    [Parameter(Mandatory)][string]$EngineDir,
    [Parameter(Mandatory)][string]$ArchitectureFile,
    [Parameter(Mandatory)][string]$OutputDir,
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
