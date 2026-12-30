# Build from a Developer PowerShell with rustup, MSVC and Python 3 installed.
[CmdletBinding()]
param(
    [switch]$Offline,
    [string]$Python = "python"
)
$ErrorActionPreference = "Stop"
$root = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot "..\..")).Path
Push-Location -LiteralPath $root
try {
    $buildArgs = @("build", "--release", "--locked")
    if ($Offline) { $buildArgs += "--offline" }
    & cargo @buildArgs
    if ($LASTEXITCODE -ne 0) { throw "cargo build failed ($LASTEXITCODE)" }
    $metadata = & cargo metadata --format-version 1 --no-deps --locked
    if ($LASTEXITCODE -ne 0) { throw "cannot resolve Cargo target path" }
    $binary = Join-Path (($metadata | ConvertFrom-Json).target_directory) "release\ariadne-studio.exe"
    & $Python "tools\package.py" windows --binary $binary
    if ($LASTEXITCODE -ne 0) { throw "packaging failed ($LASTEXITCODE)" }
} finally {
    Pop-Location
}
