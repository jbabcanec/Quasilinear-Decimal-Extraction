#requires -Version 7.3
[CmdletBinding()]
param([string]$Prefix="C:/msys64/ucrt64",[switch]$Tests)
$ErrorActionPreference='Stop'
$env:PATH="$Prefix/bin;"+$env:PATH
Push-Location $PSScriptRoot
try {
    $opts=@('-std=c++17','-O3','-march=native','-pthread','-Wall','-Wextra','-Wno-unused-function')
    if($Tests -and !(Test-Path tmp)){New-Item -ItemType Directory -Path tmp | Out-Null}
    foreach($target in 'orbit','packets') {
        $libs=@('-lgmpxx','-lgmp')
        if($target -eq 'packets'){$libs=@('-lflint')+$libs}
        g++ @opts "decimal_extract_$target.cpp" @libs -o "extract_$target.exe"
        if($LASTEXITCODE){throw "Build failed for $target"}
        if($Tests){
            $check="./tmp/check_$target.exe"
            g++ @opts "validation/check_$target.cpp" @libs -o $check
            if($LASTEXITCODE){throw "Test build failed for $target"}
            & $check
            if($LASTEXITCODE){throw "Exact checks failed for $target"}
            python -B "validation/check_$target.py"
            if($LASTEXITCODE){throw "Window checks failed for $target"}
        }
    }
} finally {
    Pop-Location
}
