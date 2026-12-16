#requires -Version 7.3
# Windows x64, GCC with unsigned __int128, GMP. No FLINT dependency.
[CmdletBinding()]
param([string]$Prefix="C:/msys64/ucrt64",[switch]$Tests,[switch]$ChecksOnly)
$ErrorActionPreference='Stop'
$env:PATH="$Prefix/bin;"+$env:PATH
Push-Location $PSScriptRoot
try {
    if(!(Test-Path -LiteralPath tmp)){New-Item -ItemType Directory -Path tmp | Out-Null}
    $targets=@('decimal_extract_batch')
    if($ChecksOnly){$targets=@()}
    if($Tests -or $ChecksOnly){$targets+=@('validation/check_batched_prime','validation/check_batch_high','validation/check_batch_small')}
    foreach($c in $targets){
        $exe=if($c -eq 'decimal_extract_batch'){'./extract_batch.exe'}else{'./tmp/'+[IO.Path]::GetFileName($c)+'.exe'}
        g++ -O3 -march=native -std=c++17 -Wall -Wextra "$c.cpp" -o $exe -lgmpxx -lgmp
        if($LASTEXITCODE){throw "Build failed for $c"}
        if($c -like 'validation/*'){
            & $exe
            if($LASTEXITCODE){throw "Check failed for $c"}
        }
    }
} finally {
    Pop-Location
}
