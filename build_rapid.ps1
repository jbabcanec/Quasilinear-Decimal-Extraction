#requires -Version 7.3
# Reuse the compact FLINT adapter sources. Keep the control objects intact.
[CmdletBinding()]
param([string]$Prefix="C:/msys64/ucrt64",[switch]$Tests)
$ErrorActionPreference='Stop'
$env:PATH="$Prefix/bin;"+$env:PATH
Push-Location $PSScriptRoot
try {
    if(!(Select-String -Path "$Prefix/include/flint/flint.h" -Pattern '^#define FLINT_VERSION "3\.6\.0"$')){
        throw "The FFT adapter needs FLINT 3.6.0."
    }
    foreach($part in 'fft','cycle','mpn','sd_ifft') {
        if(!(Test-Path "tmp/cm_$part.c")){
            & ./build_compact.ps1 -Prefix $Prefix
            break
        }
    }
    $flags=@('-march=native','-O3','-fno-math-errno','-ffp-contract=off','-I.','-I',"$Prefix/include/flint")
    gcc @flags -c tmp/cm_fft.c -o tmp/rp_fft.o
    if($LASTEXITCODE){throw 'FFT build failed'}
    gcc @flags -c decimal_compact_quotient.c -o tmp/rp_quotient.o
    if($LASTEXITCODE){throw 'Quotient build failed'}
    $common=@('-std=c++17','-march=native','-O3','-Wall','-Wextra','-Wno-unused-function','-pthread','-I.')
    $objects=@('tmp/rp_quotient.o','tmp/rp_fft.o','-lopenblas')
    $libs=@('-lflint','-lgmpxx','-lgmp')
    g++ @common -DUSE_FLINT decimal_extract_rapid.cpp @objects -o extract_rapid.exe @libs
    if($LASTEXITCODE){throw 'Rapid build failed'}
    g++ @common decimal_extract_modular.cpp -o extract_modular.exe @libs
    if($LASTEXITCODE){throw 'Modular build failed'}
    if($Tests){
        foreach($c in 'check_rapid','check_rapid_leaf','check_reduced_tree'){
            $extra=@()
            if($c -eq 'check_rapid'){$extra=@('-DUSE_FLINT')+$objects}
            $exe="./tmp/$c.exe"
            g++ @common "validation/$c.cpp" @extra -o $exe @libs
            if($LASTEXITCODE){throw "Test build failed for $c"}
            & $exe
            if($LASTEXITCODE){throw "Check failed for $c"}
        }
    }
} finally {
    Pop-Location
}
