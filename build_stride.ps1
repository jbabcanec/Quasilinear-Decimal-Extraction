#requires -Version 7.3
# Reuse the existing compact FLINT 3.6.0 adapter. No change to the Rapid binary.
[CmdletBinding()]
param([string]$Prefix='C:/msys64/ucrt64',[switch]$Tests)
$ErrorActionPreference='Stop'
$oldPath=$env:PATH
$env:PATH="$Prefix/bin;"+$oldPath
$oldOMP=$env:OMP_NUM_THREADS
$env:OMP_NUM_THREADS='1'
Push-Location $PSScriptRoot
try {
    if(!(Select-String -Path "$Prefix/include/flint/flint.h" -Pattern '^#define FLINT_VERSION "3\.6\.0"$')){
        throw 'The FFT adapter requires FLINT 3.6.0'
    }
    foreach($part in 'fft','cycle','mpn','sd_ifft'){
        if(!(Test-Path -LiteralPath "tmp/cm_$part.c")){
            & ./build_compact.ps1 -Prefix $Prefix
            break
        }
    }
    python -B decimal_swift_build.py
    if($LASTEXITCODE){throw 'Generating the FFT adapter failed'}
    $flags=@('-march=native','-O3','-fno-math-errno','-ffp-contract=off','-I.','-I',"$Prefix/include/flint")
    foreach($part in 'fft','quotient'){
        gcc @flags -c "decimal_sprint_$part.c" -o "tmp/stride_$part.o"
        if($LASTEXITCODE){throw "C build failed for $part"}
    }
    $flags=@('-std=c++17','-march=native','-O3','-Wall','-Wextra','-Wno-unused-function','-pthread','-I.','-DUSE_FLINT')
    $link=@('tmp/stride_quotient.o','tmp/stride_fft.o','-lopenblas','-lflint','-lgmpxx','-lgmp')
    g++ @flags decimal_extract_stride.cpp @link -o extract_stride.exe
    if($LASTEXITCODE){throw 'Stride build failed'}
    if($Tests) {
        g++ @flags validation/check_stride.cpp @link -o tmp/check_stride.exe
        if($LASTEXITCODE){throw 'Arithmetic check build failed'}
        ./tmp/check_stride.exe
        if($LASTEXITCODE){throw 'Arithmetic check failed'}
        python -B validation/check_stride.py
        if($LASTEXITCODE){throw 'Window check failed'}
    }
} finally {
    Pop-Location
    $env:PATH=$oldPath
    $env:OMP_NUM_THREADS=$oldOMP
}
