#requires -Version 7.3
# Reuse the existing compact FLINT 3.6.0 adapter. Build the paired-row Delta engine with the minimum-storage planner and wide leaves.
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
    python -B decimal_delta_build.py
    if($LASTEXITCODE){throw 'Generating the Delta adapter failed'}
    python -B decimal_grid_build.py
    if($LASTEXITCODE){throw 'Generating the spectrum planner failed'}
    python -B decimal_billion_build.py
    if($LASTEXITCODE){throw 'Generating wide leaf failed'}
    python -B decimal_fold_build.py
    if($LASTEXITCODE){throw 'Generating folded variant failed'}
    $flags=@('-march=native','-O3','-fno-math-errno','-ffp-contract=off','-I.','-I',"$Prefix/include/flint")
    gcc @flags -DDELTA_PAIR_ROWS -c decimal_delta_fft.c -o tmp/billion_fft.o
    if($LASTEXITCODE){throw 'FFT build failed'}
    gcc @flags -c tmp/grid_chain.c -o tmp/billion_chain.o
    if($LASTEXITCODE){throw 'Chain build failed'}
    if($Tests) {
        gcc @flags -DDELTA_PAIR_ROWS validation/check_delta_fft.c -lflint -lgmp -o tmp/check_delta_pair_fft.exe
        if($LASTEXITCODE){throw 'FFT check build failed'}
        ./tmp/check_delta_pair_fft.exe
        if($LASTEXITCODE){throw 'FFT check failed'}
    }
    $flags=@('-std=c++17','-march=native','-O3','-Wall','-Wextra','-Wno-unused-function','-pthread','-I.','-DUSE_FLINT')
    $link=@('tmp/billion_chain.o','tmp/billion_fft.o','-lopenblas','-lflint','-lgmpxx','-lmpfr','-lgmp')
    g++ @flags tmp/fold_main.cpp @link -o extract_fold.exe
    if($LASTEXITCODE){throw 'Delta build failed'}
    if($Tests) {
        g++ @flags validation/check_delta_chain.cpp @link -o tmp/check_grid_chain.exe
        if($LASTEXITCODE){throw 'Chain check build failed'}
        ./tmp/check_grid_chain.exe
        if($LASTEXITCODE){throw 'Chain check failed'}
        g++ @flags validation/check_fold.cpp @link -o tmp/check_fold.exe
        if($LASTEXITCODE){throw 'Arithmetic check build failed'}
        ./tmp/check_fold.exe
        if($LASTEXITCODE){throw 'Arithmetic check failed'}
        python -B validation/check_billion.py --binary extract_fold.exe
        if($LASTEXITCODE){throw 'Window check failed'}
    }
} finally {
    Pop-Location
    $env:PATH=$oldPath
    $env:OMP_NUM_THREADS=$oldOMP
}
