#requires -Version 7.3
# Windows x64, MSYS2 UCRT64, FLINT 3.6.0, GMP, AVX2/FMA.
# The three upstream source files are compiler inputs only.
[CmdletBinding()]
param([string]$Prefix="C:/msys64/ucrt64",[switch]$Tests)
$ErrorActionPreference='Stop'
$env:PATH="$Prefix/bin;"+$env:PATH
Push-Location $PSScriptRoot
try {
    if(!(Test-Path tmp)){New-Item -ItemType Directory -Path tmp | Out-Null}
    if(!(Select-String -Path "$Prefix/include/flint/flint.h" -Pattern '^#define FLINT_VERSION "3\.6\.0"$')){
        throw "The FFT adapter needs FLINT 3.6.0."
    }
    $src="https://raw.githubusercontent.com/flintlib/flint/v3.6.0/src/fft_small"
    $hashes=@{
        'mpn_mul'='87B488713D6EFB63532D21AC0F442AC9B28C773EAC89352B240E11B379C7C728'
        'sd_fft'='9FDBC9E747D40E04EFDB2CB224B921ED84C02A04639864B2658E7E579DE03106'
        'sd_ifft'='0DE83D98361CD49C7F721925279B8CBED8B7CF3C003AF1D9B65563EAEE7ED8C3'
    }
    foreach($name in $hashes.Keys){
        $file="tmp/cpu_$name.c"
        if(!(Test-Path -LiteralPath $file)){
            Invoke-WebRequest "$src/$name.c" -OutFile $file
        }
        if((Get-FileHash $file).Hash -ne $hashes[$name]){throw "Wrong FLINT source checksum for $file"}
    }
    # FLINT 3.6.0, Daniel Schultz and Fredrik Johansson, LGPL-3.0-or-later.
    # Expose the product kernel with a shared context and private scratch.
    $source=Get-Content -LiteralPath tmp/cpu_mpn_mul.c -Raw
    $source=$source.Replace('void mpn_ctx_mpn_mul(mpn_ctx_t R, ', "#include `"decimal_cpu_scratch.h`"`nvoid cpu_fft_product(")
    $source=$source.Replace('    ulong zn, alen, blen, zlen, atrunc, btrunc, ztrunc, depth, stride;', "    mpn_ctx_struct *R=shared;`n    ulong zn, alen, blen, zlen, atrunc, btrunc, ztrunc, depth, stride;")
    $source=$source.Replace('mpn_ctx_fit_buffer(R, ','reserve_workspace(')
    $source=$source.Replace('    flint_free(worker_struct_buffer);',"    cpu_fft_release();`n    flint_free(worker_struct_buffer);")
    $source | Set-Content -LiteralPath tmp/cpu_fast.c -Encoding utf8NoBOM -NoNewline
    $flags=@('-march=native','-O3','-fno-math-errno','-ffp-contract=off','-I.','-I',"$Prefix/include/flint")
    $objects=@()
    foreach($c in 'decimal_cpu_cycle','tmp/cpu_sd_fft','tmp/cpu_sd_ifft'){
        $obj="tmp/"+[IO.Path]::GetFileName($c)+".o"
        gcc @flags -c "$c.c" -o $obj
        if($LASTEXITCODE){throw "C build failed for $c"}
        $objects+=$obj
    }
    $targets=@('decimal_extract_cpu')
    if($Tests){$targets+=@('validation/check_cpu_tiles','validation/check_cpu_cycle','validation/check_cpu')}
    foreach($c in $targets){
        $exe=if($c -eq 'decimal_extract_cpu'){'./extract_cpu.exe'}else{'./tmp/'+[IO.Path]::GetFileName($c)+'.exe'}
        g++ -std=c++17 -march=native -O3 -Wall -Wextra -Wno-unused-function -pthread -DUSE_FLINT -I. "$c.cpp" @objects -o $exe -lflint -lgmpxx -lgmp
        if($LASTEXITCODE){throw "C++ build failed for $c"}
        if($c -like 'validation/*'){
            & $exe
            if($LASTEXITCODE){throw "Check failed for $c"}
        }
    }
} finally {
    Pop-Location
}
