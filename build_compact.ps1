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
    # FLINT 3.6.0 by Daniel Schultz and Fredrik Johansson, LGPL-3.0-or-later.
    # Apply only to the hash-checked local copy. Keep the older CPU build
    # and its generated files intact so its benchmark hashes still verify.
    $source=(Get-Content -LiteralPath tmp/cpu_mpn_mul.c -Raw).Replace("`r`n","`n")
    function Edit-KernelRange([string]$Text,[string]$Begin,[string]$End,[string]$Body) {
        $a=$Text.IndexOf($Begin,[StringComparison]::Ordinal)
        if($a -lt 0){throw "Missing start marker $Begin"}
        $b=$Text.IndexOf($End,$a+$Begin.Length,[StringComparison]::Ordinal)
        if($b -lt 0){throw "Missing end marker $End"}
        $Text.Substring(0,$a)+$Body+"`n"+$Text.Substring($b)
    }
    $source=Edit-KernelRange $source '#define CODE(ir)' '#define N_CDIV' '#include "decimal_next_radix.h"'
    $source=$source.Replace('#define DEFINE_IT(NP, N, M)',"#include `"decimal_next_crt.h`"`n#define DEFINE_IT(NP, N, M)")
    $source=$source.Replace('    ulong zn_start = start_easy', "    NEXT_TABLE(NP, N) \`n    ulong zn_start = start_easy")
    $source=$source.Replace('CAT(_reduce_big_sum, N)(r, t, crt_data_prod_primes(Rcrts + np - 1));','CAT(next_reduce,N)(r,t,table,inv,lz);')
    $source=$source.Replace('static void fft_worker_func(void* varg)', "void next_convolve(sd_fft_ctx_t,double*,double*,ulong,ulong,ulong,ulong,ulong,int);`nstatic void fft_worker_func(void* varg)")
    $call='        NMOD_RED2(m, X->cop >> (FLINT_BITS - X->depth), X->cop << X->depth, Q->mod);
        m = nmod_inv(m, Q->mod);
        next_convolve(Q,X->abuf,X->bbuf,m,X->depth,X->atrunc,X->btrunc,X->ztrunc,X->squaring);'
    $source=Edit-KernelRange $source "        if (!X->squaring)`n            sd_fft_trunc(Q, X->bbuf," '    } while (X = X->next, X != NULL);' $call
    $source=$source.Replace('void mpn_ctx_mpn_mul(mpn_ctx_t R, ', "#include `"decimal_compact_scratch.h`"`nvoid cpu_fft_product(")
    $source=$source.Replace('    ulong zn, alen, blen, zlen, atrunc, btrunc, ztrunc, depth, stride;', "    mpn_ctx_struct *R=shared;`n    ulong zn, alen, blen, zlen, atrunc, btrunc, ztrunc, depth, stride;")
    $source=$source.Replace('mpn_ctx_fit_buffer(R, ','reserve_workspace(')
    $source=$source.Replace('    flint_free(worker_struct_buffer);',"    cpu_fft_release();`n    flint_free(worker_struct_buffer);")
    # Squaring needs only the transform of the first operand.
    $source=$source.Replace('reserve_workspace(2*P.np','reserve_workspace((squaring?1:2)*P.np')
    $source=$source.Replace('bbuf = abuf + P.np*stride;','bbuf=squaring?abuf:abuf+P.np*stride;')
    # Keep the inverse butterfly dispatch pointer local to each thread.
    (Get-Content tmp/cpu_sd_ifft.c -Raw).Replace('static void (*fxn)(', 'void (*fxn)(') |
        Set-Content tmp/cm_sd_ifft.c -Encoding utf8NoBOM -NoNewline
    (Get-Content decimal_next_fft.c -Raw).Replace('tmp/cpu_sd_ifft.c','tmp/cm_sd_ifft.c') |
        Set-Content tmp/cm_fft.c -Encoding utf8NoBOM -NoNewline
    $source | Set-Content -LiteralPath tmp/cm_mpn.c -Encoding utf8NoBOM -NoNewline
    (Get-Content decimal_cpu_cycle.c -Raw).Replace('#include "tmp/cpu_fast.c"','#include "tmp/cm_mpn.c"') |
        Set-Content tmp/cm_cycle.c -Encoding utf8NoBOM -NoNewline
    $flags=@('-march=native','-O3','-fno-math-errno','-ffp-contract=off','-I.','-I',"$Prefix/include/flint")
    $objects=@()
    foreach($c in 'decimal_compact_quotient','tmp/cm_fft'){
        $obj=if($c -eq 'decimal_compact_quotient'){'tmp/cm_quotient.o'}else{'tmp/cm_fft.o'}
        gcc @flags -c "$c.c" -o $obj
        if($LASTEXITCODE){throw "C build failed for $c"}
        $objects+=$obj
    }
    if($Tests) {
        gcc @flags validation/check_compact_crt.c tmp/cm_fft.o -o tmp/check_compact_crt.exe -lopenblas -lflint -lgmp
        if($LASTEXITCODE){throw "CRT test build failed"}
        ./tmp/check_compact_crt.exe
        if($LASTEXITCODE){throw "CRT boundary or residue check failed ($LASTEXITCODE)"}
    }
    $targets=@('decimal_extract_compact')
    if($Tests){$targets+=@('validation/check_compact_tree','validation/check_compact_factor','validation/check_compact')}
    foreach($c in $targets){
        $exe=if($c -eq 'decimal_extract_compact'){'./extract_compact.exe'}else{'./tmp/'+[IO.Path]::GetFileName($c)+'.exe'}
        g++ -std=c++17 -march=native -O3 -Wall -Wextra -Wno-unused-function -pthread -DUSE_FLINT -I. "$c.cpp" @objects -o $exe -lopenblas -lflint -lgmpxx -lgmp
        if($LASTEXITCODE){throw "C++ build failed for $c"}
        if($c -like 'validation/*'){
            & $exe
            if($LASTEXITCODE){throw "Check failed for $c"}
        }
    }
} finally {
    Pop-Location
}
