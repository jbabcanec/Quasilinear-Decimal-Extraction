# Small direct tests. The two theta modes and squared means each use one
# FLINT thread. The faster CPU control and Kagari use the 16-thread settings.
param(
    [string]$Theta='./extract_theta.exe',
    [string]$Means='./extract_means.exe',
    [string]$Halves='./extract_halves.exe',
    [string]$YBinary='tmp/ycruncher/y-cruncher v0.8.7.9547b/Binaries/19-ZN2 ~ Kagari.exe',
    [string]$OutputPath='validation/theta_local.json',
    [int[]]$Offsets=@(10000,100000,1000000),
    [ValidateRange(1,9)][int]$Repeats=3
)
$ErrorActionPreference='Stop'
$env:OMP_NUM_THREADS='1'
. ./validation/compare_cold.ps1 -Candidate $Theta -Control $Halves -Worker $YBinary -Positions @()
$paths.Remove('fused')
$paths['halves']=$Halves
$paths['means']=$Means
$paths['comparison']=$PSCommandPath
foreach($file in 'validation/check_theta.cpp','validation/check_theta.py','decimal_extract_theta.cpp','decimal_extract_means.cpp','decimal_window_split.hpp','decimal_window_edges.hpp','decimal_window_band.hpp','decimal_extract_halves.cpp','decimal_halves_split.hpp','decimal_halves_factors.hpp'){
    $paths[$file]=$file
}
$out=[ordered]@{
    processor=$data.processor;omp_num_threads=$env:OMP_NUM_THREADS
    protocol='Fresh processes and empty working directories. No saved data or OS cache flush. New Jacobi backends and squared means use one thread. CPU equal halves and Kagari use 16. Y uses RAM Chudnovsky through N+11, including decimal conversion, hex, verification and digit file disabled. All twelve digits checked. Compute and process elapsed ms, Windows peak working set and peak commit MiB. The explicit sparse sum runs only through 100000. Short samples are for a mathematical check.'
    files=$paths;sha256=[ordered]@{};runs=@()
}
foreach($key in $paths.Keys){$out.sha256[$key]=(Get-FileHash -LiteralPath $paths[$key]).Hash}
foreach($N in $Offsets){
    $modes=@('theta','decimal','sparse','means','halves')
    if($N -gt 100000){$modes=@('theta','decimal','means','halves')}
    if($N -lt 1000 -or $N%50 -ne 0){throw 'Expected N >= 1000 divisible by 50'}
    $point=[ordered]@{N=$N;digits=$null;trials=@();summary=[ordered]@{}}
    for($i=0;$i -lt $Repeats;++$i) {
        $order=@(for($j=0;$j -lt $modes.Count;++$j){$modes[($i+$j)%$modes.Count]})
        $trial=[ordered]@{order=$order}
        foreach($mode in $order){
            $v=switch ($mode){
                'theta' {Measure-ColdDirect $N $Theta @()}
                'sparse' {Measure-ColdDirect $N $Theta @('--sparse')}
                'means' {Measure-ColdDirect $N $Means @('--threads=1')}
                'halves' {Measure-ColdDirect $N $Halves @('--threads=16')}
                'decimal' {Measure-ColdDecimal $N}
            }
            if($mode -in 'theta','sparse') {
                if($v.stats.engine -ne 'theta-root' -or $v.stats.sparse -ne ($mode -eq 'sparse')){throw 'Incorrect backend'}
            }
            if(!$point.digits){$point.digits=$v.digits}
            if($v.digits -cne $point.digits){throw "Window mismatch $N $mode"}
            $trial[$mode]=$v
            Write-Host "$N $mode $($v.digits) $($v.compute_ms) ms $($v.peak_MiB) MiB"
        }
        $point.trials+=[pscustomobject]$trial
    }
    foreach($mode in $modes){$point.summary[$mode]=Get-ColdSummary $point.trials.$mode}
    foreach($key in $paths.Keys){if((Get-FileHash -LiteralPath $paths[$key]).Hash -ne $out.sha256[$key]){throw "Changed file $key"}}
    $out.runs+=[pscustomobject]$point
    $out|ConvertTo-Json -Depth 15|Set-Content -LiteralPath $OutputPath -Encoding utf8NoBOM
}
