# Fresh runs of the optimized extractor and local y-cruncher decimal worker.
param(
    [string]$Window='./extract_window.exe',
    [string]$YBinary='tmp/ycruncher/y-cruncher v0.8.7.9547b/Binaries/19-ZN2 ~ Kagari.exe',
    [string]$OutputPath='validation/band_local.json',
    [int[]]$Offsets=@(1000000,10000000,100000000),
    [ValidateRange(1,9)][int]$Repeats=3,
    [ValidateRange(1,9)][int]$LargeRepeats=2
)
$ErrorActionPreference='Stop'
$env:OMP_NUM_THREADS='1'
. ./validation/compare_cold.ps1 -Candidate $Window -Control $Window -Worker $YBinary -Positions @()
$paths.Remove('fused')
$paths['band_harness']=$PSCommandPath
foreach($file in 'decimal_extract_window.cpp','decimal_window_split.hpp','decimal_window_edges.hpp','decimal_window_band.hpp'){$paths[$file]=$file}
$out=[ordered]@{
    processor=$data.processor;omp_num_threads=$env:OMP_NUM_THREADS
    protocol='Alternate order, new process and empty working directory per sample. No saved digits or prepared residues. OS cache left alone. Both request 16 threads. y-cruncher Kagari RAM Chudnovsky through N+11, decimal conversion included, optional verification, hex and digit files disabled. Compare all 12 digits. Internal compute and launch through exit in ms. Peak working set and private commit in MiB.'
    files=$paths;sha256=[ordered]@{};runs=@()
}
foreach($key in $paths.Keys){$out.sha256[$key]=(Get-FileHash -LiteralPath $paths[$key]).Hash}
foreach($N in $Offsets){
    if($N -lt 1000 -or $N%50 -ne 0){throw 'Expected N >= 1000 divisible by 50'}
    $point=[ordered]@{N=$N;digits=$null;trials=@();summary=[ordered]@{}}
    $runs=if($N -ge 100000000){$LargeRepeats}else{$Repeats}
    for($i=0;$i -lt $runs;++$i) {
        $order=@('band','decimal')
        if($i%2){[array]::Reverse($order)}
        $trial=[ordered]@{order=$order}
        foreach($mode in $order){
            if($mode -eq 'decimal') {$v=Measure-ColdDecimal $N}
            else {
                $v=Measure-ColdDirect $N $Window @('--threads=16','--edges','--band')
                if($v.stats.engine -ne 'low-product-edges' -or $v.stats.band -ne $true){throw "Missing --edges --band"}
            }
            if(!$point.digits){$point.digits=$v.digits}
            if($v.digits -cne $point.digits){throw "Window mismatch $N $mode"}
            $trial[$mode]=$v
            Write-Host "$N $mode $($v.digits) $($v.compute_ms) ms $($v.peak_MiB) MiB"
        }
        $point.trials+=[pscustomobject]$trial
    }
    foreach($mode in 'band','decimal'){$point.summary[$mode]=Get-ColdSummary $point.trials.$mode}
    foreach($key in $paths.Keys){if((Get-FileHash -LiteralPath $paths[$key]).Hash -ne $out.sha256[$key]){throw "Changed file $key"}}
    $out.runs+=[pscustomobject]$point
    $out|ConvertTo-Json -Depth 15|Set-Content -LiteralPath $OutputPath -Encoding utf8NoBOM
}
