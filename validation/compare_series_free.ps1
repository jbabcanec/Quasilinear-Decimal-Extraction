# Rotate fresh decimal extraction trials. Run from project root in PowerShell 7 x64.
param(
    [string]$Window='./extract_window.exe',
    [string]$Means='./extract_means.exe',
    [string]$Split='./extract_cyclotomic_split.exe',
    [string]$YBinary='tmp/ycruncher/y-cruncher v0.8.7.9547b/Binaries/19-ZN2 ~ Kagari.exe',
    [string]$OutputPath='validation/series_free_local.json',
    [int[]]$Offsets=@(100000,1000000,10000000,100000000),
    [ValidateRange(1,9)][int]$Repeats=1,
    [switch]$IncludeLargeOriginal
)
$ErrorActionPreference='Stop'
$env:OMP_NUM_THREADS='1'
. ./validation/compare_cold.ps1 -Candidate $Window -Control $Means -Worker $YBinary -Positions @()
$paths.Remove('fused')
$paths['means']=$Means
$paths['cyclotomic']=$Split
$paths['series_free_harness']=$PSCommandPath
foreach($name in 'decimal_extract_window.cpp','decimal_window_split.hpp','decimal_window_edges.hpp','decimal_extract_means.cpp','decimal_cyclotomic_core.hpp','decimal_extract_cyclotomic_split.cpp') {
    $paths[$name]=$name
}
$out=[ordered]@{
    processor=$data.processor;omp_num_threads=$env:OMP_NUM_THREADS
    protocol='Independent fresh processes, empty working directories, no prepared data and no OS cache flush. Check all 12 digits. Each CLI requests 16 threads except the single-thread cyclotomic split. y-cruncher Kagari RAM Chudnovsky computes through N+11 with decimal conversion, hex and digit files off, optional verification off. Internal compute and process launch to exit in ms, peak working set and private commit in MiB. AGM variants through 10M, cyclotomic split through 1M.'
    files=$paths;sha256=[ordered]@{};runs=@()
}
foreach($key in $paths.Keys){$out.sha256[$key]=(Get-FileHash -LiteralPath $paths[$key]).Hash}
foreach($N in $Offsets){
    if ($N -lt 1000 -or $N%50 -ne 0) {throw 'Expected N >= 1000 divisible by 50'}
    $point=[ordered]@{N=$N;digits=$null;trials=@();summary=[ordered]@{}}
    $modes=@('edges','decimal')
    if($IncludeLargeOriginal -or $N -le 10000000){$modes+='base'}
    if($N -le 10000000){$modes+=@('squared','agm')}
    if($N -le 1000000){$modes+='split'}
    for($i=0;$i -lt $Repeats;++$i) {
        $order=@(for($j=0;$j -lt $modes.Count;++$j){$modes[($i+$j)%$modes.Count]})
        $trial=[ordered]@{order=$order}
        foreach($mode in $order){
            $value=switch ($mode) {
                'edges'   {Measure-ColdDirect $N $Window @('--threads=16','--edges')}
                'decimal' {Measure-ColdDecimal $N}
                'base'    {Measure-ColdDirect $N $Window @('--threads=16')}
                'squared' {Measure-ColdDirect $N $Means @('--threads=16')}
                'agm'     {Measure-ColdDirect $N $Window @('--threads=16','--agm')}
                'split'   {Measure-ColdDirect $N $Split @()}
            }
            $expected=@{edges='low-product-edges';base='low-product';squared='squared-means';agm='low-product-agm';split='cyclotomic-split'}
            if($mode -ne 'decimal' -and $value.stats.engine -ne $expected[$mode]) {throw "Unexpected engine $mode"}
            if(!$point.digits){$point.digits=$value.digits}
            if($value.digits -cne $point.digits){throw "Window mismatch $N $mode"}
            $trial[$mode]=$value
            Write-Host "$N $mode $($value.digits) $($value.compute_ms) ms $($value.peak_MiB) MiB"
        }
        $point.trials+=[pscustomobject]$trial
    }
    foreach($mode in $modes){$point.summary[$mode]=Get-ColdSummary $point.trials.$mode}
    foreach($key in $paths.Keys){if((Get-FileHash -LiteralPath $paths[$key]).Hash -ne $out.sha256[$key]) {throw "Changed file $key"}}
    $out.runs+=[pscustomobject]$point
    $out | ConvertTo-Json -Depth 15 | Set-Content -LiteralPath $OutputPath -Encoding utf8NoBOM
}
