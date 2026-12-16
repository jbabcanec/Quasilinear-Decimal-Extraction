# Three fresh processes per round. Use local y-cruncher with an accepted license.
param(
    [string]$Halves='./extract_halves.exe',
    [string]$Band='./extract_window.exe',
    [string]$YBinary='tmp/ycruncher/y-cruncher v0.8.7.9547b/Binaries/19-ZN2 ~ Kagari.exe',
    [string]$OutputPath='validation/halves_local.json',
    [int[]]$Offsets=@(1000000,10000000,100000000),
    [ValidateRange(1,9)][int]$Repeats=3,
    [ValidateRange(0,60)][int]$RestSeconds=5
)
$ErrorActionPreference='Stop'
$env:OMP_NUM_THREADS='1'
. ./validation/compare_cold.ps1 -Candidate $Halves -Control $Band -Worker $YBinary -Positions @()
$paths.Remove('fused')
$paths['band']=$Band
$paths['comparison']=$PSCommandPath
foreach($file in 'decimal_extract_window.cpp','decimal_window_split.hpp','decimal_window_edges.hpp','decimal_window_band.hpp','decimal_extract_halves.cpp','decimal_halves_split.hpp','decimal_halves_factors.hpp'){
    $paths[$file]=$file
}
$out=[ordered]@{
    processor=$data.processor;omp_num_threads=$env:OMP_NUM_THREADS;rest_seconds_at_100M=$RestSeconds
    protocol='Three-way rotation using separate new processes and empty working directories. No saved digits or prime tables, no OS cache flush. Each requests 16 threads. The y-cruncher Kagari worker computes through N+11 using Chudnovsky in RAM including conversion, optional verification off, no hex and no digit files. Verify all 12 digits. Compute and process times in ms, peak working set and private commit in MiB. For N>=100M rest before every timed program, outside the timer.'
    files=$paths;sha256=[ordered]@{};runs=@()
}
foreach($key in $paths.Keys){$out.sha256[$key]=(Get-FileHash -LiteralPath $paths[$key]).Hash}
$modes=@('halves','decimal','band')
foreach($N in $Offsets){
    if($N -lt 1000 -or $N%50 -ne 0){throw 'Expected N >= 1000 divisible by 50'}
    $point=[ordered]@{N=$N;digits=$null;trials=@();summary=[ordered]@{}}
    for($i=0;$i -lt $Repeats;++$i) {
        $order=@(for($j=0;$j -lt $modes.Count;++$j){$modes[($i+$j)%$modes.Count]})
        $trial=[ordered]@{order=$order}
        foreach($mode in $order){
            if($N -ge 100000000 -and $RestSeconds){Start-Sleep -Seconds $RestSeconds}
            $v=switch ($mode){
                'halves' {Measure-ColdDirect $N $Halves @('--threads=16')}
                'decimal' {Measure-ColdDecimal $N}
                'band' {Measure-ColdDirect $N $Band @('--threads=16','--edges','--band')}
            }
            if($mode -eq 'band' -and ($v.stats.engine -ne 'low-product-edges' -or !$v.stats.band)){throw 'Expected the previous band mode'}
            if($mode -eq 'halves' -and $v.stats.engine -ne 'halves'){throw 'Expected halves'}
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
