# Fresh low-product extractions and a local licensed y-cruncher worker.
param(
    [string]$Binary='./extract_window.exe',
    [string]$YBinary='tmp/ycruncher/y-cruncher v0.8.7.9547b/Binaries/19-ZN2 ~ Kagari.exe',
    [string]$OutputPath='validation/windows_local.json',
    [int[]]$Offsets=@(1000000,10000000,100000000),
    [int]$MaxAgm=10000000,
    [ValidateRange(1,9)][int]$Repeats=1
)
$ErrorActionPreference='Stop'
$env:OMP_NUM_THREADS='1'
. ./validation/compare_cold.ps1 -Candidate $Binary -Control $Binary -Worker $YBinary -Positions @()
$paths.Remove('fused')
$paths['windows_harness']='validation/compare_windows.ps1'
foreach($file in 'decimal_extract_window.cpp','decimal_window_split.hpp') {$paths[$file]=$file}
$out=[ordered]@{
    processor=$data.processor; omp_num_threads=$env:OMP_NUM_THREADS; max_agm=$MaxAgm
    protocol='12 digits from position N. New process, empty working directory, no precomputed digits or residues, OS cache left alone. Each CLI requests 16 threads. Low-product Chudnovsky overlaps the series with a separate root task and denominator preparation. AGM only up to max_agm. y-cruncher uses RAM Chudnovsky through N+11, conversion included, hex, optional verification and output file off. Record internal seconds as ms and launch-to-exit ms. Peak working set and private commit in MiB.'
    files=$paths; sha256=[ordered]@{}; runs=@()
}
foreach($key in $paths.Keys) {$out.sha256[$key]=(Get-FileHash -LiteralPath $paths[$key]).Hash}
foreach($N in $Offsets){
    if ($N -lt 1000 -or $N%50 -ne 0) {throw 'Expected N >= 1000 divisible by 50'}
    $point=[ordered]@{N=$N; digits=$null; trials=@(); summary=[ordered]@{}}
    $modes=@('direct','decimal')
    if ($N -le $MaxAgm) {$modes+='agm'}
    for($i=0;$i -lt $Repeats;++$i) {
        $order=@(for($j=0;$j -lt $modes.Count;++$j){$modes[($i+$j)%$modes.Count]})
        $trial=[ordered]@{order=$order}
        foreach($mode in $order) {
            $trial[$mode]=switch ($mode) {
                'direct' {Measure-ColdDirect $N $Binary @('--threads=16')}
                'agm' {Measure-ColdDirect $N $Binary @('--threads=16','--agm')}
                'decimal' {Measure-ColdDecimal $N}
            }
            if (!$point.digits) {$point.digits=$trial[$mode].digits}
            if ($trial[$mode].digits -cne $point.digits) {throw "Window mismatch $N $mode"}
            Write-Host "$N $mode $($point.digits) $($trial[$mode].compute_ms) ms $($trial[$mode].peak_MiB) MiB"
        }
        if($trial.direct.stats.engine -ne 'low-product' -or
           ($trial.agm -and $trial.agm.stats.engine -ne 'low-product-agm')){throw 'Unexpected engine'}
        $point.trials+=[pscustomobject]$trial
    }
    foreach($mode in $modes) {$point.summary[$mode]=Get-ColdSummary $point.trials.$mode}
    foreach($key in $paths.Keys) {
        if($out.sha256[$key] -ne (Get-FileHash -LiteralPath $paths[$key]).Hash) {throw "Changed input $key"}
    }
    $out.runs+=[pscustomobject]$point
    $out | ConvertTo-Json -Depth 15 | Set-Content -LiteralPath $OutputPath -Encoding utf8NoBOM
}
