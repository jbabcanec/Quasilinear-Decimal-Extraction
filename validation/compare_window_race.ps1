# One fresh executable per request, with shared measurement and verification
# routines from compare_cold.ps1. Compare two independent extractors.
param(
    [string]$Binary='./extract_speed.exe',
    [string]$Window='./extract_window.exe',
    [string]$YBinary='tmp/ycruncher/y-cruncher v0.8.7.9547b/Binaries/19-ZN2 ~ Kagari.exe',
    [string]$OutputPath='validation/window_race_local.json',
    [int[]]$Offsets=@(10000000,100000000),
    [ValidateRange(1,15)][int]$Repeats=3,
    [ValidateRange(1,15)][int]$LargeRepeats=1
)
$ErrorActionPreference='Stop'
. ./validation/compare_cold.ps1 -Candidate $Binary -Control $Binary -Worker $YBinary -Positions @()
$paths.Remove('fused')
$paths['race_harness']='validation/compare_window_race.ps1'
$paths['window']=$Window
foreach($file in 'decimal_extract_window.cpp','decimal_window_split.hpp') {$paths[$file]=$file}
$result=[ordered]@{
    processor=$data.processor; omp_num_threads=$env:OMP_NUM_THREADS
    protocol='Rotate three modes, sequential fresh processes, empty working directories, no OS cache flush. Compare the three-term extractor to the low-product extractor. Check 12 decimal digits at one-based N against y-cruncher Kagari through N+11, in RAM with digit file, hex and verification disabled. Request 16 threads each. Internal time includes decimal conversion. Process time includes launch through exit. Peak working set and private commit in MiB.'
    files=$paths; sha256=[ordered]@{}; runs=@()
}
foreach($key in $paths.Keys) {$result.sha256[$key]=(Get-FileHash -LiteralPath $paths[$key]).Hash}
$modes=@('direct','decimal','speed')
foreach($N in $Offsets) {
    if($N -lt 1000 -or $N%50 -ne 0) {throw 'Expected N >= 1000 divisible by 50'}
    $point=[ordered]@{N=$N; digits=$null; trials=@(); summary=[ordered]@{}}
    $count=if($N -ge 100000000){$LargeRepeats}else{$Repeats}
    for($i=0;$i -lt $count;++$i) {
        $order=@(for($j=0;$j -lt 3;++$j){$modes[($i+$j)%3]})
        if($i%6 -ge 3) {[array]::Reverse($order)}
        $sample=[ordered]@{trial=$i+1; order=$order}
        foreach($mode in $order) {
            if($mode -eq 'decimal') {$sample[$mode]=Measure-ColdDecimal $N}
            elseif($mode -eq 'direct') {
                $sample[$mode]=Measure-ColdDirect $N $Window @('--threads=16')
                if ($sample[$mode].stats.engine -ne 'low-product') {throw "Unexpected window method"}
            }
            else {
                $sample[$mode]=Measure-ColdDirect $N $Binary @("--$mode","--threads=16")
                if ($sample[$mode].stats.engine -ne "three-term-$mode") {throw "Unexpected mode $mode"}
            }
        }
        if(!$point.digits) {$point.digits=$sample.decimal.digits}
        foreach($mode in $order) {
            if($sample[$mode].digits -cne $point.digits) {throw "Window mismatch $mode $N"}
        }
        $point.trials+=[pscustomobject]$sample
    }
    foreach($mode in $modes) {$point.summary[$mode]=Get-ColdSummary $point.trials.$mode}
    foreach($key in $paths.Keys) {
        if($result.sha256[$key] -ne (Get-FileHash -LiteralPath $paths[$key]).Hash) {throw "Input changed $key"}
    }
    $result.runs+=[pscustomobject]$point
    $result | ConvertTo-Json -Depth 15 | Set-Content -LiteralPath $OutputPath -Encoding utf8NoBOM
    Write-Host "Matched $N $($point.digits)"
    Write-Host ($point.summary | ConvertTo-Json -Depth 4 -Compress)
}

