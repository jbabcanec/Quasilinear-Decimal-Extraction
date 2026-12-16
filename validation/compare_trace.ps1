# Run from the project root with the MSYS2 DLL directory on PATH.
# Reuse the cold benchmark's Windows memory counters, clean process
# directories, CPU-selected y-cruncher worker and decimal digit parser.
param(
    [string]$OutputPath='validation/trace_local.json',
    [string]$YBinary='tmp/ycruncher/y-cruncher v0.8.7.9547b/Binaries/19-ZN2 ~ Kagari.exe',
    [int[]]$Offsets=@(100000,1000000,10000000,100000000),
    [ValidateRange(1,10)][int]$Repeats=3
)
$ErrorActionPreference='Stop'
# Empty positions imports the shared measurement routines without running jobs.
. ./validation/compare_cold.ps1 -Candidate ./extract_cold.exe -Worker $YBinary -Positions @()
$paths.Remove('fused')
$paths.Remove('candidate')
$paths['stream']='extract_cold.exe'
$paths['lean']='extract_lean.exe'
$paths['trace']='extract_trace.exe'
$paths['decimal_extract_trace.cpp']='decimal_extract_trace.cpp'
$paths['trace_harness']='validation/compare_trace.ps1'
$results=[ordered]@{
    processor=$data.processor; omp_num_threads=$env:OMP_NUM_THREADS
    protocol='Sequential fresh processes with empty working directories. 16 threads requested. Twelve decimal digits at one-based N compared with the CPU-selected y-cruncher worker through N+11 in RAM with digit files, hex and verification disabled. Internal compute includes y-cruncher decimal conversion. Process time includes launch through exit. Peak Windows working set and peak private commit in MiB. Rotate order each trial. Trace runs once at ten million and is omitted above that point due to its memory use. No OS cache flush.'
    files=$paths; sha256=[ordered]@{}; runs=@()
}
foreach($key in $paths.Keys) { $results.sha256[$key]=(Get-FileHash -LiteralPath $paths[$key]).Hash }
foreach($N in $Offsets) {
    if ($N -lt 1000 -or $N%50 -ne 0) {throw 'Expected N >= 1000 divisible by 50'}
    $point=[ordered]@{N=$N; digits=$null; trials=@(); summary=[ordered]@{}}
    $buckets=@{}
    for($i=0;$i -lt $Repeats;++$i) {
        $modes=@('stream','lean','decimal')
        if ($N -lt 10000000 -or ($N -eq 10000000 -and !$i)) {$modes+='trace'}
        $order=@(for($j=0;$j -lt $modes.Count;++$j){$modes[($i+$j)%$modes.Count]})
        $sample=[ordered]@{trial=$i+1; order=$order}
        foreach($mode in $order) {
            $sample[$mode]=switch($mode) {
                'stream' {Measure-ColdDirect $N $paths.stream @('--stream','--threads=16')}
                'lean' {Measure-ColdDirect $N $paths.lean @('--stream','--series-in-turn','--threads=16')}
                'decimal' {Measure-ColdDecimal $N}
                'trace' {Measure-ColdDirect $N $paths.trace @('--threads=16')}
            }
            if (!$buckets.ContainsKey($mode)) {$buckets[$mode]=@()}
            $buckets[$mode]+=$sample[$mode]
        }
        if(!$point.digits) {$point.digits=$sample.decimal.digits}
        foreach($mode in $order) {
            if ($sample[$mode].digits -cne $point.digits) {throw "Window mismatch $mode $N"}
        }
        $point.trials+=[pscustomobject]$sample
    }
    foreach($mode in ($buckets.Keys | Sort-Object)) {
        $point.summary[$mode]=Get-ColdSummary $buckets[$mode]
    }
    foreach($key in $paths.Keys) {
        if ($results.sha256[$key] -ne (Get-FileHash -LiteralPath $paths[$key]).Hash) {throw "Changed input $key"}
    }
    $results.runs+=[pscustomobject]$point
    $results | ConvertTo-Json -Depth 15 | Set-Content -LiteralPath $OutputPath -Encoding utf8NoBOM
    Write-Host "Matched $N $($point.digits)"
    Write-Host ($point.summary|ConvertTo-Json -Depth 4 -Compress)
}
