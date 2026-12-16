# Run from the project root. Use the installed, licensed y-cruncher worker.
param(
    [string]$Binary='./extract_atoms.exe',
    [string]$YBinary='tmp/ycruncher/y-cruncher v0.8.7.9547b/Binaries/19-ZN2 ~ Kagari.exe',
    [string]$OutputPath='validation/atoms_local.json',
    [int[]]$Offsets=@(1000000,10000000,100000000),
    [int]$RowLimit=0
)
$ErrorActionPreference='Stop'
$env:OMP_NUM_THREADS='1'
. ./validation/compare_cold.ps1 -Candidate $Binary -Control $Binary -Worker $YBinary -Positions @()
$paths.Remove('fused')
$paths['atoms_harness']='validation/compare_atoms.ps1'
foreach($file in 'decimal_extract_atoms.cpp','decimal_atom_groups.hpp','decimal_atom_corrections.hpp','decimal_atom_factorial.hpp') {$paths[$file]=$file}
$out=[ordered]@{
    processor=$data.processor; omp_num_threads=$env:OMP_NUM_THREADS; row_limit=$RowLimit
    protocol='One fresh process each per position, 16 threads requested, empty working directories, no cache flush. Exact decimal match at one-based N against y-cruncher RAM Chudnovsky through N+11 with optional verification, hex and digit-file output disabled. Compute includes decimal conversion. Peak Windows working set and peak private commit in MiB. No prepared data.'
    files=$paths; sha256=[ordered]@{}; runs=@()
}
foreach($key in $paths.Keys) {$out.sha256[$key]=(Get-FileHash -LiteralPath $paths[$key]).Hash}
foreach($N in $Offsets){
    if ($N -lt 1000 -or $N%50 -ne 0) {throw 'Expected N >= 1000 divisible by 50'}
    $decimal=Measure-ColdDecimal $N
    Write-Host "y-cruncher N=$N $($decimal.digits) $($decimal.compute_ms) ms $($decimal.peak_MiB) MiB"
    $direct=Measure-ColdDirect $N $Binary @('--threads=16',"--row-limit=$RowLimit")
    if($direct.stats.engine -ne 'prime-atoms' -or $direct.digits -cne $decimal.digits) {throw "Discrepancy at $N"}
    $out.runs+=[pscustomobject]@{N=$N; direct=$direct; decimal=$decimal}
    foreach($key in $paths.Keys) {
        if($out.sha256[$key] -ne (Get-FileHash -LiteralPath $paths[$key]).Hash) {throw "Changed input $key"}
    }
    $out | ConvertTo-Json -Depth 15 | Set-Content -LiteralPath $OutputPath -Encoding utf8NoBOM
    Write-Host "Matched N=$N $($direct.digits) $($direct.compute_ms) ms $($direct.peak_MiB) MiB"
}
