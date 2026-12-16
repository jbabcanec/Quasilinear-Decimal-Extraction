# Small single-thread identity trial. Reuse the decimal worker and counters.
param(
    [string]$Binary='./extract_cyclotomic.exe',
    [string]$YBinary='tmp/ycruncher/y-cruncher v0.8.7.9547b/Binaries/19-ZN2 ~ Kagari.exe',
    [string]$OutputPath='validation/cyclotomic_local.json'
)
$ErrorActionPreference='Stop'
. ./validation/compare_cold.ps1 -Candidate $Binary -Control $Binary -Worker $YBinary -Positions @()
$result=[ordered]@{
    processor=$data.processor; omp_num_threads=$env:OMP_NUM_THREADS
    protocol='One sample each, fresh process and empty working directory. Cyclotomic uses one thread, y-cruncher requests 16 and computes through N+11 with decimal conversion included. OS cache left alone. Peak working set and private commit in MiB.'
    files=[ordered]@{candidate=$Binary;decimal=$YBinary;source='decimal_extract_cyclotomic.cpp';harness=$PSCommandPath;common='validation/compare_cold.ps1'}
    sha256=[ordered]@{};runs=@()
}
foreach($key in $result.files.Keys) {$result.sha256[$key]=(Get-FileHash -LiteralPath $result.files[$key]).Hash}
foreach($N in 10000,50000) {
    $sample=[ordered]@{N=$N;cyclotomic=Measure-ColdDirect $N $Binary @();decimal=Measure-ColdDecimal $N}
    if($sample.cyclotomic.stats.engine -ne 'cyclotomic' -or $sample.cyclotomic.digits -cne $sample.decimal.digits) {
        throw "Unexpected result at $N"
    }
    $result.runs+=[pscustomobject]$sample
    Write-Host "$N $($sample.cyclotomic.digits) $($sample.cyclotomic.compute_ms) ms vs $($sample.decimal.compute_ms) ms"
}
foreach($key in $result.files.Keys) {
    if($result.sha256[$key] -ne (Get-FileHash -LiteralPath $result.files[$key]).Hash) {throw "Input changed $key"}
}
$result | ConvertTo-Json -Depth 12 | Set-Content -LiteralPath $OutputPath -Encoding utf8NoBOM
