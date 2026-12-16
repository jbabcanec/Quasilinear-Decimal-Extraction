# Isolate time spent inside square_sum. Run from the project root.
param(
    [string]$Squares='./extract_squares.exe',
    [string]$YBinary='tmp/ycruncher/y-cruncher v0.8.7.9547b/Binaries/19-ZN2 ~ Kagari.exe',
    [string]$OutputPath='validation/squares_local.json',
    [int]$N=10000
)
$ErrorActionPreference='Stop'
$env:OMP_NUM_THREADS='1'
. ./validation/compare_cold.ps1 -Candidate $Squares -Control $Squares -Worker $YBinary -Positions @()
if($N -lt 1000 -or $N%50 -ne 0){throw 'Expected N >= 1000 divisible by 50'}
$files=[ordered]@{candidate=$Squares;decimal=$YBinary;comparison=$PSCommandPath;harness='validation/compare_cold.ps1'}
foreach($file in 'decimal_extract_squares.cpp','decimal_window_band.hpp','validation/check_squares.py','validation/check_square_sum.cpp'){
    $files[$file]=$file
}
$out=[ordered]@{
    processor=$data.processor;omp_num_threads=$env:OMP_NUM_THREADS;N=$N
    protocol='Three fresh empty-directory pairs on Windows x64. GMP-only extractor on one thread and RAM Chudnovsky in Kagari on 16 tasks, decimal through N+11. Compare all 12 digits, including leading zeros. Elapsed milliseconds, peak working set and commit in MiB. Extractor internal stats in seconds.'
    files=$files;sha256=[ordered]@{};trials=@()
}
foreach($key in $files.Keys){$out.sha256[$key]=(Get-FileHash -LiteralPath $files[$key]).Hash}
for($i=0;$i -lt 3;++$i){
    if($i%2){$y=Measure-ColdDecimal $N}
    $v=Measure-ColdDirect $N $Squares @()
    if(!($i%2)){$y=Measure-ColdDecimal $N}
    if($v.digits -cne $y.digits -or $v.stats.engine -ne 'integer-squares'){throw 'Mismatching results'}
    $out.trials+=[pscustomobject]@{decimal_first=[bool]($i%2);squares=$v;decimal=$y}
}
$out.summary=[ordered]@{squares=(Get-ColdSummary $out.trials.squares);decimal=(Get-ColdSummary $out.trials.decimal)}
foreach($key in $files.Keys){if((Get-FileHash -LiteralPath $files[$key]).Hash -ne $out.sha256[$key]){throw "Changed file $key"}}
$out|ConvertTo-Json -Depth 12|Set-Content -LiteralPath $OutputPath -Encoding utf8NoBOM
$out.summary|ConvertTo-Json -Depth 4
$out.trials.squares.stats | Select-Object calls,terms,sums,total
