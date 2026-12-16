# Run from the repository root in PowerShell 7 with GMP and FLINT on PATH.
param([string]$Report = 'validation/beta_native_local.json')
$ErrorActionPreference='Stop'
$Invariant=[System.Globalization.CultureInfo]::InvariantCulture
function Invoke-ExtractorRun([string]$Name,[string[]]$Options) {
    $info=[System.Diagnostics.ProcessStartInfo]::new()
    $info.FileName=(Resolve-Path -LiteralPath $Name).Path
    $info.UseShellExecute=$false
    $info.CreateNoWindow=$true
    $info.RedirectStandardOutput=$true
    $info.RedirectStandardError=$true
    foreach ($option in $Options) { $info.ArgumentList.Add($option) }
    $process=[System.Diagnostics.Process]::Start($info)
    $stdout=$process.StandardOutput.ReadToEndAsync()
    $stderr=$process.StandardError.ReadToEndAsync()
    $process.WaitForExit()
    if ($process.ExitCode -ne 0) { throw $stderr.Result }
    $digits=@($stdout.Result.Trim() -split '\r?\n')
    $records=@($stderr.Result.Trim() -split '\r?\n' | ForEach-Object { ConvertFrom-Json -InputObject $_ })
    $process.Dispose()
    if ($digits.Count -ne $records.Count) {throw 'missing timing record'}
    for ($i=0;$i -lt $digits.Count;++$i) {
        if ($digits[$i] -notmatch '^\d{12}$' -or !$records[$i].certified) {throw 'uncertified'}
        $records[$i] | Add-Member -NotePropertyName digits -NotePropertyValue $digits[$i]
        $records[$i]
    }
}
function Get-Median([double[]]$Samples) {
    $sorted=@($Samples | Sort-Object)
    ($sorted[($sorted.Count-1) -shr 1]+$sorted[$sorted.Count -shr 1])/2
}
$beta='extract_beta.exe'
$fused='extract_fused_flint.exe'
$hashes=[ordered]@{}
foreach ($source in @($beta,$fused,'decimal_extract_beta.cpp','decimal_extract_beta_low.hpp',
        'decimal_extract_beta_small.hpp','decimal_extract_beta_high.hpp','decimal_extract_workers.hpp',
        'validation/beta_single_oracle.hpp','validation/beta_native_oracle.hpp',
        'validation/compare_beta_native.ps1')) {
    $hashes[$source]=(Get-FileHash -Algorithm SHA256 -LiteralPath $source).Hash
}
$output=[ordered]@{
    sha256=$hashes
    platform=(Get-CimInstance Win32_Processor).Name
    protocol='Direct extraction only. Each batch uses a fresh beta process with 32 distinct requests. The fused program takes one request per process. Times are program-reported seconds, excluding process startup. Every window is certified and compared. The first query includes all setup. Only queries 2 through 32 contribute to warm latency. Order of the two engines alternates.'
    runs=@()
}
foreach ($top in 1000000,10000000) {
    $positions=@($top)
    for ($j=0;$j -lt 31;++$j) {
        # Nonmonotonic, reproducible, dispersed positions including both edges.
        $positions+=[int]([math]::Floor($top*(67+(($j*13)%31))/100))+37*$j
    }
    if (($positions | Sort-Object -Unique).Count -ne 32) {throw 'position collision'}
    for ($trial=0;$trial -lt 2;++$trial) {
        $order=if ($trial) { @('fused','beta') } else { @('beta','fused') }
        foreach ($engine in $order) {
            if ($engine -eq 'beta') {
                $rows=@(Invoke-ExtractorRun $beta ($positions+@('--threads=16','--timing')))
            } else {
                $reference=@(foreach ($position in $positions) {
                    $f=Invoke-ExtractorRun $fused @($position,'--threads=16','--finish-nodes=8','--timing')
                    $f | Select-Object N,digits,total,certified,threads,guard
                })
            }
        }
        if ($rows.Count -ne 32 -or $reference.Count -ne 32 -or $rows[0].setup -le 0) {throw 'batch size or setup'}
        $bt=0.0; $ft=0.0; $cross=0
        for ($i=0;$i -lt $positions.Count;++$i) {
            $b=$rows[$i]; $f=$reference[$i]
            if ($b.N -ne $positions[$i] -or $f.N -ne $b.N -or $b.digits -cne $f.digits) {throw "window mismatch at $i"}
            if ($i -gt 0 -and $b.setup -ne 0) {throw 'unexpected table rebuild'}
            $bt+=$b.total; $ft+=$f.total
            if (!$cross -and $bt -lt $ft) { $cross=$i+1 }
        }
        $summary=[ordered]@{top=$top;trial=$trial;setup=$rows[0].setup;first=$rows[0].total;
            warm_median=(Get-Median $rows[1..31].total);fused_first=$reference[0].total;
            fused_median_same_windows=(Get-Median $reference[1..31].total);
            beta_batch=$bt;fused_batch=$ft;batch_ratio=$ft/$bt;first_crossover=$cross}
        Write-Host ($summary | ConvertTo-Json -Compress)
        $output.runs+=[ordered]@{summary=$summary;order=$order;beta=$rows;fused=$reference}
        $output | ConvertTo-Json -Depth 10 | Set-Content -Encoding utf8NoBOM -LiteralPath $Report
    }
}
