# Run at the repository root in PowerShell 7 x64 with the required DLLs on PATH.
# Supply an existing licensed y-cruncher worker. This script downloads nothing.
# & ./validation/compare_cold.ps1 -Candidate ./extract_cold.exe -IncludeRadix
param(
    [Parameter(Mandatory)][string]$Candidate,
    [string[]]$CandidateArgs=@('--threads=16','--stream'),
    [switch]$IncludeRadix,
    [int[]]$Positions=@(1000000,10000000),
    [string]$Control='extract_fused_flint.exe',
    [string]$Worker='tmp/ycruncher/y-cruncher v0.8.7.9547b/Binaries/19-ZN2 ~ Kagari.exe',
    [string]$Report='validation/cold_local.json',
    [ValidateRange(1,15)][int]$Trials=5
)
$ErrorActionPreference='Stop'
if (!$IsWindows -or [IntPtr]::Size -ne 8) {throw 'Requires 64-bit PowerShell on Windows'}

if (-not ('ColdWindowCounters' -as [type])) {
Add-Type -TypeDefinition @"
using System;
using System.ComponentModel;
using System.Runtime.InteropServices;
public static class ColdWindowCounters {
    [StructLayout(LayoutKind.Sequential)]
    private struct Counters {
        public uint cb, PageFaultCount;
        public ulong PeakWorkingSetSize, WorkingSetSize;
        public ulong QuotaPeakPagedPoolUsage, QuotaPagedPoolUsage;
        public ulong QuotaPeakNonPagedPoolUsage, QuotaNonPagedPoolUsage;
        public ulong PagefileUsage, PeakPagefileUsage, PrivateUsage;
    }
    [DllImport("psapi.dll",SetLastError=true)]
    private static extern bool GetProcessMemoryInfo(IntPtr h, out Counters c, uint bytes);
    public static ulong[] ReadPeaks(IntPtr handle) {
        Counters c;
        if (!GetProcessMemoryInfo(handle,out c,(uint)Marshal.SizeOf(typeof(Counters))))
            throw new Win32Exception(Marshal.GetLastWin32Error());
        return new ulong[] {c.PeakWorkingSetSize,c.PeakPagefileUsage};
    }
}
"@
}

function Measure-ColdProcess([string]$Binary,[string[]]$Options) {
    $info=[System.Diagnostics.ProcessStartInfo]::new()
    $info.FileName=(Resolve-Path -LiteralPath $Binary).Path
    $info.UseShellExecute=$false
    $info.CreateNoWindow=$true
    $info.RedirectStandardOutput=$true
    $info.RedirectStandardError=$true
    foreach($arg in $Options) {$info.ArgumentList.Add($arg)}
    # Each process starts in a new empty directory, including the two direct engines.
    $work=[IO.Directory]::CreateTempSubdirectory('cold-pi-window-').FullName
    $info.WorkingDirectory=$work
    $proc=$null
    try {
        $timer=[System.Diagnostics.Stopwatch]::StartNew()
        $proc=[System.Diagnostics.Process]::Start($info)
        $handle=$proc.Handle
        $stdout=$proc.StandardOutput.ReadToEndAsync()
        $stderr=$proc.StandardError.ReadToEndAsync()
        $proc.WaitForExit()
        $timer.Stop()
        $peak=[ColdWindowCounters]::ReadPeaks($handle)
        if ($proc.ExitCode -ne 0 -or $stdout.Result -match 'Exception Encountered') {
            throw "Failed $Binary $Options ($($proc.ExitCode)) $($stderr.Result) $($stdout.Result)"
        }
        if (Test-Path -LiteralPath (Join-Path $work 'Pi - Dec - Chudnovsky.txt')) {
            throw 'Unexpected decimal digit output despite -od:0'
        }
        [pscustomobject]@{
            stdout=$stdout.Result.Trim(); stderr=$stderr.Result.Trim()
            process_ms=$timer.Elapsed.TotalMilliseconds
            peak_MiB=$peak[0]/1MB; commit_MiB=$peak[1]/1MB
        }
    } finally {
        if ($null -ne $proc) {$proc.Dispose()}
        # y-cruncher emits a validation report even with digit output disabled.
        foreach($item in (Get-ChildItem -LiteralPath $work -File)) {
            if ($item.Name -match '^Pi - (\d{8}-\d{6}.*|Dec - Chudnovsky)\.txt$') {
                Remove-Item -LiteralPath $item.FullName
            }
        }
        if (!(Get-ChildItem -LiteralPath $work -Force)) {Remove-Item -LiteralPath $work}
    }
}

function Read-ColdField([string]$Text,[string]$Pattern) {
    $m=[regex]::Match($Text,$Pattern,[Text.RegularExpressions.RegexOptions]::Multiline)
    if (!$m.Success) {throw "Missing console field $Pattern"}
    $m.Groups[1].Value.Trim()
}

function Measure-ColdDecimal([int]$N) {
    $flags=$common+@('custom','pi',"-dec:$($N+11)",'-hex:0','-od:0','-compress:0','-verify:0','-mode:ram','-TD:16')
    $run=Measure-ColdProcess $Worker $flags
    $s=$run.stdout.Replace([string][char]13,'')
    $places=(Read-ColdField $s '^Decimal Digits:\s+([0-9,]+)$').Replace(',','')
    if ([int]$places -ne $N+11 -or $s -notmatch '(?m)^Algorithm:\s+Chudnovsky') {
        throw 'Unexpected y-cruncher decimal job'
    }
    # N is a multiple of 50. Its digit ends the last complete labelled line.
    # The remaining unlabelled line must contain exactly the other 11 digits.
    $part=Read-ColdField $s '^Last Decimal Digits:[ \t]+Pi\n([0-9, :\t\n]+)'
    $tail=[regex]::Match($part,'(?m)^([0-9 ]+)[ \t]*:[ \t]*([0-9,]+)[ \t]*\n([0-9 \t]+)\z')
    $row=$tail.Groups[1].Value -replace '\s',''
    $suffix=$tail.Groups[3].Value -replace '\s',''
    if (!$tail.Success -or $row.Length -ne 50 -or $suffix.Length -ne 11 -or
        [int]$tail.Groups[2].Value.Replace(',','') -ne $N) {
        throw "Unexpected last decimal rows at $N ($part)"
    }
    [pscustomobject]@{
        digits=$row.Substring(49)+$suffix; args=$flags
        pi_ms=1000*[double](Read-ColdField $s '^Pi:\s+([0-9.]+) seconds')
        compute_ms=1000*[double](Read-ColdField $s '^Total Computation Time:\s+([0-9.]+) seconds')
        inside_wall_ms=1000*[double](Read-ColdField $s '^Start-to-End Wall Time:\s+([0-9.]+) seconds')
        process_ms=$run.process_ms; peak_MiB=$run.peak_MiB; commit_MiB=$run.commit_MiB
        spot_check_to=[int](Read-ColdField $s '^Spot Check: Good through ([0-9,]+)').Replace(',','')
        program=Read-ColdField $s '^Program:\s+(.+)$'
        profile=Read-ColdField $s '^Tuning Profile:\s+(.+)$'
    }
}

function Measure-ColdDirect([int]$N,[string]$Binary,[string[]]$Flags) {
    $options=@("$N")+$Flags+@('--timing')
    $run=Measure-ColdProcess $Binary $options
    $stats=ConvertFrom-Json -InputObject $run.stderr
    if ($run.stdout -notmatch '^[0-9]{12}$' -or $stats.N -ne $N -or
        $stats.certified -isnot [bool] -or !$stats.certified -or $stats.total -le 0) {
        throw "Invalid or uncertified output from $Binary at $N"
    }
    [pscustomobject]@{
        digits=$run.stdout; args=$options; compute_ms=1000*$stats.total
        process_ms=$run.process_ms; peak_MiB=$run.peak_MiB; commit_MiB=$run.commit_MiB
        stats=$stats
    }
}

function Get-ColdSummary([object[]]$Samples) {
    $o=[ordered]@{samples=$Samples.Count}
    foreach ($field in 'compute_ms','process_ms','peak_MiB','commit_MiB','inside_wall_ms','pi_ms') {
        if (!$Samples[0].PSObject.Properties[$field]) {continue}
        $s=@($Samples.$field | Sort-Object)
        $o["median_$field"]=($s[($s.Count-1) -shr 1]+$s[$s.Count -shr 1])/2
        if ($field -in 'peak_MiB','commit_MiB') {$o["max_$field"]=$s[-1]}
    }
    [pscustomobject]$o
}

$common=@('pause:-2','priority:0','PII:-1','status:none')
$controlArgs=@('--threads=16','--finish-nodes=8')
$CandidateArgs=@($CandidateArgs | Where-Object {$_ -ne '--timing'})
$paths=[ordered]@{candidate=$Candidate; fused=$Control; decimal=$Worker; harness=$PSCommandPath}
foreach ($file in 'decimal_extract_three_term.cpp','decimal_extract_euler5.hpp','decimal_extract_fused_core.hpp','decimal_extract_radix.hpp','decimal_extract_workers.hpp','decimal_extract_direct_words.hpp') {
    $paths[$file]=$file
}
$data=[ordered]@{
    processor=(Get-CimInstance Win32_Processor).Name.Trim()
    protocol='One fresh process and empty working directory per sample. No digit files or prepared tables. No OS cache flush. Rotate the order across four modes, reversing after four trials. Optional radix runs once separately after all trials per position. Direct programs certify the entire 12-digit window. Compare all 12 digits with y-cruncher Chudnovsky through N+11 decimal places, RAM, 16 tasks, hex and digit output disabled. The CPU-selected worker runs directly. Internal compute_ms includes decimal conversion for y-cruncher. process_ms includes launch through exit. Peak Windows working set and peak private commit are PeakWorkingSetSize and PeakPagefileUsage, in MiB.'
    omp_num_threads=$env:OMP_NUM_THREADS
    binaries=[ordered]@{candidate=$Candidate; fused=$Control; decimal=$Worker}
    sha256=[ordered]@{}; runs=@()
}
foreach ($key in $paths.Keys) {$data.sha256[$key]=(Get-FileHash -Algorithm SHA256 -LiteralPath $paths[$key]).Hash}
$engines=@('candidate','fused','serial_series','decimal')
foreach ($N in $Positions) {
    if ($N -lt 1000 -or $N%50 -ne 0) {throw 'Require positions >= 1000 divisible by 50 for the last decimal row.'}
    $point=[ordered]@{N=$N; decimal_places=$N+11; digits=$null; trials=@(); summary=[ordered]@{}}
    for ($trial=0;$trial -lt $Trials;++$trial) {
        $order=@(for ($j=0;$j -lt 4;++$j) {$engines[($trial+$j)%4]})
        if (($trial%8) -ge 4) {[array]::Reverse($order)}
        $sample=[ordered]@{trial=$trial+1; order=$order}
        foreach ($engine in $order) {
            $sample[$engine]=switch ($engine) {
                'candidate' {Measure-ColdDirect $N $Candidate $CandidateArgs}
                'serial_series' {Measure-ColdDirect $N $Candidate ($CandidateArgs+@('--series-in-turn'))}
                'fused'     {Measure-ColdDirect $N $Control $controlArgs}
                'decimal'   {Measure-ColdDecimal $N}
            }
        }
        if ($null -eq $point.digits) {$point.digits=$sample.decimal.digits}
        foreach ($engine in $engines) {
            if ($sample[$engine].digits -cne $point.digits) {
                throw "Window mismatch at $N for $engine in trial $($trial+1)"
            }
        }
        $point.trials+=[pscustomobject]$sample
    }
    if ($IncludeRadix) {
        $point.radix=Measure-ColdDirect $N $Candidate @('--threads=16','--radix')
        if ($point.radix.digits -cne $point.digits) {throw "Radix mismatch at $N"}
    }
    foreach ($key in $paths.Keys) {
        if ((Get-FileHash -Algorithm SHA256 -LiteralPath $paths[$key]).Hash -ne $data.sha256[$key]) {
            throw "File changed during comparison $($paths[$key])"
        }
    }
    foreach ($engine in $engines) {
        $point.summary[$engine]=Get-ColdSummary $point.trials.$engine
    }
    $data.runs+=[pscustomobject]$point
    $data | ConvertTo-Json -Depth 15 | Set-Content -LiteralPath $Report -Encoding utf8NoBOM
    Write-Host "Position $N, $($point.digits)"
    Write-Host ($point.summary | ConvertTo-Json -Depth 4 -Compress)
}
