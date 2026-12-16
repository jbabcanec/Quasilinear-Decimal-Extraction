# PowerShell 7 x64. Use a fresh directory for the generated residue files.
param([string]$Report='validation/hot_local.json',[string]$Directory='tmp/hot-local')
$ErrorActionPreference='Stop'
function Measure-WindowProcess([string]$Executable,[string[]]$Params) {
    $info=[System.Diagnostics.ProcessStartInfo]::new()
    $info.FileName=(Resolve-Path -LiteralPath $Executable).Path
    $info.UseShellExecute=$false
    $info.CreateNoWindow=$true
    $info.RedirectStandardOutput=$true
    $info.RedirectStandardError=$true
    foreach($s in $Params) { $info.ArgumentList.Add($s) }
    $timer=[System.Diagnostics.Stopwatch]::StartNew()
    $p=[System.Diagnostics.Process]::Start($info)
    $procHandle=$p.Handle
    $a=$p.StandardOutput.ReadToEndAsync()
    $b=$p.StandardError.ReadToEndAsync()
    $p.WaitForExit()
    $timer.Stop()
    $mem=[HotProcessCounters]::GetPeak($procHandle)
    $out=[pscustomobject]@{bin=$Executable;params=$Params;exit=$p.ExitCode;wall_ms=$timer.Elapsed.TotalMilliseconds;peak_MiB=$mem[0]/1MB;commit_MiB=$mem[1]/1MB;stdout=$a.Result.Trim();stderr=$b.Result.Trim()}
    $p.Dispose()
    $out
}
if (-not ('HotProcessCounters' -as [type])) {
Add-Type -TypeDefinition @"
using System;
using System.Runtime.InteropServices;
public static class HotProcessCounters{
    [DllImport("psapi.dll",SetLastError=true)] static extern bool GetProcessMemoryInfo(IntPtr p, [Out] ulong[] data, uint bytes);
    public static ulong[] GetPeak(IntPtr p) {
        var data=new ulong[10];
        if(IntPtr.Size!=8 || !GetProcessMemoryInfo(p,data,80))throw new Exception("GetProcessMemoryInfo failed");
        return new ulong[]{data[1],data[8]};
    }
}
"@
}
function Get-MedianTime([double[]]$Values) {
    $s=@($Values | Sort-Object)
    ($s[($s.Count-1) -shr 1]+$s[$s.Count -shr 1])/2
}
function Assert-BetaRun($R) {
    if($R.exit -ne 0){throw "$($R.bin) failed. $($R.stderr)"}
}
$baseline=Get-Content -Raw -LiteralPath validation/beta_native_2026-12-14.json | ConvertFrom-Json
$d=[ordered]@{
    processor=(Get-CimInstance Win32_Processor).Name.Trim()
    protocol='Fresh process per request. Peak working set and peak pagefile usage from GetProcessMemoryInfo on the retained process handle. File cache was not flushed. Wall time covers process launch through exit. Query includes open, read, validation and computation. The existing native report provides independent direct reference windows.'
    sha256=[ordered]@{}
    runs=@()
}
foreach($p in @('extract_hot.exe','extract_hot_build.exe','extract_beta_blocks.exe','extract_fused_flint.exe',
    'decimal_extract_hot.cpp','decimal_extract_hot_build.cpp','decimal_extract_hot_format.hpp',
    'decimal_extract_beta_blocks.cpp','decimal_extract_beta_low.hpp','decimal_extract_beta_high.hpp',
    'decimal_extract_beta_small.hpp','decimal_extract_workers.hpp','validation/compare_hot.ps1',
    'validation/beta_native_2026-12-14.json')) { $d.sha256[$p]=(Get-FileHash -LiteralPath $p).Hash }
[void][System.IO.Directory]::CreateDirectory((Join-Path (Get-Location) $Directory))
foreach($top in 1000000,10000000) {
    $reference=@(($baseline.runs | Where-Object {$_.summary.top -eq $top})[0].fused)
    if($reference.Count -ne 32){throw 'missing native controls'}
    $name=Join-Path $Directory ("pi-"+($top/1000000)+"m.pir")
    $build=Measure-WindowProcess '.\extract_hot_build.exe' @($top,$name)
    Assert-BetaRun $build
    $meta=ConvertFrom-Json -InputObject $build.stderr
    $entry=[ordered]@{top=$top;builder=$build;file_bytes=(Get-Item -LiteralPath $name).Length;
        sha256=(Get-FileHash -LiteralPath $name).Hash;fresh=@();checks=@{}}
    Write-Host "Built $top in $($build.wall_ms) ms at $($build.peak_MiB) MiB peak"
    foreach($control in $reference) {
        $r=Measure-WindowProcess '.\extract_hot.exe' @($name,$control.N,'--timing')
        Assert-BetaRun $r
        $timing=ConvertFrom-Json -InputObject $r.stderr
        if($r.stdout -cne $control.digits -or !$timing.certified -or $timing.N -ne $control.N) {
            throw "fresh query mismatch at $($control.N)"
        }
        $entry.fresh+=[pscustomobject]@{N=$control.N;digits=$r.stdout;query_ms=$timing.read_and_compute_ms;
            wall_ms=$r.wall_ms;peak_MiB=$r.peak_MiB;commit_MiB=$r.commit_MiB}
    }
    $entry.summary=[ordered]@{top=$top;median_ms=(Get-MedianTime $entry.fresh.query_ms);
        median_wall_ms=(Get-MedianTime $entry.fresh.wall_ms);
        max_peak_MiB=($entry.fresh.peak_MiB|Measure-Object -Maximum).Maximum;
        max_commit_MiB=($entry.fresh.commit_MiB|Measure-Object -Maximum).Maximum}
    Write-Host ($entry.summary|ConvertTo-Json -Compress)
    $scalar=Measure-WindowProcess '.\extract_hot.exe' (@($name,'--scalar')+@($reference.N))
    Assert-BetaRun $scalar
    if(($scalar.stdout -split '\r?\n' -join ',') -cne ($reference.digits -join ',')) { throw 'scalar mismatch' }
    $entry.checks.scalar=$reference.Count
    $entry.checks.endpoints=@()
    foreach($pos in @($meta.first,$meta.top)) {
        $a=Measure-WindowProcess '.\extract_hot.exe' @($name,$pos)
        $b=Measure-WindowProcess '.\extract_fused_flint.exe' @($pos,'--threads=16','--finish-nodes=8')
        Assert-BetaRun $a
        Assert-BetaRun $b
        if($a.stdout -cne $b.stdout){throw "endpoint mismatch at $pos"}
        $entry.checks.endpoints+=@{N=$pos;digits=$a.stdout}
    }
    foreach($pos in @(($meta.first-1),($meta.top+1))) {
        $r=Measure-WindowProcess '.\extract_hot.exe' @($name,$pos)
        if(!$r.exit -or $r.stdout){throw 'invalid position accepted'}
    }
    $entry.checks.range_rejections=2
    $damaged=Join-Path $Directory ([Guid]::NewGuid().ToString('N')+'.pir')
    [IO.File]::Copy($name,$damaged)
    try {
        $io=[IO.File]::Open($damaged,'Open','ReadWrite','Read')
        try{
            $io.Position=1003
            $byte=$io.ReadByte()
            $io.Position=1003
            $io.WriteByte($byte -bxor 1)
        } finally { $io.Dispose() }
        $r=Measure-WindowProcess '.\extract_hot.exe' @($damaged,$top)
        if(!$r.exit -or $r.stdout -or $r.stderr -notmatch 'checksum'){throw 'corrupt payload handling'}
        $entry.checks.corruption_rejected=$true
        $short=Join-Path $Directory ([Guid]::NewGuid().ToString('N')+'.pir')
        $io=[IO.File]::Open($name,'Open','Read','Read')
        $hdr=[byte[]]::new(32)
        try{ [void]$io.Read($hdr,0,32) } finally { $io.Dispose() }
        [IO.File]::WriteAllBytes($short,$hdr)
        try { $r=Measure-WindowProcess '.\extract_hot.exe' @($short,$top) }
        finally { Remove-Item -LiteralPath $short }
        if(!$r.exit -or $r.stdout -or $r.stderr -notmatch 'length'){throw 'short file handling'}
        $entry.checks.truncation_rejected=$true
    } finally { Remove-Item -LiteralPath $damaged }
    $raw=Measure-WindowProcess '.\extract_beta_blocks.exe' @($top,'--timing')
    Assert-BetaRun $raw
    if($raw.stdout -cne $reference[0].digits) {throw 'independent block result mismatch'}
    $entry.no_file=$raw
    $d.runs+=$entry
    $d | ConvertTo-Json -Depth 7 | Set-Content -Encoding utf8NoBOM -LiteralPath $Report
}
