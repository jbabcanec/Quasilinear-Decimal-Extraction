#requires -Version 7.3
# Run from the project root in x64 PowerShell with the required DLLs on PATH.
# Requires an existing licensed Kagari worker. No downloads or machine changes.
# Run from the project root. Adapted from validation/compare_orbit.ps1.
[CmdletBinding()]
param(
    [string]$RapidBinary='./extract_rapid.exe',
    [string]$YBinary='tmp/ycruncher/y-cruncher v0.8.7.9547b/Binaries/19-ZN2 ~ Kagari.exe',
    [Alias('Positions')][int[]]$Offsets=@(100000,316228,1000000,3162278,10000000,31622777,100000000),
    [Alias('Threads')][ValidateSet(16)][int]$Tasks=16,
    [ValidateRange(0,3600)][double]$RestSeconds=2,
    [Alias('SourceFiles','Sources')][string[]]$ExtraSources=@('decimal_extract_rapid.cpp','decimal_window_band.hpp','build_rapid.ps1','C:/msys64/ucrt64/bin/libgmp-10.dll','C:/msys64/ucrt64/bin/libgmpxx-4.dll','C:/msys64/ucrt64/bin/libflint-24.dll','C:/msys64/ucrt64/bin/libopenblas.dll'),
    [string]$OutputPath='benchmarks/rapid/replication_local.json'
)
$ErrorActionPreference='Stop'
if(!$IsWindows -or [IntPtr]::Size -ne 8){throw 'Requires Windows x64 PowerShell.'}
if(!$Offsets.Count){throw 'Supply at least one position.'}
foreach($position in $Offsets){
    if($position -lt 1000 -or $position -gt 500000000){throw 'Positions must be between 1000 and 500000000.'}
}

# Hold the process handle through exit. PeakPagefileUsage is peak private
# commit. Process CPU times include user and kernel time across all threads.
if(!('PaperWindowProbe' -as [type])){
Add-Type -TypeDefinition @'
using System;
using System.ComponentModel;
using System.Diagnostics;
using System.Runtime.InteropServices;
public static class PaperWindowProbe {
    [StructLayout(LayoutKind.Sequential)]
    struct Counters {
        public uint cb, PageFaultCount;
        public ulong PeakWorkingSetSize, WorkingSetSize;
        public ulong QuotaPeakPagedPoolUsage, QuotaPagedPoolUsage;
        public ulong QuotaPeakNonPagedPoolUsage, QuotaNonPagedPoolUsage;
        public ulong PagefileUsage, PeakPagefileUsage, PrivateUsage;
    }
    [DllImport("psapi.dll",SetLastError=true)]
    static extern bool GetProcessMemoryInfo(IntPtr h,out Counters c,uint size);
    [DllImport("kernel32.dll",SetLastError=true)]
    static extern bool GetProcessTimes(IntPtr h,out long start,out long end,out long kernel,out long user);
    [DllImport("kernel32.dll",SetLastError=true)]
    static extern bool GetProcessAffinityMask(IntPtr h,out ulong process,out ulong system);
    [DllImport("kernel32.dll",SetLastError=true)]
    static extern uint GetPriorityClass(IntPtr h);
    public sealed class Result {
        public string Stdout, Stderr, Affinity, SystemMask, StartedUtc;
        public int Samples, ExitCode;
        public double WallMs, UserMs, KernelMs, PeakMiB, CommitMiB;
    }
    public static string[] Masks() {
        using (var p=Process.GetCurrentProcess()) {
            if (!GetProcessAffinityMask(p.Handle,out ulong a,out ulong b))
                throw new Win32Exception(Marshal.GetLastWin32Error());
            return new [] {"0x"+a.ToString("X"),"0x"+b.ToString("X")};
        }
    }
    public static Result Measure(ProcessStartInfo info) {
        var v=new Result();
        bool matched=true;
        using(var p=new Process()) {
            p.StartInfo=info;
            var watch=Stopwatch.StartNew();
            if (!p.Start()) throw new Exception("Process failed to start");
            var h=p.Handle;
            // Sample before reader initialization, which can outlast a tiny job.
            if (!GetProcessAffinityMask(h,out ulong mask,out ulong system))
                throw new Win32Exception(Marshal.GetLastWin32Error());
            matched=GetPriorityClass(h)==0x20;
            v.Samples=1;
            var stdout=p.StandardOutput.ReadToEndAsync();
            var stderr=p.StandardError.ReadToEndAsync();
            while (!p.WaitForExit(100)) {
                uint priority=GetPriorityClass(h);
                if (priority==0 || !GetProcessAffinityMask(h,out ulong current,out ulong all)) {
                    if (p.HasExited) break;
                    throw new Win32Exception(Marshal.GetLastWin32Error());
                }
                if (mask!=current || system!=all || priority!=0x20) matched=false;
                v.Samples++;
            }
            p.WaitForExit();
            watch.Stop();
            v.WallMs=watch.Elapsed.TotalMilliseconds;
            v.ExitCode=p.ExitCode;
            if (!GetProcessTimes(h,out long start,out long end,out long kernel,out long user))
                throw new Win32Exception(Marshal.GetLastWin32Error());
            if (!GetProcessMemoryInfo(h,out Counters c,(uint)Marshal.SizeOf(typeof(Counters))))
                throw new Win32Exception(Marshal.GetLastWin32Error());
            v.UserMs=user/10000.0;
            v.KernelMs=kernel/10000.0;
            v.StartedUtc=DateTime.FromFileTimeUtc(start).ToString("o");
            v.PeakMiB=c.PeakWorkingSetSize/1048576.0;
            v.CommitMiB=c.PeakPagefileUsage/1048576.0;
            v.Stdout=stdout.GetAwaiter().GetResult().Trim();
            v.Stderr=stderr.GetAwaiter().GetResult().Trim();
            if (!matched || v.Samples==0 || mask==0)
                throw new Exception("Could not confirm a stable affinity and Normal process priority for "+info.FileName);
            v.Affinity="0x"+mask.ToString("X");
            v.SystemMask="0x"+system.ToString("X");
            return v;
        }
    }
}
'@
}

function Get-PaperField([string]$Text,[string]$Pattern) {
    $m=[regex]::Match($Text,$Pattern,[Text.RegularExpressions.RegexOptions]::Multiline)
    if(!$m.Success){throw "Missing field matching $Pattern"}
    $m.Groups[1].Value.Trim()
}
function Get-PaperWindow([string]$Text,[int]$N) {
    # Confirm the final labelled row's position, and any partial row.
    # A requested window may straddle a row break or end exactly on it.
    $part=Get-PaperField $Text '^Last Decimal Digits:[ \t]+Pi[ \t]*\n([0-9, :\t\n]+)'
    $tail=[regex]::Match($part,'(?m)^([0-9 \t]+):[ \t]*([0-9,]+)[ \t]*(?:\n([0-9 \t]+))?\z')
    $full=$tail.Groups[1].Value -replace '\s',''
    $rest=$tail.Groups[3].Value -replace '\s',''
    $end=$N+11
    if(!$tail.Success -or $full.Length -ne 50 -or $rest.Length -ne $end%50 -or
       [int]$tail.Groups[2].Value.Replace(',','') -ne $end-$rest.Length){
        throw "Unexpected last decimal rows at N=$N."
    }
    $combined=$full+$rest
    $combined.Substring($combined.Length-12)
}
function Get-PaperYDetails([string]$Text,[string]$Validation,[int]$N,[int]$TaskCount) {
    $s=$Text.Replace("`r",'')
    $v=$Validation.Replace("`r",'')
    $places=[int](Get-PaperField $s '^Decimal Digits:[ \t]+([0-9,]+)$').Replace(',','')
    $worker=Get-PaperField $v '^Binary:[ \t]+(.+)$'
    $taskSetting=[int](Get-PaperField $v '^[ \t]*TaskDecomposition[ \t]*:[ \t]*(\d+)$')
    $framework=Get-PaperField $v 'Parallelism\s*:\s*\{[^}]*?Framework\s*:\s*"([^"]+)"'
    $cores=[regex]::Match($v,'LogicalCores\s*:\s*(\[[^\]]*\])')
    $selected=if($cores.Success){$cores.Groups[1].Value}else{$null}
    # The validation header can list equivalent hex digits even when
    # conversion is disabled. Check the configuration dump for that option.
    if($worker -cne '19-ZN2 ~ Kagari' -or $places -ne $N+11 -or $taskSetting -ne $TaskCount -or
       $s -notmatch '(?m)^Algorithm:\s+Chudnovsky' -or $s -match 'Exception Encountered' -or
       [int](Get-PaperField $v '^[ \t]*DecimalDigits\s*:\s*(\d+)$') -ne $places -or
       $v -notmatch 'EnableHexDigits\s*:\s*false' -or $v -notmatch 'OutputVerify\s*:\s*false' -or
       $v -notmatch 'Output\s*:\s*\{[^}]*?Framework\s*:\s*"none"' -or
       $v -notmatch '(?m)^\s*Mode\s*:\s*"ram"' -or
       ($TaskCount -eq 1 -and $framework -ne 'none') -or
       ($TaskCount -eq 16 -and $masks[0] -eq '0xFFFF' -and
        ($framework -ne 'pushpool' -or ($selected -replace '\s','') -ne '["0-15"]'))){
        throw "Unexpected worker, task count, computation or output settings at N=$N."
    }
    # A small calculation can round to zero at the printed precision.
    # Keep the displayed total alongside its conversion to milliseconds.
    $total=Get-PaperField $s '^Total Computation Time:\s+([0-9.]+) seconds'
    $spot=[regex]::Match($s,'(?m)^Spot Check: Good through ([0-9,]+)')
    if($s -match '(?im)^Spot Check:.*(failed|mismatch|incorrect)'){throw "Failed spot check at N=$N."}
    [ordered]@{
        digits=Get-PaperWindow $s $N
        displayed_seconds=$total
        compute_ms=1000*[double]$total
        pi_ms=1000*[double](Get-PaperField $s '^Pi:\s+([0-9.]+) seconds')
        inside_wall_ms=1000*[double](Get-PaperField $s '^Start-to-End Wall Time:\s+([0-9.]+) seconds')
        spot_check_to=if($spot.Success){[int]$spot.Groups[1].Value.Replace(',','')}else{$null}
        program=Get-PaperField $s '^Program:\s+(.+)$'
        profile=Get-PaperField $s '^Tuning Profile:\s+(.+)$'
        worker=$worker; decimal_places=$places; algorithm='Chudnovsky'; mode='ram'
        hex_enabled=$false; digit_files=$false; output_verify=$false
        task_decomposition=$taskSetting; framework=$framework; logical_cpus=$selected
        threading_mode=Get-PaperField $v '^Threading Mode:[ \t]+(.+)$'
    }
}
function Measure-PaperSample([string]$Mode,[int]$N) {
    if($Mode -eq 'rapid') {
        $options=@("$N","--threads=$Tasks",'--timing')
    }else{
        $options=@('pause:-2','priority:0','PII:-1','status:none','custom','pi',"-dec:$($N+11)",
                   '-hex:0','-od:0','-compress:0','-verify:0','-mode:ram',"-TD:$Tasks")
    }
    $info=[Diagnostics.ProcessStartInfo]::new()
    $info.FileName=$paths[$Mode]
    $info.UseShellExecute=$false
    $info.CreateNoWindow=$true
    $info.RedirectStandardOutput=$true
    $info.RedirectStandardError=$true
    $info.Environment['OMP_NUM_THREADS']='1'
    foreach($opt in $options){$info.ArgumentList.Add($opt)}
    $work=[IO.Directory]::CreateTempSubdirectory('cpu-window-').FullName
    $info.WorkingDirectory=$work
    try {
        if($RestSeconds -gt 0){Start-Sleep -Seconds $RestSeconds}
        $run=[PaperWindowProbe]::Measure($info)
        if($run.ExitCode -ne 0){throw "$Mode exited $($run.ExitCode) $($run.Stderr) $($run.Stdout)"}
        if($run.Affinity -ne $masks[0] -or $run.SystemMask -ne $masks[1]){
            throw "$Mode did not inherit the comparison CPU mask."
        }
        $files=@(Get-ChildItem -LiteralPath $work -Force)
        if($Mode -eq 'decimal'){
            if($files.Count -ne 1 -or $files[0].Name -notmatch '^Pi - \d{8}-\d{6}.*\.txt$'){
                throw "Expected exactly one validation file and no digit output at N=$N."
            }
            $fields=Get-PaperYDetails $run.Stdout ([IO.File]::ReadAllText($files[0].FullName)) $N $Tasks
        }else{
            $s=$run.Stderr | ConvertFrom-Json -Depth 24
            if($files.Count -or $run.Stdout -cnotmatch '^[0-9]{12}$' -or $s.engine -cne $Mode -or
               $s.certified -isnot [bool] -or !$s.certified -or $s.N -ne $N -or $s.threads -ne $Tasks -or
               ![double]::IsFinite([double]$s.total) -or $s.total -le 0){
                throw "Unexpected or uncertified $Mode result at N=$N."
            }
            $fields=[ordered]@{digits=$run.Stdout;compute_ms=1000*[double]$s.total;stats=$s}
        }
        $fields.binary_key=$Mode
        $fields.args=$options
        $fields.omp_num_threads=$info.Environment['OMP_NUM_THREADS']
        $fields.started_utc=$run.StartedUtc
        $fields.process_ms=$run.WallMs
        $fields.cpu_ms=$run.UserMs+$run.KernelMs
        $fields.user_ms=$run.UserMs
        $fields.kernel_ms=$run.KernelMs
        $fields.peak_MiB=$run.PeakMiB
        $fields.commit_MiB=$run.CommitMiB
        $fields.affinity=$run.Affinity
        $fields.priority='Normal'
        $fields.policy_samples=$run.Samples
        [pscustomobject]$fields
    }finally{
        # Only the private, newly created run directory is eligible.
        foreach($file in (Get-ChildItem -LiteralPath $work -Force -File)){
            if($file.Name -match '^Pi - (\d{8}-\d{6}.*|Dec - Chudnovsky)\.txt$'){
                Remove-Item -LiteralPath $file.FullName
            }
        }
        if(!(Get-ChildItem -LiteralPath $work -Force)){Remove-Item -LiteralPath $work}
    }
}
function Get-PaperSummary([object[]]$Samples) {
    $o=[ordered]@{samples=$Samples.Count}
    foreach($name in 'compute_ms','process_ms','cpu_ms','user_ms','kernel_ms','peak_MiB','commit_MiB','pi_ms','inside_wall_ms'){
        if(!$Samples[0].PSObject.Properties[$name]){continue}
        $v=@($Samples.$name | Sort-Object)
        $o["median_$name"]=($v[($v.Count-1) -shr 1]+$v[$v.Count -shr 1])/2
        $o["min_$name"]=$v[0]
        $o["max_$name"]=$v[-1]
    }
    [pscustomobject]$o
}

$root=(Get-Location).ProviderPath
$paths=[ordered]@{rapid=(Resolve-Path -LiteralPath $RapidBinary).ProviderPath
                  decimal=(Resolve-Path -LiteralPath $YBinary).ProviderPath
                  harness=$PSCommandPath}
foreach($path in $ExtraSources){
    $file=(Resolve-Path -LiteralPath $path).ProviderPath
    $key=[IO.Path]::GetRelativePath($root,$file)
    if($paths.Contains($key)){throw "Duplicate manifest key $key."}
    $paths[$key]=$file
}
$destination=$ExecutionContext.SessionState.Path.GetUnresolvedProviderPathFromPSPath($OutputPath)
if($destination -in $paths.Values -or !(Test-Path -LiteralPath ([IO.Path]::GetDirectoryName($destination)) -PathType Container)){
    throw 'Choose a separate report path in an existing directory.'
}
$cpuInfo=@(Get-CimInstance Win32_Processor)
$masks=[PaperWindowProbe]::Masks()
if($Tasks -eq 16 -and ($masks[0] -ne '0xFFFF' -or $masks[1] -ne '0xFFFF')){
    throw 'The 16-task protocol requires all 16 logical processors (0xFFFF).'
}
if(Test-Path -LiteralPath $destination){throw 'Choose a new output filename.'}
function Get-ShuffledList([object[]]$items){
    $z=$items.Clone()
    for($i=$z.Count-1;$i -gt 0;--$i){
        $j=[Security.Cryptography.RandomNumberGenerator]::GetInt32($i+1)
        $z[$i],$z[$j]=$z[$j],$z[$i]
    }
    $z
}
$report=[ordered]@{
    processor=$cpuInfo[0].Name.Trim()
    physical_cores=($cpuInfo | Measure-Object NumberOfCores -Sum).Sum
    logical_processors=($cpuInfo | Measure-Object NumberOfLogicalProcessors -Sum).Sum
    affinity=$masks[0]; system_mask=$masks[1]; tasks=$Tasks; rounds=6
    priority='Normal'; omp_num_threads='1'; rest_seconds_before_each=$RestSeconds
    protocol='Six rounds of paired fresh processes. Shuffle positions per round, with each engine first three times at every position. Empty working directories, no cache flush. Total computation includes decimal conversion through N+11. CPU time sums all process threads. Peak working set and private commit in MiB.'
    files=[ordered]@{};sha256=[ordered]@{};schedule=@();runs=@()
}
foreach($key in $paths.Keys){
    $report.files[$key]=[IO.Path]::GetRelativePath($root,$paths[$key])
    $report.sha256[$key]=(Get-FileHash -Algorithm SHA256 -LiteralPath $paths[$key]).Hash
}
$arch=Get-Content -Raw validation/rapid_2026-12-14.json | ConvertFrom-Json -AsHashtable
foreach($key in 'rapid','decimal'){
    if($report.sha256[$key] -ne $arch.sha256[$key]){throw "Different executable for $key"}
}
$orders=@{}
$points=@{}
foreach($N in $Offsets){
    $orders[$N]=@(Get-ShuffledList @('rapid,decimal','rapid,decimal','rapid,decimal','decimal,rapid','decimal,rapid','decimal,rapid'))
    $points[$N]=[ordered]@{N=$N;digits=$null;trials=@();summary=[ordered]@{}}
    $report.runs+=$points[$N]
}
for($i=0;$i -lt 6;++$i){
    foreach($N in (Get-ShuffledList $Offsets)){
        $report.schedule+=[ordered]@{round=$i+1;N=$N;order=$orders[$N][$i].Split(',')}
    }
}
foreach($item in $report.schedule){
    $N=$item.N
    $p=$points[$N]
    $trial=[ordered]@{round=$item.round;order=$item.order}
    foreach($mode in $item.order){
        $v=Measure-PaperSample $mode $N
        if($null -eq $p.digits){$p.digits=$v.digits}
        if($p.digits -cne $v.digits){throw "Digit mismatch at $N."}
        $trial[$mode]=$v
    }
    $p.trials+=[pscustomobject]$trial
    Write-Host "$($item.round) $N $($p.digits) $($trial.rapid.compute_ms) / $($trial.decimal.compute_ms) ms"
    if($item.round -eq 6){
        foreach($mode in 'rapid','decimal'){$p.summary[$mode]=Get-PaperSummary $p.trials.$mode}
    }
    $report | ConvertTo-Json -Depth 28 | Set-Content -LiteralPath $destination -Encoding utf8NoBOM
}
foreach($key in $paths.Keys){
    if((Get-FileHash -Algorithm SHA256 -LiteralPath $paths[$key]).Hash -ne $report.sha256[$key]){throw "Input changed while measuring $key."}
}
Write-Host "Completed $($report.schedule.Count) pairs and checked all hashes."
