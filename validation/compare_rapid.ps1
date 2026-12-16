#requires -Version 7.3
# Run from the project root in x64 PowerShell with the candidate DLLs on PATH.
# Requires an existing licensed Kagari worker. No downloads or machine changes.
# ./validation/compare_rapid.ps1 -Offsets 100000000,1000000 -OutputPath validation/rapid_2026-12-14.json
# Additional sources supplement the candidate translation unit and archived
# next manifest. No program runs until the original control hashes match.
[CmdletBinding()]
param(
    [Alias('Binary')][string]$RapidBinary='./extract_rapid.exe',
    [string]$ModularBinary='./extract_modular.exe',
    [string]$NextBinary='./extract_next.exe',
    [string]$Prefix='C:/msys64/ucrt64',
    [string]$YBinary='tmp/ycruncher/y-cruncher v0.8.7.9547b/Binaries/19-ZN2 ~ Kagari.exe',
    [Alias('Positions')][int[]]$Offsets=@(100000000,1000000),
    [Alias('Threads')][ValidateSet(16)][int]$Tasks=16,
    [ValidateRange(0,3600)][double]$RestSeconds=3,
    [string]$RapidSource='decimal_extract_rapid.cpp',
    [string]$ModularSource='decimal_extract_modular.cpp',
    [Alias('SourceFiles','Sources')][string[]]$ExtraSources=@(),
    [string]$BaselineReport='validation/next_2026-12-14.json',
    [string]$OutputPath='validation/rapid_local.json'
)
$ErrorActionPreference='Stop'
if(!$IsWindows -or [IntPtr]::Size -ne 8){throw 'Requires Windows x64 PowerShell.'}
if(!$Offsets.Count){throw 'Supply at least one position.'}
foreach($position in $Offsets){
    if($position -lt 1000 -or $position -gt 500000000){throw 'Positions must be between 1000 and 500000000.'}
}

# Hold the process handle through exit. PeakPagefileUsage is peak private
# commit. Process CPU times include user and kernel time across all threads.
if(!('RapidWindowProbe' -as [type])){
Add-Type -TypeDefinition @'
using System;
using System.ComponentModel;
using System.Diagnostics;
using System.Runtime.InteropServices;
public static class RapidWindowProbe {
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
            var stdout=p.StandardOutput.ReadToEndAsync();
            var stderr=p.StandardError.ReadToEndAsync();
            ulong mask=0, system=0;
            do {
                uint priority=GetPriorityClass(h);
                if (priority==0 || !GetProcessAffinityMask(h,out ulong current,out ulong all)) {
                    if (p.HasExited) break;
                    throw new Win32Exception(Marshal.GetLastWin32Error());
                }
                if (v.Samples==0) {mask=current;system=all;}
                if (mask!=current || system!=all || priority!=0x20) matched=false;
                v.Samples++;
            } while (!p.WaitForExit(100));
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

function Get-RapidField([string]$Text,[string]$Pattern) {
    $m=[regex]::Match($Text,$Pattern,[Text.RegularExpressions.RegexOptions]::Multiline)
    if(!$m.Success){throw "Missing field matching $Pattern"}
    $m.Groups[1].Value.Trim()
}
function Get-RapidWindow([string]$Text,[int]$N) {
    # Confirm the final labelled row's position, and any partial row.
    # A requested window may straddle a row break or end exactly on it.
    $part=Get-RapidField $Text '^Last Decimal Digits:[ \t]+Pi[ \t]*\n([0-9, :\t\n]+)'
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
function Get-RapidYDetails([string]$Text,[string]$Validation,[int]$N,[int]$TaskCount) {
    $s=$Text.Replace("`r",'')
    $v=$Validation.Replace("`r",'')
    $places=[int](Get-RapidField $s '^Decimal Digits:[ \t]+([0-9,]+)$').Replace(',','')
    $worker=Get-RapidField $v '^Binary:[ \t]+(.+)$'
    $taskSetting=[int](Get-RapidField $v '^[ \t]*TaskDecomposition[ \t]*:[ \t]*(\d+)$')
    $framework=Get-RapidField $v 'Parallelism\s*:\s*\{[^}]*?Framework\s*:\s*"([^"]+)"'
    $cores=[regex]::Match($v,'LogicalCores\s*:\s*(\[[^\]]*\])')
    $selected=if($cores.Success){$cores.Groups[1].Value}else{$null}
    # The validation header can list equivalent hex digits even when
    # conversion is disabled. Check the configuration dump for that option.
    if($worker -cne '19-ZN2 ~ Kagari' -or $places -ne $N+11 -or $taskSetting -ne $TaskCount -or
       $s -notmatch '(?m)^Algorithm:\s+Chudnovsky' -or $s -match 'Exception Encountered' -or
       [int](Get-RapidField $v '^[ \t]*DecimalDigits\s*:\s*(\d+)$') -ne $places -or
       $v -notmatch 'EnableHexDigits\s*:\s*false' -or $v -notmatch 'OutputVerify\s*:\s*false' -or
       $v -notmatch 'Output\s*:\s*\{[^}]*?Framework\s*:\s*"none"' -or
       $v -notmatch '(?m)^\s*Mode\s*:\s*"ram"' -or
       ($TaskCount -eq 1 -and $framework -ne 'none') -or
       ($TaskCount -eq 16 -and $masks[0] -eq '0xFFFF' -and
        ($framework -ne 'pushpool' -or ($selected -replace '\s','') -ne '["0-15"]'))){
        throw "Unexpected worker, task count, computation or output settings at N=$N."
    }
    [ordered]@{
        digits=Get-RapidWindow $s $N
        compute_ms=1000*[double](Get-RapidField $s '^Total Computation Time:\s+([0-9.]+) seconds')
        pi_ms=1000*[double](Get-RapidField $s '^Pi:\s+([0-9.]+) seconds')
        inside_wall_ms=1000*[double](Get-RapidField $s '^Start-to-End Wall Time:\s+([0-9.]+) seconds')
        spot_check_to=[int](Get-RapidField $s '^Spot Check: Good through ([0-9,]+)').Replace(',','')
        program=Get-RapidField $s '^Program:\s+(.+)$'
        profile=Get-RapidField $s '^Tuning Profile:\s+(.+)$'
        worker=$worker; decimal_places=$places; algorithm='Chudnovsky'; mode='ram'
        hex_enabled=$false; digit_files=$false; output_verify=$false
        task_decomposition=$taskSetting; framework=$framework; logical_cpus=$selected
        threading_mode=Get-RapidField $v '^Threading Mode:[ \t]+(.+)$'
    }
}
function Get-RapidEngine([int]$N) {
    if($N -eq 1000000){return 'modular'}
    return 'rapid'
}
function Measure-RapidSample([string]$Mode,[int]$N) {
    $engine=if($Mode -eq 'candidate'){Get-RapidEngine $N}else{$Mode}
    if($Mode -in 'candidate','next') {
        $options=@("$N","--threads=$Tasks",'--timing')
    }else{
        $options=@('pause:-2','priority:0','PII:-1','status:none','custom','pi',"-dec:$($N+11)",
                   '-hex:0','-od:0','-compress:0','-verify:0','-mode:ram',"-TD:$Tasks")
    }
    $info=[Diagnostics.ProcessStartInfo]::new()
    $info.FileName=$paths[$engine]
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
        $run=[RapidWindowProbe]::Measure($info)
        if($run.ExitCode -ne 0){throw "$Mode exited $($run.ExitCode) $($run.Stderr) $($run.Stdout)"}
        if($run.Affinity -ne $masks[0] -or $run.SystemMask -ne $masks[1]){
            throw "$Mode did not inherit the comparison CPU mask."
        }
        $files=@(Get-ChildItem -LiteralPath $work -Force)
        if($Mode -eq 'decimal'){
            if($files.Count -ne 1 -or $files[0].Name -notmatch '^Pi - \d{8}-\d{6}.*\.txt$'){
                throw "Expected exactly one validation file and no digit output at N=$N."
            }
            $fields=Get-RapidYDetails $run.Stdout ([IO.File]::ReadAllText($files[0].FullName)) $N $Tasks
        }else{
            $s=$run.Stderr | ConvertFrom-Json -Depth 24
            if($files.Count -or $run.Stdout -cnotmatch '^[0-9]{12}$' -or $s.engine -cne $engine -or
               $s.certified -isnot [bool] -or !$s.certified -or $s.N -ne $N -or $s.threads -ne $Tasks -or
               ![double]::IsFinite([double]$s.total) -or $s.total -le 0){
                throw "Unexpected or uncertified $Mode result at N=$N."
            }
            $fields=[ordered]@{digits=$run.Stdout;compute_ms=1000*[double]$s.total;stats=$s}
        }
        $fields.binary_key=$engine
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
function Get-RapidSummary([object[]]$Samples) {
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
                  modular=(Resolve-Path -LiteralPath $ModularBinary).ProviderPath
                  next=(Resolve-Path -LiteralPath $NextBinary).ProviderPath
                  decimal=(Resolve-Path -LiteralPath $YBinary).ProviderPath
                  harness=$PSCommandPath
                  baseline_report=(Resolve-Path -LiteralPath $BaselineReport).ProviderPath}
function Add-RapidSource([string]$Path) {
    $file=(Resolve-Path -LiteralPath $Path).ProviderPath
    $key=[IO.Path]::GetRelativePath($root,$file)
    if($paths.Contains($key)){return}
    $paths[$key]=$file
    # Include the full quoted-source closure, including conditional branches.
    if($file -match '\.(?:c|cc|cpp|cxx|h|hh|hpp|hxx|inl)$'){
        foreach($line in [IO.File]::ReadLines($file)){
            if($line -match '^\s*#\s*include\s*"([^"]+)"'){
                $name=$Matches[1]
                $include=Join-Path ([IO.Path]::GetDirectoryName($file)) $name
                if(!(Test-Path -LiteralPath $include -PathType Leaf)){$include=Join-Path $root $name}
                if(!(Test-Path -LiteralPath $include -PathType Leaf)){$include=Join-Path "$Prefix/include/flint" $name}
                if(Test-Path -LiteralPath $include -PathType Leaf){Add-RapidSource $include}
            }
        }
    }
}
# The archived report is only a manifest. No digits or historical times
# are used for verification, timing, or choosing the order of runners.
$baseline=Get-Content -LiteralPath $paths.baseline_report -Raw | ConvertFrom-Json -AsHashtable
if(!$baseline.files.next -or !$baseline.files.decimal -or $baseline.files.Count -ne $baseline.sha256.Count){
    throw 'Expected the archived next comparison file manifest.'
}
$expected=[ordered]@{}
foreach($key in $baseline.files.Keys){
    if($key -in 'next','decimal'){
        $id=$key
    }else{
        $file=$baseline.files[$key]
        Add-RapidSource $file
        $id=[IO.Path]::GetRelativePath($root,(Resolve-Path -LiteralPath $file).ProviderPath)
    }
    if($baseline.sha256[$key] -notmatch '^[0-9A-Fa-f]{64}$'){throw "Missing SHA256 for $key."}
    $expected[$id]=$baseline.sha256[$key]
}
foreach($source in @($RapidSource,$ModularSource,'build_rapid.ps1','build_compact.ps1',
                      'tmp/cm_fft.c','decimal_compact_quotient.c','tmp/rp_fft.o','tmp/rp_quotient.o',
                      "$Prefix/bin/libopenblas.dll","$Prefix/bin/libgmpxx-4.dll")){
    Add-RapidSource $source
}
foreach($source in $ExtraSources){Add-RapidSource $source}
$destination=$ExecutionContext.SessionState.Path.GetUnresolvedProviderPathFromPSPath($OutputPath)
if($destination -in $paths.Values -or !(Test-Path -LiteralPath ([IO.Path]::GetDirectoryName($destination)) -PathType Container)){
    throw 'Choose a separate report path in an existing directory.'
}
$cpuInfo=@(Get-CimInstance Win32_Processor)
$masks=[RapidWindowProbe]::Masks()
if($Tasks -eq 16 -and ($masks[0] -ne '0xFFFF' -or $masks[1] -ne '0xFFFF')){
    throw 'The 16-task protocol requires all 16 logical processors (0xFFFF).'
}
# Fisher-Yates without replacement. Each program occupies each slot twice
# and precedes each other program in three of the six rounds.
function Get-RapidOrders {
    $orders=@('candidate,next,decimal','candidate,decimal,next','next,candidate,decimal',
              'next,decimal,candidate','decimal,candidate,next','decimal,next,candidate')
    for($i=$orders.Count-1;$i -gt 0;--$i){
        $j=[Security.Cryptography.RandomNumberGenerator]::GetInt32($i+1)
        $swap=$orders[$j]
        $orders[$j]=$orders[$i]
        $orders[$i]=$swap
    }
    $orders
}
$report=[ordered]@{
    processor=$cpuInfo[0].Name.Trim()
    physical_cores=($cpuInfo | Measure-Object NumberOfCores -Sum).Sum
    logical_processors=($cpuInfo | Measure-Object NumberOfLogicalProcessors -Sum).Sum
    affinity=$masks[0]; system_mask=$masks[1]; tasks=$Tasks; rounds=6
    priority='Normal'; omp_num_threads='1'; rest_seconds_before_each=$RestSeconds
    protocol='Six rounds per position, using each permutation of candidate, next and decimal once in randomized order. Candidate uses extract_modular at 1,000,000 and extract_rapid otherwise. Fresh processes and empty working directories. No cache flush. Sleep before each timed launch. All three processes must keep the inherited affinity mask and Normal priority on all observations. All child processes get OMP_NUM_THREADS=1. Explicit workers and task counts are separate from OpenMP. Compare all 12 digits at one-based N. Kagari computes through N+11 including decimal conversion. CPU time sums all process threads from creation through exit. Memory peaks are working set and private commit in MiB.'
    files=[ordered]@{};sha256=[ordered]@{};runs=@()
}
foreach($key in $paths.Keys){
    $report.files[$key]=[IO.Path]::GetRelativePath($root,$paths[$key])
    $report.sha256[$key]=(Get-FileHash -Algorithm SHA256 -LiteralPath $paths[$key]).Hash
}
foreach($key in $expected.Keys){
    if($report.sha256[$key] -ne $expected[$key]){throw "Archived next comparison input changed for $key"}
}
if($expected.Count -ne 40 -or $report.sha256.baseline_report -ne 'A1D05DA26FC7F539A84898BDC50AC954E41FF61687BB16EFDA9CAAE9E61D435C'){
    throw 'The original next comparison manifest changed.'
}
$report.baseline_hashes_verified=$expected.Count
foreach($N in $Offsets){
    $point=[ordered]@{N=$N;candidate_engine=(Get-RapidEngine $N);digits=$null;trials=@();summary=[ordered]@{}}
    $orders=@(Get-RapidOrders)
    for($i=0;$i -lt $orders.Count;++$i){
        $order=$orders[$i].Split(',')
        $trial=[ordered]@{round=$i+1;order=$order}
        foreach($mode in $order){
            $v=Measure-RapidSample $mode $N
            if($null -eq $point.digits){$point.digits=$v.digits}
            if($point.digits -cne $v.digits){throw "Digit mismatch at N=$N round $($i+1) $mode."}
            $trial[$mode]=$v
            Write-Host "$N round $($i+1) $mode $($v.digits) $($v.compute_ms) ms"
        }
        $trial.candidate_minus_next_ms=$trial.candidate.compute_ms-$trial.next.compute_ms
        $trial.candidate_minus_decimal_ms=$trial.candidate.compute_ms-$trial.decimal.compute_ms
        $trial.next_minus_decimal_ms=$trial.next.compute_ms-$trial.decimal.compute_ms
        $point.trials+=[pscustomobject]$trial
    }
    foreach($mode in 'candidate','next','decimal'){$point.summary[$mode]=Get-RapidSummary $point.trials.$mode}
    foreach($key in $paths.Keys){
        if((Get-FileHash -Algorithm SHA256 -LiteralPath $paths[$key]).Hash -ne $report.sha256[$key]){
            throw "Input changed while measuring $key."
        }
    }
    $report.runs+=[pscustomobject]$point
    $report | ConvertTo-Json -Depth 28 | Set-Content -LiteralPath $destination -Encoding utf8NoBOM
    Write-Host ($point.summary | ConvertTo-Json -Depth 4 -Compress)
}
