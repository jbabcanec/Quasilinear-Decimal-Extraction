#requires -Version 7.3
# One billion digits. Grid Delta and both Kagari modes. See verify_billion.py.
# Run from the project root with the intended DLLs on PATH. No binaries are fetched.
[CmdletBinding()]
param(
    [Alias('DeltaBinary')][string]$BillionBinary='./extract_billion.exe',
    [string]$YBinary='tmp/ycruncher/y-cruncher v0.8.7.9547b/Binaries/19-ZN2 ~ Kagari.exe',
    [Alias('Offsets')][long[]]$Positions=@(1000000000L),
    [ValidateSet(2,4)][int]$Rounds=2,
    [Alias('Threads')][ValidateSet(16)][int]$Tasks=16,
    [ValidateRange(0,3600)][double]$RestSeconds=2,
    [string[]]$ExtraSources=@(),
    [string]$OutputPath='validation/billion_2026-12-16.json'
)
$ErrorActionPreference='Stop'
if(!$IsWindows -or [IntPtr]::Size -ne 8){throw 'Requires Windows x64 PowerShell.'}
if($Positions.Count -ne 1 -or $Positions[0] -ne 1000000000L){throw 'This protocol is for N=1000000000 only.'}
# Hold the process handle through exit. PeakPagefileUsage is peak private
# commit. Process CPU times include user and kernel time across all threads.
if(!('BillionWindowProbe' -as [type])){
Add-Type -TypeDefinition @'
using System;
using System.ComponentModel;
using System.Diagnostics;
using System.Runtime.InteropServices;
public static class BillionWindowProbe {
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
    [StructLayout(LayoutKind.Sequential)]
    struct MemoryStatus {
        public uint Length, Load;
        public ulong TotalPhys, AvailPhys, TotalPageFile, AvailPageFile;
        public ulong TotalVirtual, AvailVirtual, AvailExtendedVirtual;
    }
    [StructLayout(LayoutKind.Sequential)]
    struct Performance {
        public uint Size;
        public ulong CommitTotal, CommitLimit, CommitPeak, PhysicalTotal, PhysicalAvailable;
        public ulong SystemCache, KernelTotal, KernelPaged, KernelNonpaged, PageSize;
        public uint HandleCount, ProcessCount, ThreadCount;
    }
    [DllImport("kernel32.dll",SetLastError=true)]
    static extern bool GlobalMemoryStatusEx(ref MemoryStatus m);
    [DllImport("psapi.dll",SetLastError=true)]
    static extern bool GetPerformanceInfo(out Performance p,uint size);
    public sealed class Reading {
        public string utc;
        public uint load_pct;
        public double total_physical_MiB, available_physical_MiB, available_commit_MiB;
        public double commit_limit_MiB, free_commit_MiB;
    }
    public static Reading Memory() {
        MemoryStatus m = new MemoryStatus { Length=(uint)Marshal.SizeOf(typeof(MemoryStatus)) };
        if (!GlobalMemoryStatusEx(ref m) ||
            !GetPerformanceInfo(out Performance p,(uint)Marshal.SizeOf(typeof(Performance))))
            throw new Win32Exception(Marshal.GetLastWin32Error());
        // AvailPageFile is the calling process's allowance. The system-wide
        // headroom uses CommitLimit minus CommitTotal measured in pages.
        return new Reading {
            utc=DateTime.UtcNow.ToString("o"), load_pct=m.Load,
            total_physical_MiB=m.TotalPhys/1048576.0,
            available_physical_MiB=m.AvailPhys/1048576.0,
            available_commit_MiB=m.AvailPageFile/1048576.0,
            commit_limit_MiB=p.CommitLimit*p.PageSize/1048576.0,
            free_commit_MiB=(p.CommitLimit>p.CommitTotal ? p.CommitLimit-p.CommitTotal : 0)*p.PageSize/1048576.0
        };
    }
    public sealed class Result {
        public Reading Before, After;
        public bool CommitLow;
        public uint PageFaults;
        public int MemorySamples;
        public double MinFreeCommitMiB, MinAvailableMiB;
        public void Observe(Reading m) {
            if (MemorySamples==0 || m.free_commit_MiB<MinFreeCommitMiB)
                MinFreeCommitMiB=m.free_commit_MiB;
            if (MemorySamples==0 || m.available_physical_MiB<MinAvailableMiB)
                MinAvailableMiB=m.available_physical_MiB;
            MemorySamples++;
        }
        public string Affinity, SystemMask, StartedUtc;
        public byte[] Stdout, Stderr;
        public bool PolicyOK, TimesOK, MemoryOK;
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
            using var so=new System.IO.MemoryStream();
            using var se=new System.IO.MemoryStream();
            v.Before=Memory();
            if (v.Before.free_commit_MiB<6144.0) { v.CommitLow=true; return v; }
            v.Observe(v.Before);
            var watch=Stopwatch.StartNew();
            if (!p.Start()) throw new Exception("Process failed to start");
            var h=p.Handle;
            // Sample before reader initialization, which can outlast a tiny job.
            matched=GetProcessAffinityMask(h,out ulong mask,out ulong system) && GetPriorityClass(h)==0x20;
            v.Samples=1;
            var stdout=p.StandardOutput.BaseStream.CopyToAsync(so);
            var stderr=p.StandardError.BaseStream.CopyToAsync(se);
            while (!p.WaitForExit(100)) {
                v.Observe(Memory());
                uint priority=GetPriorityClass(h);
                if (priority==0 || !GetProcessAffinityMask(h,out ulong current,out ulong all)) {
                    if (p.HasExited) break;
                    matched=false;
                    continue;
                }
                if (mask!=current || system!=all || priority!=0x20) matched=false;
                v.Samples++;
            }
            p.WaitForExit();
            watch.Stop();
            v.After=Memory();
            v.Observe(v.After);
            v.WallMs=watch.Elapsed.TotalMilliseconds;
            v.ExitCode=p.ExitCode;
            v.TimesOK=GetProcessTimes(h,out long start,out long end,out long kernel,out long user);
            v.MemoryOK=GetProcessMemoryInfo(h,out Counters c,(uint)Marshal.SizeOf(typeof(Counters)));
            v.UserMs=user/10000.0;
            v.KernelMs=kernel/10000.0;
            v.StartedUtc=v.TimesOK ? DateTime.FromFileTimeUtc(start).ToString("o") : null;
            v.PageFaults=c.PageFaultCount;
            v.PeakMiB=c.PeakWorkingSetSize/1048576.0;
            v.CommitMiB=c.PeakPagefileUsage/1048576.0;
            stdout.GetAwaiter().GetResult();
            stderr.GetAwaiter().GetResult();
            v.Stdout=so.ToArray();
            v.Stderr=se.ToArray();
            v.PolicyOK=matched && mask!=0;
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
function Get-PaperWindow([string]$Text,[long]$N) {
    # Confirm the final labelled row's position, and any partial row.
    # A requested window may straddle a row break or end exactly on it.
    $part=Get-PaperField $Text '^Last Decimal Digits:[ \t]+Pi[ \t]*\n([0-9, :\t\n]+)'
    $tail=[regex]::Match($part,'(?m)^([0-9 \t]+):[ \t]*([0-9,]+)[ \t]*(?:\n([0-9 \t]+))?\z')
    $full=$tail.Groups[1].Value -replace '\s',''
    $rest=$tail.Groups[3].Value -replace '\s',''
    $end=$N+11
    if(!$tail.Success -or $full.Length -ne 50 -or $rest.Length -ne $end%50 -or
       [long]$tail.Groups[2].Value.Replace(',','') -ne $end-$rest.Length){
        throw "Unexpected last decimal rows at N=$N."
    }
    $combined=$full+$rest
    $combined.Substring($combined.Length-12)
}
function Get-PaperYDetails([string]$Text,[string]$Validation,[long]$N,[int]$TaskCount) {
    $s=$Text.Replace("`r",'')
    $v=$Validation.Replace("`r",'')
    $places=[long](Get-PaperField $s '^Decimal Digits:[ \t]+([0-9,]+)$').Replace(',','')
    $worker=Get-PaperField $v '^Binary:[ \t]+(.+)$'
    $taskSetting=[long](Get-PaperField $v '^[ \t]*TaskDecomposition[ \t]*:[ \t]*(\d+)$')
    $framework=Get-PaperField $v 'Parallelism\s*:\s*\{[^}]*?Framework\s*:\s*"([^"]+)"'
    $cores=[regex]::Match($v,'LogicalCores\s*:\s*(\[[^\]]*\])')
    $selected=if($cores.Success){$cores.Groups[1].Value}else{$null}
    # The validation header can list equivalent hex digits even when
    # conversion is disabled. Check the configuration dump for that option.
    if($worker -cne '19-ZN2 ~ Kagari' -or $places -ne $N+11 -or $taskSetting -ne $TaskCount -or
       $s -notmatch '(?m)^Algorithm:\s+Chudnovsky' -or $s -match 'Exception Encountered' -or
       [long](Get-PaperField $v '^[ \t]*DecimalDigits\s*:\s*(\d+)$') -ne $places -or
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
        base_ms=1000*[double](Get-PaperField $s '^Base Converting:\s*\nTime:\s+([0-9.]+) seconds')
        inside_wall_ms=1000*[double](Get-PaperField $s '^Start-to-End Wall Time:\s+([0-9.]+) seconds')
        spot_check_to=if($spot.Success){[long]$spot.Groups[1].Value.Replace(',','')}else{$null}
        program=Get-PaperField $s '^Program:\s+(.+)$'
        profile=Get-PaperField $s '^Tuning Profile:\s+(.+)$'
        worker=$worker; decimal_places=$places; algorithm='Chudnovsky'; mode='ram'
        hex_enabled=$false; digit_files=$false; output_verify=$false
        task_decomposition=$taskSetting; framework=$framework; logical_cpus=$selected
        threading_mode=Get-PaperField $v '^Threading Mode:[ \t]+(.+)$'
    }
}

function Measure-BillionSample([string]$Mode,[long]$N,[int]$Round){
    if($Mode -eq 'delta') {
        $options=@("$N","--threads=$Tasks",'--timing')
    }else{
        $algo=if($Mode -eq 'reduced'){2}else{0}
        $options=@('pause:-2','priority:0','PII:-1','status:none','custom','pi',"-algorithm:$algo","-dec:$($N+11)",
                   '-hex:0','-od:0','-compress:0','-verify:0','-mode:ram',"-TD:$Tasks")
    }
    $info=[Diagnostics.ProcessStartInfo]::new()
    $info.FileName=if($Mode -eq 'delta'){$paths.delta}else{$paths.decimal}
    $info.UseShellExecute=$false
    $info.CreateNoWindow=$true
    $info.RedirectStandardOutput=$true
    $info.RedirectStandardError=$true
    $info.Environment['OMP_NUM_THREADS']='1'
    [void]$info.Environment.Remove('RAPID_SPILL_DIR')
    foreach($opt in $options){$info.ArgumentList.Add($opt)}
    $runID="n$N-r$Round-$Mode"
    $dir=Join-Path $raw $runID
    $work=Join-Path $dir 'work'
    $rec=[ordered]@{
        binary_key=$Mode; args=$options; omp_num_threads=$info.Environment['OMP_NUM_THREADS']
        raw_dir=[IO.Path]::GetRelativePath($parent,$dir); status='failed'; error=$null
    }
    try {
        [void](New-Item -ItemType Directory -Path $dir)
        [void](New-Item -ItemType Directory -Path $work)
        $info.WorkingDirectory=$work
        if($RestSeconds -gt 0){Start-Sleep -Seconds $RestSeconds}
        $run=[BillionWindowProbe]::Measure($info)
        $rec.memory_before=$run.Before
        if($run.CommitLow){
            $rec.status='blocked'
            throw "Launch withheld. Free system commit $($run.Before.free_commit_MiB) MiB is below 6144 MiB."
        }
        $rec.memory_after=$run.After
        $rec.memory_samples=$run.MemorySamples
        $rec.min_available_physical_MiB=$run.MinAvailableMiB
        $rec.min_free_commit_MiB=$run.MinFreeCommitMiB
        $rec.exit_code=$run.ExitCode
        $rec.process_ms=$run.WallMs
        $rec.affinity=$run.Affinity
        $rec.system_mask=$run.SystemMask
        $rec.policy_samples=$run.Samples
        $rec.priority=if($run.PolicyOK){'Normal'}else{'unconfirmed'}
        if($run.TimesOK){
            $rec.started_utc=$run.StartedUtc
            $rec.cpu_ms=$run.UserMs+$run.KernelMs
            $rec.cpu_seconds=$rec.cpu_ms/1000
            $rec.user_ms=$run.UserMs
            $rec.kernel_ms=$run.KernelMs
        }
        if($run.MemoryOK){
            $rec.peak_MiB=$run.PeakMiB
            $rec.commit_MiB=$run.CommitMiB
            $rec.page_faults=$run.PageFaults
            $rec.peak_above_initial_available=$run.PeakMiB -gt $run.Before.available_physical_MiB
            $rec.low_physical_sample=$run.MinAvailableMiB -lt 1024
            $rec.low_commit_sample=$run.MinFreeCommitMiB -lt 1024
        }
        [IO.File]::WriteAllBytes((Join-Path $dir 'stdout.txt'),$run.Stdout)
        [IO.File]::WriteAllBytes((Join-Path $dir 'stderr.txt'),$run.Stderr)
        $outText=[Text.Encoding]::UTF8.GetString($run.Stdout).Trim()
        $errText=[Text.Encoding]::UTF8.GetString($run.Stderr).Trim()
        if($run.ExitCode -ne 0){throw "$Mode exited $($run.ExitCode). See $($rec.raw_dir)."}
        if(!$run.PolicyOK -or $run.Affinity -ne $masks[0] -or $run.SystemMask -ne $masks[1]){
            throw "Could not confirm inherited CPU mask and Normal priority."
        }
        if(!$run.TimesOK -or !$run.MemoryOK){throw 'Missing Windows process counters.'}
        $files=@(Get-ChildItem -LiteralPath $work -Force)
        if($Mode -ne 'delta'){
            if($files.Count -ne 1 -or $files[0].Name -notmatch '^Pi - \d{8}-\d{6}.*\.txt$'){
                throw "Expected exactly one validation file and no digit output at N=$N."
            }
            $fields=Get-PaperYDetails $outText ([IO.File]::ReadAllText($files[0].FullName)) $N $Tasks
            $algoName=Get-PaperField ($outText.Replace("`r",'')) '^Algorithm:[ \t]+(.+)$'
            $expected=if($Mode -eq 'reduced'){'Chudnovsky (1988) (reduced memory)'}else{'Chudnovsky (1988)'}
            if($algoName -cne $expected){throw "Unexpected algorithm $algoName"}
            $fields.algorithm=$algoName
        }else{
            $s=$errText | ConvertFrom-Json -Depth 24
            if($files.Count -or $outText -cnotmatch '^[0-9]{12}$' -or $s.engine -cne $Mode -or
               $s.depth -ne 0 -or $s.certified -isnot [bool] -or !$s.certified -or $s.N -ne $N -or $s.threads -ne $Tasks -or
               ![double]::IsFinite([double]$s.total) -or $s.total -le 0){
                throw "Unexpected or uncertified $Mode result at N=$N."
            }
            $fields=[ordered]@{digits=$outText;compute_ms=1000*[double]$s.total;stats=$s}
        }
        foreach($key in $fields.Keys){$rec[$key]=$fields[$key]}
        $rec.status='ok'
    }catch{
        $rec.error=$_.Exception.Message
    }
    $rec.raw_sha256=[ordered]@{}
    if(Test-Path -LiteralPath $dir){
        foreach($f in Get-ChildItem -LiteralPath $dir -Recurse -File -Force){
            $rec.raw_sha256[[IO.Path]::GetRelativePath($dir,$f.FullName)]=(Get-FileHash -LiteralPath $f.FullName -Algorithm SHA256).Hash
        }
    }
    [pscustomobject]$rec
}
$root=(Get-Location).ProviderPath
$paths=[ordered]@{
    delta=(Resolve-Path -LiteralPath $BillionBinary).ProviderPath
    decimal=(Resolve-Path -LiteralPath $YBinary).ProviderPath
    harness=$PSCommandPath
    verifier=(Resolve-Path -LiteralPath (Join-Path $PSScriptRoot 'verify_billion.py')).ProviderPath
}
# Hash both generated adapters and inputs to the generators. Follow local
# quoted includes using the source directory first and the project root next.
$queue=[Collections.Generic.Queue[string]]::new()
foreach($src in @(
    'decimal_extract_delta.cpp','build_delta.ps1','build_compact.ps1',
    'decimal_compact_core.hpp','decimal_compact_mul.hpp','decimal_compact_scratch.h',
    'decimal_compact_quotient.c','decimal_sprint_quotient.c','decimal_swift_build.py',
    'decimal_cpu_cycle.c','decimal_next_fft.c',
    'tmp/cpu_mpn_mul.c','tmp/cpu_sd_fft.c','tmp/cpu_sd_ifft.c',
    'tmp/cm_mpn.c','tmp/cm_cycle.c','tmp/cm_fft.c','tmp/cm_sd_ifft.c',
    'tmp/sw_mpn.c','tmp/sw_cycle.c','tmp/sw_fft.c','tmp/sw_quotient.c',
    'tmp/dl_core.hpp','tmp/dl_mul.hpp','tmp/dl_scratch.h','tmp/dl_cycle.c',
    'tmp/dl_mpn.c','tmp/dl_quotient.c',
    'build_grid.ps1','build_billion.ps1','decimal_grid_build.py','decimal_billion_build.py',
    'tmp/grid_chain.c','tmp/grid_quotient.c','tmp/billion_main.cpp','tmp/billion_leaf.hpp'
)+$ExtraSources){ $queue.Enqueue((Resolve-Path -LiteralPath $src).ProviderPath) }
foreach($src in Get-ChildItem -LiteralPath $root -Filter 'decimal_delta*' -File){
    if($src.Extension -in '.c','.cpp','.h','.hpp','.py'){$queue.Enqueue($src.FullName)}
}
while($queue.Count){
    $file=$queue.Dequeue()
    $key=[IO.Path]::GetRelativePath($root,$file)
    if($paths.Contains($key)){continue}
    $paths[$key]=$file
    if([IO.Path]::GetExtension($file) -notin '.c','.cpp','.h','.hpp'){continue}
    foreach($match in [regex]::Matches([IO.File]::ReadAllText($file),'(?m)^\s*#\s*include\s*"([^"\r\n]+)"')){
        foreach($folder in @([IO.Path]::GetDirectoryName($file),$root)){
            $inc=[IO.Path]::GetFullPath($match.Groups[1].Value,$folder)
            if([IO.File]::Exists($inc)){ $queue.Enqueue($inc); break }
        }
    }
}
$destination=$ExecutionContext.SessionState.Path.GetUnresolvedProviderPathFromPSPath($OutputPath)
if($destination -in $paths.Values -or !(Test-Path -LiteralPath ([IO.Path]::GetDirectoryName($destination)) -PathType Container)){
    throw 'Choose a separate report path in an existing directory.'
}
$cpuInfo=@(Get-CimInstance Win32_Processor)
$masks=[BillionWindowProbe]::Masks()
if($Tasks -eq 16 -and ($masks[0] -ne '0xFFFF' -or $masks[1] -ne '0xFFFF')){
    throw 'The 16-task protocol requires all 16 logical processors (0xFFFF).'
}
if(Test-Path -LiteralPath $destination){throw 'Choose a new output filename.'}

$parent=[IO.Path]::GetDirectoryName($destination)
$raw=Join-Path $parent ([IO.Path]::GetFileNameWithoutExtension($destination)+'_raw')
if(Test-Path -LiteralPath $raw){throw "Existing raw output directory $raw"}
$report=[ordered]@{
    processor=$cpuInfo[0].Name.Trim()
    physical_cores=($cpuInfo | Measure-Object NumberOfCores -Sum).Sum
    logical_processors=($cpuInfo | Measure-Object NumberOfLogicalProcessors -Sum).Sum
    affinity=$masks[0]; system_mask=$masks[1]; tasks=$Tasks; rounds=$Rounds
    priority='Normal'; omp_num_threads='1'; rest_seconds_before_each=$RestSeconds
    schema='billion-y-v1'; min_start_commit_MiB=6144
    memory_protocol='Windows system snapshots immediately before and after launch-to-exit, plus samples at roughly 100 ms intervals. GlobalMemoryStatusEx supplies available physical and process-available commit. GetPerformanceInfo supplies system commit headroom. The 6144 MiB launch cutoff applies to system commit only. Flags identify samples below 1024 MiB and working sets above initially available memory. Faults include soft faults.'
    protocol='Fresh processes in empty directories. No cache flush. Launch order alternates by round. Delta returns 12 digits from N. Kagari runs both standard and reduced-memory Chudnovsky through N+11 in RAM without writing a digit file. Report all samples.'
    files=[ordered]@{};sha256=[ordered]@{};schedule=@();runs=@();status='running'
}
foreach($key in $paths.Keys){
    $report.files[$key]=[IO.Path]::GetRelativePath($root,$paths[$key])
    $report.sha256[$key]=(Get-FileHash -Algorithm SHA256 -LiteralPath $paths[$key]).Hash
}

if($report.sha256.decimal -cne '6C245A9C26D269C5BA3F66D92E91B3ABEA41743727996C29FE5BEE07E290FE01'){
    throw 'Expected the original Kagari worker SHA-256.'
}
$points=@{}
foreach($N in $Positions){
    $points[$N]=[ordered]@{N=$N;digits=$null;trials=@()}
    $report.runs+=$points[$N]
}
for($i=1;$i -le $Rounds;++$i){
    $order=switch($i%4){
        1 { @('delta','decimal','reduced') }
        2 { @('reduced','decimal','delta') }
        3 { @('decimal','delta','reduced') }
        0 { @('reduced','delta','decimal') }
    }
    foreach($N in $Positions){
        $report.schedule+=[ordered]@{N=$N;round=$i;order=$order}
    }
}
[void](New-Item -ItemType Directory -Path $raw)
[IO.File]::Open($destination,[IO.FileMode]::CreateNew).Dispose()
function Save-BillionReport {
    $tmp=Join-Path $raw 'in-progress.json'
    [IO.File]::WriteAllText($tmp,($report | ConvertTo-Json -Depth 32))
    # Dropbox can briefly hold either path open between samples.
    for($attempt=0; ; ++$attempt){
        try { [IO.File]::Move($tmp,$destination,$true); break }
        catch [System.UnauthorizedAccessException],[System.IO.IOException] {
            if($attempt -ge 15){throw}
            Start-Sleep -Milliseconds 120
        }
    }
}
Save-BillionReport
$failed=$false
foreach($item in $report.schedule){
    $N=$item.N
    $p=$points[$N]
    $trial=[ordered]@{round=$item.round;order=$item.order;status='running'}
    $p.trials+=$trial
    foreach($mode in $item.order){
        $trial[$mode]=[ordered]@{status='running'}
        Save-BillionReport
        Write-Host "N=$N round $($item.round) $mode"
        $sample=Measure-BillionSample $mode $N $item.round
        $trial[$mode]=$sample
        if($sample.status -eq 'blocked'){
            $trial.status='blocked'
            $report.status='blocked'
            Save-BillionReport
            throw $sample.error
        }
        if($sample.status -eq 'ok'){
            if($sample.low_physical_sample -or $sample.low_commit_sample -or $sample.peak_above_initial_available){
                Write-Warning "Memory pressure indicators for $mode. Sample minima were $($sample.min_available_physical_MiB) MiB available physical and $($sample.min_free_commit_MiB) MiB free commit."
            }
            Write-Host "  $($sample.digits)  $($sample.compute_ms) ms compute, $($sample.process_ms) ms process, $($sample.peak_MiB) MiB peak"
        }else{
            Write-Host "  Failed. $($sample.error)"
        }
        Save-BillionReport
    }
    $trial.status='matched'
    foreach($mode in $item.order){
        $result=$trial[$mode]
        if($result.status -ne 'ok'){
            $trial.status='failed'
            break
        }
        if($result.digits -cne $trial.delta.digits -or ($null -ne $p.digits -and $result.digits -cne $p.digits)){
            $trial.status='mismatch'
        }
    }
    if($trial.status -eq 'matched'){$p.digits=$trial.delta.digits}
    if($trial.status -ne 'matched'){$failed=$true}
    Save-BillionReport
}
$report.changed_inputs=@()
foreach($key in $paths.Keys){
    if(!(Test-Path -LiteralPath $paths[$key]) -or (Get-FileHash -Algorithm SHA256 -LiteralPath $paths[$key]).Hash -ne $report.sha256[$key]){
        $report.changed_inputs+=$key
        $failed=$true
    }
}
$report.status=if($failed){'failed'}else{'complete'}
Save-BillionReport
if($failed){throw "Failures or changed inputs. Review $destination"}
Write-Host "All rounds matched. See $destination"
