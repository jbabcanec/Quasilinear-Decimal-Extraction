#requires -Version 7.3
# Per-process Sprint, Rapid and optional Kagari measurements. Adapted from rapid_paper/replicate.ps1.
# Run from the project root with the intended DLLs on PATH. No binaries are fetched.
[CmdletBinding()]
param(
    [string]$SprintBinary='./extract_sprint.exe',
    [string]$RapidBinary='./extract_rapid.exe',
    [switch]$PairOnly,
    [string]$YBinary='tmp/ycruncher/y-cruncher v0.8.7.9547b/Binaries/19-ZN2 ~ Kagari.exe',
    [Alias('Offsets')][long[]]$Positions=@(10000000L),
    [ValidateSet(2,4,6)][int]$Rounds=6,
    [Alias('Threads')][ValidateSet(16)][int]$Tasks=16,
    [ValidateRange(0,3600)][double]$RestSeconds=0.5,
    [string[]]$ExtraSources=@(),
    [string]$OutputPath='validation/sprint.json'
)
$ErrorActionPreference='Stop'
if(!$IsWindows -or [IntPtr]::Size -ne 8){throw 'Requires Windows x64 PowerShell.'}
if(!$Positions.Count){throw 'Supply at least one position.'}
if(($Positions | Sort-Object -Unique | Measure-Object).Count -ne $Positions.Count){throw 'Duplicate positions.'}
foreach($position in $Positions){
    if($position -lt 1000 -or $position -gt 100000000L){throw 'Positions must be between 1000 and 100000000.'}
}
# Hold the process handle through exit. PeakPagefileUsage is peak private
# commit. Process CPU times include user and kernel time across all threads.
if(!('SprintWindowProbe' -as [type])){
Add-Type -TypeDefinition @'
using System;
using System.ComponentModel;
using System.Diagnostics;
using System.Runtime.InteropServices;
public static class SprintWindowProbe {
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
            var watch=Stopwatch.StartNew();
            if (!p.Start()) throw new Exception("Process failed to start");
            var h=p.Handle;
            // Sample before reader initialization, which can outlast a tiny job.
            matched=GetProcessAffinityMask(h,out ulong mask,out ulong system) && GetPriorityClass(h)==0x20;
            v.Samples=1;
            var stdout=p.StandardOutput.BaseStream.CopyToAsync(so);
            var stderr=p.StandardError.BaseStream.CopyToAsync(se);
            while (!p.WaitForExit(100)) {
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
            v.WallMs=watch.Elapsed.TotalMilliseconds;
            v.ExitCode=p.ExitCode;
            v.TimesOK=GetProcessTimes(h,out long start,out long end,out long kernel,out long user);
            v.MemoryOK=GetProcessMemoryInfo(h,out Counters c,(uint)Marshal.SizeOf(typeof(Counters)));
            v.UserMs=user/10000.0;
            v.KernelMs=kernel/10000.0;
            v.StartedUtc=v.TimesOK ? DateTime.FromFileTimeUtc(start).ToString("o") : null;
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

function Measure-SprintSample([string]$Mode,[long]$N,[int]$Round){
    if($Mode -ne 'decimal') {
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
        $run=[SprintWindowProbe]::Measure($info)
        $rec.exit_code=$run.ExitCode
        $rec.process_ms=$run.WallMs
        $rec.affinity=$run.Affinity
        $rec.system_mask=$run.SystemMask
        $rec.policy_samples=$run.Samples
        $rec.priority=if($run.PolicyOK){'Normal'}else{'unconfirmed'}
        if($run.TimesOK){
            $rec.started_utc=$run.StartedUtc
            $rec.cpu_ms=$run.UserMs+$run.KernelMs
            $rec.user_ms=$run.UserMs
            $rec.kernel_ms=$run.KernelMs
        }
        if($run.MemoryOK){
            $rec.peak_MiB=$run.PeakMiB
            $rec.commit_MiB=$run.CommitMiB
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
        if($Mode -eq 'decimal'){
            if($files.Count -ne 1 -or $files[0].Name -notmatch '^Pi - \d{8}-\d{6}.*\.txt$'){
                throw "Expected exactly one validation file and no digit output at N=$N."
            }
            $fields=Get-PaperYDetails $outText ([IO.File]::ReadAllText($files[0].FullName)) $N $Tasks
        }else{
            $s=$errText | ConvertFrom-Json -Depth 24
            if($files.Count -or $outText -cnotmatch '^[0-9]{12}$' -or $s.engine -cne $Mode -or
               $s.certified -isnot [bool] -or !$s.certified -or $s.N -ne $N -or $s.threads -ne $Tasks -or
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
$paths=[ordered]@{sprint=(Resolve-Path -LiteralPath $SprintBinary).ProviderPath
                  rapid=(Resolve-Path -LiteralPath $RapidBinary).ProviderPath
                  harness=$PSCommandPath}
if(!$PairOnly){$paths.decimal=(Resolve-Path -LiteralPath $YBinary).ProviderPath}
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
$masks=[SprintWindowProbe]::Masks()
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
    pair_only=[bool]$PairOnly
    protocol='Fresh processes, empty working directories and no cache flush. Shuffle positions each round. Every relative order occurs equally often at each position. Compare 12 digits from each engine. Kagari, when included, computes through N+11. Individual samples only.'
    files=[ordered]@{};sha256=[ordered]@{};schedule=@();runs=@();status='running'
}
foreach($key in $paths.Keys){
    $report.files[$key]=[IO.Path]::GetRelativePath($root,$paths[$key])
    $report.sha256[$key]=(Get-FileHash -Algorithm SHA256 -LiteralPath $paths[$key]).Hash
}

if(!$PairOnly -and $report.sha256.decimal -cne '6C245A9C26D269C5BA3F66D92E91B3ABEA41743727996C29FE5BEE07E290FE01'){
    throw 'Expected the original Kagari worker SHA-256.'
}
function Get-ShuffledList([object[]]$items){
    $z=$items.Clone()
    for($i=$z.Count-1;$i -gt 0;--$i){
        $j=[Security.Cryptography.RandomNumberGenerator]::GetInt32($i+1)
        $z[$i],$z[$j]=$z[$j],$z[$i]
    }
    $z
}
# Each selected order and its reverse balance every pair. At six rounds
# the three distinct middle engines give all six three-way permutations.
$points=@{}
$orders=@{}
foreach($N in $Positions){
    $points[$N]=[ordered]@{N=$N;digits=$null;trials=@()}
    $report.runs+=$points[$N]
    $choices=if($PairOnly){
        @('sprint,rapid','sprint,rapid','sprint,rapid')
    }else{
        @('sprint,rapid,decimal','rapid,sprint,decimal','rapid,decimal,sprint')
    }
    $choices=@(Get-ShuffledList $choices)
    $schedule=@()
    for($i=0;$i -lt $Rounds/2;++$i){
        $schedule+=$choices[$i]
        $rev=$choices[$i].Split(',')
        [array]::Reverse($rev)
        $schedule+=($rev -join ',')
    }
    $orders[$N]=@(Get-ShuffledList $schedule)
}
for($i=0;$i -lt $Rounds;++$i){
    foreach($N in (Get-ShuffledList $Positions)){
        $report.schedule+=[ordered]@{N=$N;round=$i+1;order=$orders[$N][$i].Split(',')}
    }
}
[void](New-Item -ItemType Directory -Path $raw)
[IO.File]::Open($destination,[IO.FileMode]::CreateNew).Dispose()
function Save-SprintReport {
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
Save-SprintReport
$failed=$false
foreach($item in $report.schedule){
    $N=$item.N
    $p=$points[$N]
    $trial=[ordered]@{round=$item.round;order=$item.order;status='running'}
    $p.trials+=$trial
    foreach($mode in $item.order){
        $trial[$mode]=[ordered]@{status='running'}
        Save-SprintReport
        Write-Host "N=$N round $($item.round) $mode"
        $sample=Measure-SprintSample $mode $N $item.round
        $trial[$mode]=$sample
        if($sample.status -eq 'ok'){
            Write-Host "  $($sample.digits)  $($sample.compute_ms) ms compute, $($sample.process_ms) ms process, $($sample.peak_MiB) MiB peak"
        }else{
            Write-Host "  Failed. $($sample.error)"
        }
        Save-SprintReport
    }
    $trial.status='matched'
    foreach($mode in $item.order){
        $result=$trial[$mode]
        if($result.status -ne 'ok'){
            $trial.status='failed'
            break
        }
        if($result.digits -cne $trial.sprint.digits -or ($null -ne $p.digits -and $result.digits -cne $p.digits)){
            $trial.status='mismatch'
        }
    }
    if($trial.status -eq 'matched'){$p.digits=$trial.sprint.digits}
    if($trial.status -ne 'matched'){$failed=$true}
    Save-SprintReport
}
$report.changed_inputs=@()
foreach($key in $paths.Keys){
    if(!(Test-Path -LiteralPath $paths[$key]) -or (Get-FileHash -Algorithm SHA256 -LiteralPath $paths[$key]).Hash -ne $report.sha256[$key]){
        $report.changed_inputs+=$key
        $failed=$true
    }
}
$report.status=if($failed){'failed'}else{'complete'}
Save-SprintReport
if($failed){throw "Failures or changed inputs. Review $destination"}
Write-Host "All rounds matched. See $destination"
