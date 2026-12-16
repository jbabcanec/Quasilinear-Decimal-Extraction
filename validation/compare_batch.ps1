#requires -Version 7.3
# CPU-only smoke comparison for the proof of concept. Run at the repo root.
param([string]$OutputPath='validation/batch_local.json',
      [string]$YBinary='tmp/ycruncher/y-cruncher v0.8.7.9547b/Binaries/19-ZN2 ~ Kagari.exe',
      [int[]]$Offsets=@(100000,1000000))
$ErrorActionPreference='Stop'
$Tasks=1
$RestSeconds=1
# Hold the process handle through exit. PeakPagefileUsage is peak private
# commit. Process CPU times include user and kernel time across all threads.
if(!('BatchWindowProbe' -as [type])){
Add-Type -TypeDefinition @'
using System;
using System.ComponentModel;
using System.Diagnostics;
using System.Runtime.InteropServices;
public static class BatchWindowProbe {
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

function Get-BatchField([string]$Text,[string]$Pattern) {
    $m=[regex]::Match($Text,$Pattern,[Text.RegularExpressions.RegexOptions]::Multiline)
    if(!$m.Success){throw "Missing field matching $Pattern"}
    $m.Groups[1].Value.Trim()
}
function Get-BatchWindow([string]$Text,[int]$N) {
    # Confirm the final labelled row's position, and any partial row.
    # A requested window may straddle a row break or end exactly on it.
    $part=Get-BatchField $Text '^Last Decimal Digits:[ \t]+Pi[ \t]*\n([0-9, :\t\n]+)'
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
function Get-BatchYDetails([string]$Text,[string]$Validation,[int]$N,[int]$TaskCount) {
    $s=$Text.Replace("`r",'')
    $v=$Validation.Replace("`r",'')
    $places=[int](Get-BatchField $s '^Decimal Digits:[ \t]+([0-9,]+)$').Replace(',','')
    $worker=Get-BatchField $v '^Binary:[ \t]+(.+)$'
    $taskSetting=[int](Get-BatchField $v '^[ \t]*TaskDecomposition[ \t]*:[ \t]*(\d+)$')
    $framework=Get-BatchField $v 'Parallelism\s*:\s*\{[^}]*?Framework\s*:\s*"([^"]+)"'
    $cores=[regex]::Match($v,'LogicalCores\s*:\s*(\[[^\]]*\])')
    $selected=if($cores.Success){$cores.Groups[1].Value}else{$null}
    # The validation header can list equivalent hex digits even when
    # conversion is disabled. Check the configuration dump for that option.
    if($worker -cne '19-ZN2 ~ Kagari' -or $places -ne $N+11 -or $taskSetting -ne $TaskCount -or
       $s -notmatch '(?m)^Algorithm:\s+Chudnovsky' -or $s -match 'Exception Encountered' -or
       [int](Get-BatchField $v '^[ \t]*DecimalDigits\s*:\s*(\d+)$') -ne $places -or
       $v -notmatch 'EnableHexDigits\s*:\s*false' -or $v -notmatch 'OutputVerify\s*:\s*false' -or
       $v -notmatch 'Output\s*:\s*\{[^}]*?Framework\s*:\s*"none"' -or
       $v -notmatch '(?m)^\s*Mode\s*:\s*"ram"' -or
       ($TaskCount -eq 1 -and $framework -ne 'none') -or
       ($TaskCount -eq 16 -and $masks[0] -eq '0xFFFF' -and
        ($framework -ne 'pushpool' -or ($selected -replace '\s','') -ne '["0-15"]'))){
        throw "Unexpected worker, task count, computation or output settings at N=$N."
    }
    [ordered]@{
        digits=Get-BatchWindow $s $N
        compute_ms=1000*[double](Get-BatchField $s '^Total Computation Time:\s+([0-9.]+) seconds')
        pi_ms=1000*[double](Get-BatchField $s '^Pi:\s+([0-9.]+) seconds')
        inside_wall_ms=1000*[double](Get-BatchField $s '^Start-to-End Wall Time:\s+([0-9.]+) seconds')
        spot_check_to=[int](Get-BatchField $s '^Spot Check: Good through ([0-9,]+)').Replace(',','')
        program=Get-BatchField $s '^Program:\s+(.+)$'
        profile=Get-BatchField $s '^Tuning Profile:\s+(.+)$'
        worker=$worker; decimal_places=$places; algorithm='Chudnovsky'; mode='ram'
        hex_enabled=$false; digit_files=$false; output_verify=$false
        task_decomposition=$taskSetting; framework=$framework; logical_cpus=$selected
        threading_mode=Get-BatchField $v '^Threading Mode:[ \t]+(.+)$'
    }
}
function Measure-BatchSample([string]$Mode,[int]$N) {
    if($Mode -eq 'batch') {
        $options=@("$N",'--timing')
    }else{
        $options=@('pause:-2','priority:0','PII:-1','status:none','custom','pi',"-dec:$($N+11)",
                   '-hex:0','-od:0','-compress:0','-verify:0','-mode:ram',"-TD:$Tasks")
        if($Tasks -eq 1){$options+='-PF:none'}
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
        $run=[BatchWindowProbe]::Measure($info)
        if($run.ExitCode -ne 0){throw "$Mode exited $($run.ExitCode) $($run.Stderr) $($run.Stdout)"}
        if($run.Affinity -ne $masks[0] -or $run.SystemMask -ne $masks[1]){
            throw "$Mode did not inherit the comparison CPU mask."
        }
        $files=@(Get-ChildItem -LiteralPath $work -Force)
        if($Mode -eq 'decimal'){
            if($files.Count -ne 1 -or $files[0].Name -notmatch '^Pi - \d{8}-\d{6}.*\.txt$'){
                throw "Expected exactly one validation file and no digit output at N=$N."
            }
            $fields=Get-BatchYDetails $run.Stdout ([IO.File]::ReadAllText($files[0].FullName)) $N $Tasks
        }else{
            $s=$run.Stderr | ConvertFrom-Json -Depth 24
            if($files.Count -or $run.Stdout -cnotmatch '^[0-9]{12}$' -or $s.engine -cne 'batch' -or
               $s.max_bits -gt $s.batch_bits -or $s.small+$s.even+$s.forward+$s.reflected -ne $s.primes -or
               $s.certified -isnot [bool] -or !$s.certified -or $s.N -ne $N -or $s.threads -ne $Tasks -or
               ![double]::IsFinite([double]$s.total) -or $s.total -le 0){
                throw "Unexpected or uncertified $Mode result at N=$N."
            }
            $fields=[ordered]@{digits=$run.Stdout;compute_ms=1000*[double]$s.total;stats=$s}
        }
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
function Get-BatchSummary([object[]]$Samples) {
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

$paths=[ordered]@{batch='./extract_batch.exe';decimal=$YBinary;harness=$PSCommandPath
    main='decimal_extract_batch.cpp';small='decimal_batch_small.hpp';high='decimal_batch_high.hpp'
    low='decimal_batch_low.hpp';gmp='C:/msys64/ucrt64/bin/libgmp-10.dll';gmpxx='C:/msys64/ucrt64/bin/libgmpxx-4.dll'}
$root=(Get-Location).ProviderPath
$masks=[BatchWindowProbe]::Masks()
$report=[ordered]@{
    processor=(Get-CimInstance Win32_Processor)[0].Name.Trim()
    tasks=1;omp_num_threads='1';affinity=$masks[0];priority='Normal';rest_seconds_before_each=$RestSeconds
    protocol='Fresh processes and empty directories. One requested worker each, inherited CPU mask. Two rounds per order, one second rest before each launch. Internal seconds include decimal conversion in Kagari. Launch through exit and peak working set plus commitment recorded separately. No prepared data.'
    files=[ordered]@{};sha256=[ordered]@{};runs=@()
}
foreach($k in @($paths.Keys)){
    $paths[$k]=(Resolve-Path -LiteralPath $paths[$k]).ProviderPath
    $report.files[$k]=[IO.Path]::GetRelativePath($root,$paths[$k])
    $report.sha256[$k]=(Get-FileHash -LiteralPath $paths[$k]).Hash
}
foreach($N in $Offsets){
    $point=[ordered]@{N=$N;digits=$null;trials=@();summary=[ordered]@{}}
    for($round=1;$round -le 4;$round++){
        $order=if($round -in 1,4){@('batch','decimal')}else{@('decimal','batch')}
        $trial=[ordered]@{round=$round;order=$order}
        foreach($key in $order){
            $v=Measure-BatchSample $key $N
            if(!$point.digits){$point.digits=$v.digits}
            if($point.digits -cne $v.digits){throw "Digit mismatch at $N"}
            $trial[$key]=$v
            Write-Host "$N $round $key $($v.digits) $($v.compute_ms) ms $($v.peak_MiB) MiB"
        }
        $point.trials+=[pscustomobject]$trial
    }
    foreach($key in 'batch','decimal'){$point.summary[$key]=Get-BatchSummary $point.trials.$key}
    $report.runs+=[pscustomobject]$point
}
foreach($key in $paths.Keys){
    if((Get-FileHash -LiteralPath $paths[$key]).Hash -ne $report.sha256[$key]){throw "File changed: $key"}
}
$report|ConvertTo-Json -Depth 22|Set-Content -LiteralPath $OutputPath -Encoding utf8NoBOM
