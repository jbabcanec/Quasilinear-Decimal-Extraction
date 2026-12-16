# PowerShell 7 x64, launched at the project root. Use an existing licensed
# portable installation. No download or installation is performed here.
param(
    [string]$Worker='tmp/ycruncher/y-cruncher v0.8.7.9547b/Binaries/19-ZN2 ~ Kagari.exe',
    [string]$Report='validation/y_compare_local.json',
    [ValidateRange(1,15)][int]$Trials=5
)
$ErrorActionPreference='Stop'
function Measure-WindowProcess([string]$Executable,[string[]]$Params) {
    $info=[System.Diagnostics.ProcessStartInfo]::new()
    $info.FileName=(Resolve-Path -LiteralPath $Executable).Path
    $info.WorkingDirectory=$work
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
    if($out.exit -ne 0 -or $out.stdout -match 'Exception Encountered') { throw "Failed $Executable $Params $($out.stderr) $($out.stdout | Select-Object -Last 1)" }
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
function Get-MedianValue([double[]]$Values) {
    $s=@($Values | Sort-Object)
    ($s[($s.Count-1) -shr 1]+$s[$s.Count -shr 1])/2
}
function Read-Field([string]$Text,[string]$Pattern) {
    $m=[regex]::Match($Text,$Pattern,[Text.RegularExpressions.RegexOptions]::Multiline)
    if(!$m.Success) {throw "Missing field $Pattern"}
    return $m.Groups[1].Value.Trim()
}
function Measure-DecimalControl([int]$N,[int]$WriteDigits) {
    $flags=$common+@('custom','pi',"-dec:$($N+11)",'-hex:0',"-od:$WriteDigits",'-compress:0','-verify:0','-mode:ram','-TD:16')
    $r=Measure-WindowProcess $Worker $flags
    $s=$r.stdout.Replace([string][char]13,'')
    $places=(Read-Field $s '^Decimal Digits:\s+([\d,]+)$').Replace(',','')
    if([int]$places -ne $N+11 -or $s -notmatch '(?m)^Algorithm:\s+Chudnovsky') {throw 'wrong decimal job'}
    # Both requested sizes are multiples of 50. The last full line
    # terminates at N and the final unlabelled line holds N+1 ... N+11.
    $part=Read-Field $s '^Last Decimal Digits:\s+Pi\n([0-9, :\t\n]+)'
    $match=[regex]::Match($part,'(\d)\s+:\s+([\d,]+)\s+(\d{10})\s+(\d)\s*$')
    if(!$match.Success -or [int]$match.Groups[2].Value.Replace(',','') -ne $N){throw "wrong final digit marker $part"}
    $digits=$match.Groups[1].Value+$match.Groups[3].Value+$match.Groups[4].Value
    $result=[ordered]@{
        digits=$digits
        pi_ms=1000*[double](Read-Field $s '^Pi:\s+([0-9.]+) seconds')
        compute_ms=1000*[double](Read-Field $s '^Total Computation Time:\s+([0-9.]+) seconds')
        inside_wall_ms=1000*[double](Read-Field $s '^Start-to-End Wall Time:\s+([0-9.]+) seconds')
        process_ms=$r.wall_ms;peak_MiB=$r.peak_MiB;commit_MiB=$r.commit_MiB
        spot_check_to=[int](Read-Field $s '^Spot Check: Good through ([\d,]+)').Replace(',','')
        program=Read-Field $s '^Program:\s+(.+)$'
        profile=Read-Field $s '^Tuning Profile:\s+(.+)$'
    }
    if($WriteDigits) {
        $path=Join-Path $work 'Pi - Dec - Chudnovsky.txt'
        if((Get-Item -LiteralPath $path).Length -ne $N+13) {throw 'unexpected digit-file length'}
        $result.file_bytes=(Get-Item -LiteralPath $path).Length
    }
    [pscustomobject]$result
}
function Measure-HexControl([int]$offset,[bool]$bellard) {
    $flags=$common+@('bbp',"-hex:$offset",'-digits:10','-TD:16')
    if($bellard){$flags+='-algorithm:bellard'}
    $r=Measure-WindowProcess $Worker $flags
    $s=$r.stdout.Replace([string][char]13,'')
    if([int](Read-Field $s '^Hexadecimal Offset:\s+([\d,]+)$').Replace(',','') -ne $offset -or
       [int](Read-Field $s '^Digits to Compute:\s+(\d+)$') -ne 10){throw 'Unexpected BBP job'}
    $hex=Read-Field $s '^Hexadecimal Digits starting from: [^\n]+\n\s*([a-fA-F0-9 ]+)'
    [pscustomobject]@{
        formula=Read-Field $s '^Formula:\s+(.+)$'
        digits=$hex.Replace(' ','').Substring(0,10)
        compute_ms=1000*[double](Read-Field $s '^Total Time:\s+([0-9.]+) seconds')
        process_ms=$r.wall_ms;peak_MiB=$r.peak_MiB;commit_MiB=$r.commit_MiB
    }
}
function Get-Stats($Records) {
    $o=[ordered]@{samples=$Records.Count}
    foreach($key in @('compute_ms','process_ms','peak_MiB','commit_MiB','inside_wall_ms')) {
        if($Records[0].psobject.Properties[$key]) {
            $o["median_$key"]=Get-MedianValue $Records.$key
        }
    }
    $o.max_peak_MiB=($Records.peak_MiB|Measure-Object -Maximum).Maximum
    [pscustomobject]$o
}
$common=@('pause:-2','priority:0','PII:-1','status:none')
$baseline=Get-Content -Raw -LiteralPath validation/hot_2026-12-14.json | ConvertFrom-Json
$d=[ordered]@{
    processor=(Get-CimInstance Win32_Processor).Name.Trim()
    protocol='Fresh processes. Chudnovsky decimal target N+11 with no hex, RAM, 16 tasks, optional output verification disabled. With -od:1 use uncompressed decimal text. No-save and saved output jobs differ only in output flag. BBP requests 10 hex digits at floor((N-1)*log(10)/log(16)), separate units. Peaks are Windows working set high-water and private commit high-water. All times in milliseconds. No cache flush. y-cruncher CPU-selected worker invoked directly. Internal times exclude program launch. The raw-file control is a separate C++ seek on saved text, not y-cruncher viewer timing.'
    common_y_args=$common;sha256=[ordered]@{};runs=@()
}
foreach($path in @($Worker,'extract_hot.exe','extract_fused_flint.exe','decimal_file_window.exe',
  'validation/decimal_file_window.cpp','validation/compare_y_decimal.ps1','validation/hot_2026-12-14.json')) {
    $d.sha256[(Split-Path -Leaf $path)]=(Get-FileHash -LiteralPath $path).Hash
}
$work=[IO.Directory]::CreateTempSubdirectory('pi-window-comparison-').FullName
try {
    foreach($row in $baseline.runs) {
        $N=[int]$row.top
        $table=(Resolve-Path -LiteralPath "tmp/hot/pi-$($N/1000000)m.pir").Path
        if((Get-FileHash -LiteralPath $table).Hash -ne $row.sha256){throw 'unexpected residue file'}
        $offset=[int][math]::Floor(($N-1)*[math]::Log(10,16))
        $target=$row.fresh[0].digits
        $o=[ordered]@{N=$N;digits=$target;hex_offset=$offset;decimal_places=$N+11;trials=@();prepared=@();
             previous_setup_s=$row.builder.wall_ms/1000;previous_setup_peak_MiB=$row.builder.peak_MiB;residue_bytes=$row.file_bytes}
        if($row.fresh[0].N -ne $N){throw 'wrong reference order'}
        $text=Join-Path $work 'Pi - Dec - Chudnovsky.txt'
        for($trial=0;$trial -lt $Trials;++$trial) {
            $case=[ordered]@{trial=$trial+1}
            $order=@('fused','decimal','default_hex','bellard_hex','write')
            if($trial%2){[array]::Reverse($order)}
            foreach($test in $order) {
                if($test -eq 'fused') {
                    $r=Measure-WindowProcess '.\extract_fused_flint.exe' @($N,'--threads=16','--finish-nodes=8','--timing')
                    $stats=ConvertFrom-Json -InputObject $r.stderr
                    if(!$stats.certified -or $stats.N -ne $N){throw 'fused certification failed'}
                    $case.fused=[pscustomobject]@{digits=$r.stdout;compute_ms=1000*$stats.total;
                         process_ms=$r.wall_ms;peak_MiB=$r.peak_MiB;commit_MiB=$r.commit_MiB}
                } elseif($test -eq 'write' -or $test -eq 'decimal') {
                    if($test -eq 'write' -and (Test-Path -LiteralPath $text)) {Remove-Item -LiteralPath $text}
                    $case[$test]=Measure-DecimalControl $N ([int]($test -eq 'write'))
                } else {
                    $case[$test]=Measure-HexControl $offset ($test -eq 'bellard_hex')
                }
            }
            if($case.default_hex.digits -cne $case.bellard_hex.digits) {throw 'hexadecimal crosscheck failed'}
            foreach($key in 'fused','decimal','write') {
                if($case[$key].digits -cne $target) {throw "unexpected digits from $key"}
            }
            $o.trials+=[pscustomobject]$case
        }
        $o.text_bytes=(Get-Item -LiteralPath $text).Length
        foreach($example in $row.fresh) {
            $case=[ordered]@{N=$example.N;digits=$example.digits}
            $order=@('text','hot')
            if($o.prepared.Count%2){[array]::Reverse($order)}
            foreach($test in $order) {
                if($test -eq 'text') {
                    $r=Measure-WindowProcess '.\decimal_file_window.exe' @($text,$example.N)
                    $ms=(ConvertFrom-Json -InputObject $r.stderr).lookup_ms
                } else {
                    $r=Measure-WindowProcess '.\extract_hot.exe' @($table,$example.N,'--timing')
                    $stats=ConvertFrom-Json -InputObject $r.stderr
                    if(!$stats.certified){throw 'missing residue certificate'}
                    $ms=$stats.read_and_compute_ms
                }
                if($r.stdout -cne $example.digits){throw "prepared query mismatch at $($example.N)"}
                $case[$test]=[pscustomobject]@{compute_ms=$ms;process_ms=$r.wall_ms;
                                             peak_MiB=$r.peak_MiB;commit_MiB=$r.commit_MiB}
            }
            $o.prepared+=[pscustomobject]$case
        }
        Remove-Item -LiteralPath $text
        $o.summary=[ordered]@{}
        foreach($test in 'fused','decimal','write','default_hex','bellard_hex'){
            $o.summary[$test]=Get-Stats $o.trials.$test
        }
        foreach($test in 'text','hot') { $o.summary[$test]=Get-Stats $o.prepared.$test }
        Write-Host "Position $N"
        Write-Host ($o.summary | ConvertTo-Json -Depth 4 -Compress)
        $d.runs+=[pscustomobject]$o
        $d|ConvertTo-Json -Depth 9|Set-Content -LiteralPath $Report -Encoding utf8NoBOM
    }
} finally {
    # Only remove disposable program outputs from this run's new directory.
    foreach($item in (Get-ChildItem -LiteralPath $work -File)) {
        if ($item.Name -match '^Pi( - Dec - Chudnovsky|(-BBP)? - \d{8}-\d{6}.*)\.txt$') {
            Remove-Item -LiteralPath $item.FullName
        }
    }
    if(!(Get-ChildItem -LiteralPath $work -Force)) {Remove-Item -LiteralPath $work}
}

