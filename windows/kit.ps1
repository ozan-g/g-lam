# g-lam Windows campaign (windows/README.md). Started by RUN_ME.bat (double-click). Everything lives in C:\glam_bench;
# nothing is installed and no setting is changed. Delete C:\glam_bench afterwards to remove it all.
#
# What it does: checks the PC, downloads a portable GCC 16.2 + Clang (LLVM 23) toolchain and the
# other Lambert solvers from their official sources (exact versions, SHA-256 checked), builds
# everything with both compilers, runs g-lam's test suites, times every solver on one fixed core,
# checks accuracy on the stress sets and mission scenarios (using all cores), and puts the results
# in ONE zip on the Desktop. The 2.6 M constructed problems and the derivative references are not in
# git: the GitHub workflow .github/workflows/windows-accuracy.yml puts data\val in place, and with
# data\val present this script checks them as well.
# If the PC restarts or the window is closed, double-click RUN_ME.bat again: it continues.
#
# Options (for testing the kit itself): -Quick (small sets, minutes), -NonInteractive (no prompts).
# The environment variables GLAM_KIT_QUICK=1 and GLAM_KIT_NONINTERACTIVE=1 do the same.
# GLAM_KIT_STEPS=build,acc,sens runs only the named steps (the GitHub accuracy workflow).
param([switch]$Quick, [switch]$NonInteractive)
$ErrorActionPreference = "Stop"
if ($env:GLAM_KIT_QUICK -eq "1") { $Quick = $true }
if ($env:GLAM_KIT_NONINTERACTIVE -eq "1") { $NonInteractive = $true }
[Net.ServicePointManager]::SecurityProtocol = [Net.SecurityProtocolType]::Tls12

$W = "C:\glam_bench"
$WU = "C:/glam_bench"
$Kit = Split-Path -Parent $PSScriptRoot
$Version = "dev"
if (Test-Path "$Kit\KIT_VERSION") { $Version = (Get-Content "$Kit\KIT_VERSION" -TotalCount 1).Trim() }
$Out = "$W\out"; $State = "$W\state"; $Logs = "$Out\logs"
New-Item -ItemType Directory -Force -Path $W, "$W\dl", "$W\baselines", $Out, $State, $Logs | Out-Null

# ---------------------------------------------------------------- console helpers
function Say($text, $color = "Gray") { Write-Host $text -ForegroundColor $color }
function Big($text, $color = "Cyan") { Write-Host ""; Write-Host ("=" * 72) -ForegroundColor $color; Write-Host "  $text" -ForegroundColor $color; Write-Host ("=" * 72) -ForegroundColor $color }
function Ask($question) {
    if ($NonInteractive) { return "" }
    return Read-Host $question
}
function Event($text) { Add-Content -Path "$Out\events.log" -Value "$(Get-Date -Format s) $text" }
function Fmt($minutes) {
    $m = [math]::Max(1, [math]::Round($minutes))
    if ($m -lt 60) { return "$m min" }
    return ("{0} h {1:D2} min" -f [math]::Floor($m / 60), [int]($m % 60))
}

# Clicking inside a console window ("QuickEdit") freezes it until a key is pressed. Turn that off
# for this window only (it is not a system setting and ends when the window closes).
try {
    Add-Type -Namespace GLamKit -Name Con -MemberDefinition @'
[DllImport("kernel32.dll")] public static extern IntPtr GetStdHandle(int h);
[DllImport("kernel32.dll")] public static extern bool GetConsoleMode(IntPtr h, out uint m);
[DllImport("kernel32.dll")] public static extern bool SetConsoleMode(IntPtr h, uint m);
[DllImport("kernel32.dll")] public static extern uint SetThreadExecutionState(uint f);
'@
    $h = [GLamKit.Con]::GetStdHandle(-10); $m = 0
    if ([GLamKit.Con]::GetConsoleMode($h, [ref]$m)) { [GLamKit.Con]::SetConsoleMode($h, (($m -band (-bnot 0x40)) -bor 0x80)) | Out-Null }
} catch { }
function KeepAwake($on) {
    try { if ($on) { [GLamKit.Con]::SetThreadExecutionState(0x80000001) | Out-Null } else { [GLamKit.Con]::SetThreadExecutionState(0x80000000) | Out-Null } } catch { }
}

# ---------------------------------------------------------------- results package (also on errors)
function Package($reason) {
    $stamp = Get-Date -Format "yyyyMMdd-HHmm"
    $desk = [Environment]::GetFolderPath("Desktop")
    if (-not $desk -or -not (Test-Path $desk)) { $desk = $W }
    $name = "g-lam-results-$($env:COMPUTERNAME)-$stamp.zip"
    $zip = Join-Path $desk $name
    Set-Content -Path "$Out\finished.txt" -Value "$reason`r`nkit $Version, $(Get-Date -Format s)"
    if (Test-Path $zip) { Remove-Item $zip -Force }
    # entries named with "/" by hand: Windows PowerShell 5.1 (Compress-Archive, and .NET Framework's
    # CreateFromDirectory) writes "\", which other systems' unzip tools treat as part of the file name
    Add-Type -AssemblyName System.IO.Compression, System.IO.Compression.FileSystem
    $arc = [IO.Compression.ZipFile]::Open($zip, [IO.Compression.ZipArchiveMode]::Create)
    try {
        $base = (Resolve-Path $Out).Path.TrimEnd('\') + '\'
        foreach ($f in Get-ChildItem -Path $Out -Recurse -File) {
            $rel = $f.FullName.Substring($base.Length) -replace '\\', '/'
            [void][IO.Compression.ZipFileExtensions]::CreateEntryFromFile($arc, $f.FullName, $rel, [IO.Compression.CompressionLevel]::Optimal)
        }
    } finally { $arc.Dispose() }
    if ($env:GLAM_KIT_RESULT_DIR) { Copy-Item $zip $env:GLAM_KIT_RESULT_DIR }
    return $zip
}
function Fail($text) {
    KeepAwake $false
    Event "FATAL $text"
    try { Stop-Transcript | Out-Null } catch { }   # the transcript file must be closed before zipping
    $zip = $null
    try { $zip = Package "STOPPED: $text" } catch { }
    Big "The test run stopped: $text" "Red"
    if ($zip) {
        Say "  Diagnostics (what is needed to find the cause) are in:" "Yellow"
        Say "    $zip" "Yellow"
        if (-not $NonInteractive) { Start-Process explorer.exe "/select,`"$zip`"" }
    }
    exit 1
}

trap { Fail ("unexpected error: " + $_.Exception.Message + " (line " + $_.InvocationInfo.ScriptLineNumber + ")") }

# ---------------------------------------------------------------- welcome and checks
Clear-Host
Big "g-lam test run   (kit $Version)"
$cpu = Get-CimInstance Win32_Processor | Select-Object -First 1
$threads = [Environment]::ProcessorCount
$cores = [int]$cpu.NumberOfCores
$HasVal = Test-Path "$Kit\data\val\zero.bin"   # the 2.6 M problems (GitHub accuracy runs only)
$estH = $(if ($HasVal) { 3.5 } else { 3.0 }) * [math]::Max(1.0, [math]::Sqrt(16.0 / [math]::Max(1, $cores)))
if ($Quick) { $estH = 0.5 }
Say "  Computer: $($cpu.Name.Trim()), $cores cores / $threads threads"
Say "  This takes about $(Fmt ($estH * 60)) (an estimate). Start it in the evening and let it run overnight."
Say "  Please do not use the PC while it runs: other programs would disturb the timings."
Say "  You can switch the screen off. The PC is kept awake until the run has finished."
Say ""

Say "Checking the PC..." "White"
if (-not [Environment]::Is64BitOperatingSystem) { Fail "this needs 64-bit Windows" }
$free = (Get-PSDrive C).Free / 1GB
Say ("  free space on C: {0:N0} GB" -f $free)
if ($free -lt 10) { Fail ("not enough free space on drive C: (needs 10 GB, has {0:N1} GB)" -f $free) }
$bat = Get-CimInstance Win32_Battery -ErrorAction SilentlyContinue
if ($bat) {
    while ((Get-CimInstance Win32_Battery | Select-Object -First 1).BatteryStatus -ne 2) {
        Say "  This is a laptop running on battery. Please plug in the charger." "Yellow"
        if ($NonInteractive) { break }
        Start-Sleep 10
    }
    Say "  power: on the charger"
}
try { Invoke-WebRequest -Uri "https://github.com" -Method Head -UseBasicParsing -TimeoutSec 20 | Out-Null; Say "  internet: OK" }
catch { Fail "no internet connection (the kit downloads about 450 MB once)" }

# integrity of the kit's own files (a broken download or extraction)
if (Test-Path "$Kit\MANIFEST.sha256") {
    Say "  checking the kit's files (about a minute)..."
    $bad = 0
    foreach ($line in Get-Content "$Kit\MANIFEST.sha256") {
        if ($line -notmatch '^([0-9a-f]{64})  (.+)$') { continue }
        $f = Join-Path $Kit ($Matches[2] -replace '/', '\')
        if (-not (Test-Path $f) -or (Get-FileHash -Algorithm SHA256 $f).Hash.ToLower() -ne $Matches[1]) { $bad++; Event "manifest mismatch: $($Matches[2])" }
    }
    if ($bad -gt 0) { Fail "$bad file(s) of the kit are damaged. Please download the zip again and extract it again" }
    Say "  kit files: OK"
}

# resume a previous run of the same kit?
$prev = ""
if (Test-Path "$State\version.txt") { $prev = (Get-Content "$State\version.txt" -TotalCount 1).Trim() }
$doneSteps = @(Get-ChildItem "$State\*.done" -ErrorAction SilentlyContinue)
if ($prev -eq "$Version|$Quick" -and $doneSteps.Count -gt 0) {
    $a = Ask "  A previous run stopped after $($doneSteps.Count) step(s). Continue it? [Y/n]"
    if ($a -match '^[nN]') { Remove-Item "$State\*" -Force; Remove-Item "$Out\*" -Recurse -Force; New-Item -ItemType Directory -Force -Path $Logs | Out-Null }
} else {
    Remove-Item "$State\*" -Force -ErrorAction SilentlyContinue
    Remove-Item "$Out\*" -Recurse -Force -ErrorAction SilentlyContinue
    New-Item -ItemType Directory -Force -Path $Logs | Out-Null
}
Set-Content "$State\version.txt" "$Version|$Quick"

function CpuLoad() {  # percent over about 5 seconds, all cores (locale-independent)
    $s = 0; for ($i = 0; $i -lt 5; $i++) { $s += (Get-CimInstance Win32_Processor | Measure-Object -Property LoadPercentage -Average).Average; Start-Sleep 1 }
    return $s / 5
}
$load = CpuLoad
Say ("  processor busy: {0:N0}%" -f $load)
if ($load -gt 20 -and -not $NonInteractive) {
    Say "  Something else is using the processor. Please close other programs (games, browsers, downloads)." "Yellow"
    try {
        Get-CimInstance Win32_PerfFormattedData_PerfProc_Process | Where-Object { $_.Name -ne "_Total" -and $_.Name -ne "Idle" } |
            Sort-Object PercentProcessorTime -Descending | Select-Object -First 5 | ForEach-Object { Say ("     {0,-30} {1,4}%" -f $_.Name, $_.PercentProcessorTime) "Yellow" }
    } catch { }
    Ask "  Press Enter when done" | Out-Null
}
if (-not $NonInteractive) { Ask "Ready. Press Enter to start (or close this window to cancel)" | Out-Null }
KeepAwake $true
Start-Transcript -Path "$Logs\console.txt" -Append | Out-Null
$t0 = Get-Date
Event "start kit=$Version quick=$Quick"

# ---------------------------------------------------------------- system information
$os = Get-CimInstance Win32_OperatingSystem
$cs = Get-CimInstance Win32_ComputerSystem
$vbs = "unknown"
try { $vbs = (Get-CimInstance -ClassName Win32_DeviceGuard -Namespace root\Microsoft\Windows\DeviceGuard).VirtualizationBasedSecurityStatus } catch { }
$av = "unknown"   # the antivirus can interfere with builds (files locked while scanned) and timings
try { $av = (@(Get-CimInstance -Namespace root\SecurityCenter2 -ClassName AntiVirusProduct -ErrorAction Stop | ForEach-Object { $_.displayName }) -join ", ") } catch { }
$rtp = "unknown"
try { $rtp = (Get-MpComputerStatus -ErrorAction Stop).RealTimeProtectionEnabled } catch { }
$mem = @(Get-CimInstance Win32_PhysicalMemory | ForEach-Object { "$([math]::Round($_.Capacity / 1GB)) GB @ $($_.ConfiguredClockSpeed) MT/s" }) -join ", "
@(
    "kit: $Version   quick: $Quick   started: $(Get-Date -Format s)",
    "CPU: $($cpu.Name.Trim())   cores: $cores   threads: $threads   max clock: $($cpu.MaxClockSpeed) MHz   L2: $($cpu.L2CacheSize) KB   L3: $($cpu.L3CacheSize) KB",
    "RAM: $([math]::Round($cs.TotalPhysicalMemory / 1GB)) GB ($mem)",
    "board: $($cs.Manufacturer) $($cs.Model)",
    "OS: $($os.Caption) $($os.Version) build $($os.BuildNumber)",
    "power plan: $((powercfg /getactivescheme) -join ' ')",
    "virtualization-based security status (0 off, 2 running): $vbs",
    "antivirus: $av   Defender real-time protection: $rtp",
    $(if ($threads -ge 4) { "timing steps are pinned to logical processor 2 (affinity mask 0x4)" } else { "timing steps are not pinned (fewer than 4 logical processors)" })
) | Set-Content -Encoding utf8 "$Out\sysinfo.txt"

# ---------------------------------------------------------------- downloads (exact versions, SHA-256 checked)
function Get-Checked($url, $dest, $sha) {
    for ($try = 1; $try -le 4; $try++) {
        if (Test-Path $dest) {
            if ((Get-FileHash -Algorithm SHA256 $dest).Hash.ToLower() -eq $sha) { return }
            Remove-Item $dest -Force
        }
        Say "    downloading $(Split-Path -Leaf $dest) (try $try)"
        try {
            $pp = $ProgressPreference; $ProgressPreference = "SilentlyContinue"
            Invoke-WebRequest -Uri $url -OutFile "$dest.part" -UseBasicParsing -TimeoutSec 600
            $ProgressPreference = $pp
            Move-Item "$dest.part" $dest -Force
        } catch { $ProgressPreference = $pp; Event "download failed ($try): $url $($_.Exception.Message)"; Start-Sleep (15 * $try) }
    }
    if (-not (Test-Path $dest) -or (Get-FileHash -Algorithm SHA256 $dest).Hash.ToLower() -ne $sha) { Fail "could not download $url (or its checksum is wrong)" }
}
function Test-Unpacked($zip, $dest) {  # every file of the zip there, at its full size; returns the wrong ones
    Add-Type -AssemblyName System.IO.Compression.FileSystem
    $bad = New-Object System.Collections.ArrayList
    $z = [IO.Compression.ZipFile]::OpenRead($zip)
    try {
        foreach ($e in $z.Entries) {
            if ($e.FullName.EndsWith("/")) { continue }
            $p = Join-Path $dest ($e.FullName -replace "/", "\")
            if (-not (Test-Path -LiteralPath $p)) { [void]$bad.Add("$($e.FullName) is missing"); continue }
            $len = (Get-Item -LiteralPath $p).Length
            if ($len -ne $e.Length) { [void]$bad.Add("$($e.FullName) has $len bytes instead of $($e.Length)") }
        }
    } finally { $z.Dispose() }
    return ,$bad
}
function Unpack($zip, $dest) {
    $name = Split-Path -Leaf $zip
    if (-not (Test-Path "$dest\.unpacked")) {
        if (Test-Path $dest) { Remove-Item $dest -Recurse -Force }
        New-Item -ItemType Directory -Force -Path $dest | Out-Null
        $tar = "$env:SystemRoot\System32\tar.exe"   # built into Windows 10 (1803) and later; much faster
        $ok = $false
        if (Test-Path $tar) { & $tar -xf $zip -C $dest; $ok = ($LASTEXITCODE -eq 0) }
        if (-not $ok) { Expand-Archive -Path $zip -DestinationPath $dest -Force }
    }
    # checked every run, also for folders unpacked by an earlier kit (one Windows PC built from
    # source files that did not match the zip)
    $bad = Test-Unpacked $zip $dest
    if ($bad.Count -gt 0) {
        Event "UNPACK $name`: $($bad.Count) files differ from the zip (first: $($bad[0])); unpacking it again"
        Say "    $name`: $($bad.Count) unpacked files differ from the zip; unpacking it again" "Yellow"
        Remove-Item $dest -Recurse -Force
        New-Item -ItemType Directory -Force -Path $dest | Out-Null
        Expand-Archive -Path $zip -DestinationPath $dest -Force
        $bad = Test-Unpacked $zip $dest
        if ($bad.Count -gt 0) { Fail "unpacking $name gives files that differ from the zip (first: $($bad[0]))" }
        Event "UNPACK $name`: unpacked again, all files now match the zip"
    }
    Set-Content "$dest\.unpacked" "ok"
}
$dl = @(
    @("https://github.com/skeeto/w64devkit/releases/download/v2.11.0/w64devkit-x64-2.11.0.7z.exe", "w64devkit-x64-2.11.0.7z.exe", "54c2bb9962e8a30c8270e34c5efc3d5fee579f53087fa7d435b95fbba2af7b2b", ""),
    @("https://github.com/mstorsjo/llvm-mingw/releases/download/20261104/llvm-mingw-20261104-msvcrt-x86_64.zip", "llvm-mingw-20261104-msvcrt-x86_64.zip", "6f9c316699759f088de26f5ca0e1df35c1d4e8ee3600f31229821c5717fd0d2b", ""),
    @("https://codeload.github.com/jacobwilliams/Fortran-Astrodynamics-Toolkit/zip/a6da9b0d2f340fd17c45e3c2497152872c84f3a4", "fat-a6da9b0.zip", "2159c8c2f48aa20ec3c261e93c12abade73c217bb7c85ddc45b1c0941e3842e3", "fat"),
    @("https://zenodo.org/api/records/5196639/files/ivLamV2p41_738416p65617.zip/content", "ivLamV2p41_738416p65617.zip", "7deeb8611f109563a9c43a32c581c62ba35a596936556d219534a9334ff9b703", "ivlam2"),
    @("https://zenodo.org/api/records/3479924/files/ivLamV1p06_737712p63970.zip/content", "ivLamV1p06_737712p63970.zip", "0b416191b377236e616bb761fdd9bd944fa16df5efb0e971d8422da896e0de73", "ivlam1"),
    @("https://zenodo.org/api/records/3479924/files/ivLam_ceoffs_hiRes_0revOnly.zip/content", "ivLam_ceoffs_hiRes_0revOnly.zip", "5997d4464cb4107e7cb03a2cb9fdf441ff1c82083b570f23f44ee968f5f4db5c", "ivlam1_coeffs"),
    @("https://codeload.github.com/Ossama-Abdelkhalik-Lab/EXCALI/zip/6e519442c420436f418f0f85a061656bbc494c15", "EXCALI-6e51944.zip", "1a6b94afabde7d2ac92cbae36cc9bae0cec4bc39d8f5ed8bef97e9ec9caaae7a", "excali"),
    @("https://codeload.github.com/Ossama-Abdelkhalik-Lab/ConfluentContour/zip/8b0194aea4e4cb534c46a1d0b83fac86c124201a", "ConfluentContour-8b0194a.zip", "3850f15a6638e3f4a6f971559bcb3d421622b5da6fb3a1dd26f02d41699eeb82", "ccs"),
    @("https://codeload.github.com/Ossama-Abdelkhalik-Lab/Exact-Solution-Comparison/zip/1827e073104b3fb1625595e61daa294434a997c9", "Exact-Solution-Comparison-1827e07.zip", "b173e9b9572fa89eacc3ff79c1bb99b84ce4c10b100c3bb56b9d813a14b21fdd", "esc")
)
if (-not (Test-Path "$State\downloads.done")) {
    Big "Step 0: downloading the tools and the other solvers (about 450 MB, once)"
    foreach ($d in $dl) {
        Get-Checked $d[0] "$W\dl\$($d[1])" $d[2]
        if ($d[3]) { Unpack "$W\dl\$($d[1])" "$W\baselines\$($d[3])" }
    }
    if (-not (Test-Path "$W\w64devkit\bin\gfortran.exe")) {
        Say "    unpacking the GCC kit"
        $p = Start-Process -FilePath "$W\dl\w64devkit-x64-2.11.0.7z.exe" -ArgumentList "-y", "-o$W" -Wait -PassThru -WindowStyle Hidden
        if (-not (Test-Path "$W\w64devkit\bin\gfortran.exe")) { Fail "unpacking the GCC kit failed" }
    }
    if (-not (Test-Path "$W\llvm-mingw\bin\clang++.exe")) {
        Say "    unpacking the Clang kit"
        Unpack "$W\dl\llvm-mingw-20261104-msvcrt-x86_64.zip" "$W\llvm_tmp"
        if (Test-Path "$W\llvm-mingw") { Remove-Item "$W\llvm-mingw" -Recurse -Force }
        Move-Item (Get-ChildItem "$W\llvm_tmp" -Directory | Select-Object -First 1).FullName "$W\llvm-mingw"
        Remove-Item "$W\llvm_tmp" -Recurse -Force
        if (-not (Test-Path "$W\llvm-mingw\bin\clang++.exe")) { Fail "unpacking the Clang kit failed" }
    }
    Say "    copying g-lam and its test data to $W\repo"
    robocopy $Kit "$W\repo" /MIR /XD .git /NFL /NDL /NJH /NJS /NP /R:2 /W:2 | Out-Null
    if ($LASTEXITCODE -ge 8) { Fail "copying the kit to $W\repo failed (robocopy code $LASTEXITCODE)" }
    New-Item -ItemType File -Force "$State\downloads.done" | Out-Null
    Event "downloads done"
}

# ---------------------------------------------------------------- the steps
# name, title, limit (minutes), estimate (minutes on a 16-core 9950X3D), pinned to one core, scales with cores
$steps = @(
    @("build",             "Building every solver with GCC and with Clang",           90,  15, $false, $false),
    @("unittest",          "Running g-lam's own test suites (GCC and Clang)",          45,   6, $false, $false),
    @("time_same_gcc",     "Timing all solvers on one core (GCC build)",              300,  60, $true,  $false),
    @("time_same_clang",   "Timing all solvers on one core (Clang build)",            300,  60, $true,  $false),
    @("time_survey_gcc",   "Timing the newer solvers, EXCALI among them (GCC)",        90,   7, $true,  $false),
    @("time_survey_clang", "Timing the newer solvers, EXCALI among them (Clang)",      90,   7, $true,  $false),
    @("abl_gcc",           "Measuring what each part of g-lam contributes (GCC)",     150,  15, $true,  $false),
    @("abl_clang",         "Measuring what each part of g-lam contributes (Clang)",   150,  15, $true,  $false),
    @("extra_gcc",         "Timing derivatives and multi-core throughput (GCC)",       45,   4, $true,  $false),
    @("extra_clang",       "Timing derivatives and multi-core throughput (Clang)",     45,   4, $true,  $false),
    @("acc",               "Checking accuracy on 2.6 million problems (all cores)",   480,  30, $false, $true),
    @("sens",              "Checking derivatives against 60-digit references",         45,   3, $false, $false)
)
if (-not $HasVal) {   # no data\val: no 2.6 M problems, no derivative references
    foreach ($s in $steps) { if ($s[0] -eq "acc") { $s[1] = "Checking accuracy on the stress sets and mission scenarios (all cores)"; $s[2] = 120; $s[3] = 3 } }
}
$kept = New-Object System.Collections.ArrayList
foreach ($s in $steps) {
    if ($s[0] -eq "sens" -and -not $HasVal) { continue }
    if ($env:GLAM_KIT_STEPS -and -not (($env:GLAM_KIT_STEPS -split ',') -contains $s[0])) { continue }
    [void]$kept.Add($s)
}
$steps = $kept
if ($Quick) { foreach ($s in $steps) { $s[3] = [math]::Max(1, [math]::Round($s[3] / 12)) } }
function Est($s) { if ($s[5]) { return $s[3] * 16.0 / [math]::Max(1, $cores) } return $s[3] * [math]::Sqrt(16.0 / [math]::Max(1, $cores)) }
$ratios = New-Object System.Collections.ArrayList
function Remaining($fromIndex, $partial) {
    $f = 1.0
    if ($ratios.Count -gt 0) { $sorted = $ratios | Sort-Object; $f = [math]::Min(4, [math]::Max(0.3, $sorted[[int]($sorted.Count / 2)])) }
    $r = 0.0
    for ($k = $fromIndex; $k -lt $steps.Count; $k++) { if (-not (Test-Path "$State\$($steps[$k][0]).done")) { $r += (Est $steps[$k]) * $f } }
    return [math]::Max(0, $r - $partial)
}

$env:PATH = "$W\w64devkit\bin;$env:PATH"
$env:GLAM_W = $WU
if ($Quick) { $env:GLAM_QUICK = "1" } else { $env:GLAM_QUICK = "0" }
$sh = "$W\w64devkit\bin\sh.exe"
$me = [Diagnostics.Process]::GetCurrentProcess()
$fullMask = $me.ProcessorAffinity
$failed = @()

for ($i = 0; $i -lt $steps.Count; $i++) {
    $s = $steps[$i]; $name = $s[0]
    if (Test-Path "$State\$name.done") { continue }
    $n = $i + 1
    Big "Step $n of $($steps.Count): $($s[1])"
    Say "  started $(Get-Date -Format HH:mm); about $(Fmt (Remaining $i 0)) left in total (estimate)"
    if ($s[4]) {  # timing: wait (at most 10 min) for the PC to be quiet, then pin to one core
        for ($q = 0; $q -lt 20; $q++) { $l = CpuLoad; if ($l -lt 12) { break }; if ($q -eq 0) { Say ("  waiting for the PC to be quiet (busy {0:N0}%)..." -f $l) "Yellow" }; Start-Sleep 25 }
        if ($q -ge 20) { Event "BUSY before $name (load $l%), continuing" }
        if ($threads -ge 4) { $me.ProcessorAffinity = [IntPtr]4 }
    }
    $log = "$Logs\$name.txt"; $err = "$Logs\$name.err.txt"
    $p = Start-Process -FilePath $sh -ArgumentList "$WU/repo/windows/bench.sh", $name -NoNewWindow -PassThru -RedirectStandardOutput $log -RedirectStandardError $err
    $null = $p.Handle   # needed to read ExitCode later (Windows PowerShell)
    $me.ProcessorAffinity = $fullMask
    $start = Get-Date; $limit = $s[2]; $timedOut = $false
    while (-not $p.HasExited) {
        Start-Sleep 5
        $el = ((Get-Date) - $start).TotalMinutes
        $last = ""
        try { $last = (Get-Content $log -Tail 1 -ErrorAction SilentlyContinue) } catch { }
        if ($last -and $last.Length -gt 60) { $last = $last.Substring(0, 60) }
        $left = Remaining $i ([math]::Min($el, (Est $s)))
        $sofar = ((Get-Date) - $t0).TotalMinutes
        $pct = [math]::Min(99, [int](100 * $sofar / [math]::Max(1, $sofar + $left)))
        Write-Progress -Activity "g-lam test run: step $n of $($steps.Count), about $(Fmt $left) left" -Status "$($s[1])   ($(Fmt $el) in this step)" -CurrentOperation $last -PercentComplete $pct
        if ($el -gt $limit) {
            $timedOut = $true
            & taskkill.exe /PID $p.Id /T /F | Out-Null
            break
        }
    }
    Write-Progress -Activity "g-lam test run" -Completed
    $el = ((Get-Date) - $start).TotalMinutes
    if ($timedOut) {
        Event "TIMEOUT step $name after $limit min"
        Say "  step $n stopped at its time limit ($limit min); going on with the next one" "Yellow"
        $failed += $name; New-Item -ItemType File -Force "$State\$name.done" | Out-Null
        continue
    }
    $p.WaitForExit()
    $code = $p.ExitCode
    if ($name -eq "build" -and ($code -ne 0 -or -not (Select-String -Path $log -Pattern "BUILD OK" -Quiet))) {
        Get-Content $err -Tail 30 -ErrorAction SilentlyContinue | ForEach-Object { Say "    $_" "DarkYellow" }
        Fail "building the solvers failed (details in logs\build.err.txt)"
    }
    if ($code -ne 0) { Event "step $name exit code $code"; $failed += $name; Say "  step $n ended with an error (code $code); going on" "Yellow" }
    else { Say ("  done in {0}" -f (Fmt $el)) "Green" }
    if ((Est $s) -gt 0) { [void]$ratios.Add($el / (Est $s)) }
    New-Item -ItemType File -Force "$State\$name.done" | Out-Null
    Event "step $name done in $([math]::Round($el, 1)) min (code $code)"
}

# ---------------------------------------------------------------- summary and the one file to send back
KeepAwake $false
$total = ((Get-Date) - $t0).TotalMinutes
$sum = @("g-lam test run finished $(Get-Date -Format s), kit $Version, $(Fmt $total) (this session)")
foreach ($c in "gcc", "clang") {
    $u = "$Out\unittest_$c.txt"
    if (Test-Path $u) { $sum += "unit tests ($c): " + ((Select-String -Path $u -Pattern "tests passed" | Select-Object -Last 1).Line) } else { $sum += "unit tests ($c): no result" }
}
if ($failed.Count -gt 0) { $sum += "steps with problems: $($failed -join ', ')" } else { $sum += "all steps completed" }
if (Test-Path "$Out\events.log") { $sum += @(Select-String -Path "$Out\events.log" -Pattern "TIMEOUT|BUSY|RETRY|UNPACK" | ForEach-Object { $_.Line }) }
$sum | Set-Content -Encoding utf8 "$Out\summary.txt"
try { Stop-Transcript | Out-Null } catch { }
$zip = Package "FINISHED"
Big "All done." "Green"
$sum | ForEach-Object { Say "  $_" }
Say ""
Say "  All results are in this file:" "Green"
Say "    $zip" "Green"
Say ""
Say "  Afterwards you can delete the folder C:\glam_bench and the kit folder to free the space."
if (-not $NonInteractive) { Start-Process explorer.exe "/select,`"$zip`"" }
