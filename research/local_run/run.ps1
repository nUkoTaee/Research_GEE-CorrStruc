[CmdletBinding()]
param(
    [ValidateSet('Help', 'Setup', 'Test', 'Smoke', 'Full', 'Sensitivity')]
    [string]$Action = 'Help',
    [ValidateRange(1, 128)]
    [int]$Workers = 2,
    [string]$SetupPython = ''
)

Set-StrictMode -Version 2.0
$ErrorActionPreference = 'Stop'
$researchRoot = [System.IO.Path]::GetFullPath((Join-Path $PSScriptRoot '..'))
$packageRoot = [System.IO.Path]::GetFullPath((Join-Path $researchRoot '..'))
$environmentRoot = Join-Path $packageRoot '.local-venv'
$pythonPath = Join-Path $environmentRoot 'Scripts\python.exe'
$requirementsPath = Join-Path $PSScriptRoot 'requirements.lock.txt'
$logRoot = Join-Path $researchRoot 'outputs\local_run_logs'

if ($Action -eq 'Help') {
    Write-Host 'Portable GEE study runner (Windows, Python 3.12 x64)'
    Write-Host '  .\research\local_run\run.ps1 -Action Setup'
    Write-Host '  .\research\local_run\run.ps1 -Action Test'
    Write-Host '  .\research\local_run\run.ps1 -Action Smoke -Workers 2'
    Write-Host '  .\research\local_run\run.ps1 -Action Full -Workers 2'
    Write-Host '  .\research\local_run\run.ps1 -Action Sensitivity -Workers 2'
    Write-Host 'Setup alone may download packages; Full and Sensitivity are explicit opt-ins.'
    Write-Host 'See README.zh-CN.md for checkpoints, logs, and the analysis strategy.'
    return
}

function Invoke-LoggedCommand {
    param([string]$Program, [string[]]$CommandArgs, [string]$Label)
    New-Item -ItemType Directory -Path $logRoot -Force | Out-Null
    $runId = [DateTime]::UtcNow.ToString('yyyyMMddTHHmmssfffZ') + '-' + [Guid]::NewGuid().ToString('N')
    $logPrefix = Join-Path $logRoot ($runId + '-' + $Label)
    $consoleLog = $logPrefix + '.console.log'
    $startedAt = [DateTimeOffset]::UtcNow
    [ordered]@{
        action = $Action
        label = $Label
        started_utc = $startedAt.ToString('o')
        program = $Program
        arguments = $CommandArgs
        working_directory = $packageRoot
        workers_requested = $Workers
        console_log = $consoleLog
    } | ConvertTo-Json -Depth 6 | Set-Content -LiteralPath ($logPrefix + '.started.json') -Encoding UTF8

    Write-Host ("Starting {0}; combined stdout/stderr log: {1}" -f $Label, $consoleLog)
    $timer = [Diagnostics.Stopwatch]::StartNew()
    $commandExitCode = $null
    $returned = $false
    $savedPreference = $ErrorActionPreference
    try {
        # Windows PowerShell can wrap native stderr as nonterminating error records.
        # Preserve those records in the combined log; use the native exit code.
        $ErrorActionPreference = 'Continue'
        & $Program @CommandArgs 2>&1 | Tee-Object -FilePath $consoleLog
        $commandExitCode = $LASTEXITCODE
        $returned = $true
    }
    finally {
        $ErrorActionPreference = $savedPreference
        $timer.Stop()
        [ordered]@{
            action = $Action
            label = $Label
            started_utc = $startedAt.ToString('o')
            finished_utc = [DateTimeOffset]::UtcNow.ToString('o')
            wall_seconds = $timer.Elapsed.TotalSeconds
            native_command_returned = $returned
            exit_code = $commandExitCode
        } | ConvertTo-Json -Depth 6 | Set-Content -LiteralPath ($logPrefix + '.finished.json') -Encoding UTF8
        Write-Host ("{0}: elapsed {1:N1} s; exit code {2}" -f $Label, $timer.Elapsed.TotalSeconds, $commandExitCode)
    }
    if (-not $returned -or $commandExitCode -ne 0) {
        throw "Command failed. Inspect $consoleLog before continuing."
    }
}

$versionCode = @'
import platform, struct, sys
assert sys.version_info[:2] == (3, 12), 'Use Python 3.12; do not reuse a checkpoint under another Python version.'
assert struct.calcsize('P') == 8, 'A 64-bit Python installation is required.'
print('Python', platform.python_version(), platform.machine())
'@

$dependencyCode = @'
import importlib.metadata as metadata
import pathlib, platform, struct, sys
assert sys.version_info[:2] == (3, 12), 'Use Python 3.12.'
assert struct.calcsize('P') == 8, 'A 64-bit Python installation is required.'
problems = []
for line in pathlib.Path(sys.argv[1]).read_text(encoding='utf-8').splitlines():
    line = line.strip()
    if not line or line.startswith('#'):
        continue
    package, expected = line.split('==')
    try:
        actual = metadata.version(package)
    except metadata.PackageNotFoundError:
        actual = 'MISSING'
    if actual != expected:
        problems.append(package + ': expected ' + expected + ', found ' + actual)
if problems:
    raise RuntimeError('Locked environment mismatch. Run Setup first: ' + '; '.join(problems))
print('Environment matches all locked package versions; Python ' + platform.python_version())
'@

Push-Location $packageRoot
try {
    if ($Action -eq 'Setup') {
        if (-not (Test-Path -LiteralPath $pythonPath -PathType Leaf)) {
            if ($SetupPython) {
                $launcherPath = (Resolve-Path -LiteralPath $SetupPython).Path
                $launcherPrefix = @()
            }
            else {
                $launcher = Get-Command 'py.exe' -ErrorAction SilentlyContinue
                if ($null -eq $launcher) {
                    throw 'Python launcher not found. Install Python 3.12 x64 or pass -SetupPython C:\path\python.exe.'
                }
                $launcherPath = $launcher.Source
                $launcherPrefix = @('-3.12')
            }
            Invoke-LoggedCommand -Program $launcherPath -CommandArgs ($launcherPrefix + @('-c', $versionCode)) -Label 'python-check'
            Invoke-LoggedCommand -Program $launcherPath -CommandArgs ($launcherPrefix + @('-m', 'venv', $environmentRoot)) -Label 'create-environment'
        }
        Invoke-LoggedCommand -Program $pythonPath -CommandArgs @('-c', $versionCode) -Label 'python-check'
        Invoke-LoggedCommand -Program $pythonPath -CommandArgs @('-m', 'pip', 'install', '--disable-pip-version-check', '--requirement', $requirementsPath) -Label 'install-locked-packages'
        Invoke-LoggedCommand -Program $pythonPath -CommandArgs @('-c', $dependencyCode, $requirementsPath) -Label 'environment-check'
        Write-Host 'Setup complete. Next: -Action Test, then -Action Smoke.'
        return
    }

    if ($SetupPython) {
        throw '-SetupPython is only used with -Action Setup.'
    }
    if (-not (Test-Path -LiteralPath $pythonPath -PathType Leaf)) {
        throw 'Local environment is missing. Run -Action Setup first.'
    }
    $env:OPENBLAS_NUM_THREADS = '1'
    $env:MKL_NUM_THREADS = '1'
    $env:OMP_NUM_THREADS = '1'
    $env:PYTHONDONTWRITEBYTECODE = '1'
    Invoke-LoggedCommand -Program $pythonPath -CommandArgs @('-c', $dependencyCode, $requirementsPath) -Label 'environment-check'

    if ($Action -eq 'Test') {
        Invoke-LoggedCommand -Program $pythonPath -CommandArgs @('-m', 'pytest', '-q', '-rs', '-p', 'no:cacheprovider', (Join-Path $researchRoot 'test_research.py'), (Join-Path $researchRoot 'tools')) -Label 'tests'
        return
    }

    switch ($Action) {
        'Smoke' {
            $profile = 'smoke'
            $solver = 'safeguarded'
            $seed = '20261008'
            $outputDirectory = Join-Path $researchRoot 'outputs\local_smoke_joint_v01'
        }
        'Full' {
            $profile = 'full'
            $solver = 'safeguarded'
            $seed = '20261007'
            $outputDirectory = Join-Path $researchRoot 'outputs\formal_joint_v01'
        }
        'Sensitivity' {
            $profile = 'full'
            $solver = 'two_stage'
            $seed = '20261007'
            $outputDirectory = Join-Path $researchRoot 'outputs\formal_two_stage_v01'
        }
    }
    Write-Host ("Profile={0}; solver={1}; seed={2}; workers={3}" -f $profile, $solver, $seed, $Workers)
    Write-Host ("Output/checkpoints: {0}" -f $outputDirectory)
    $runnerArgs = @((Join-Path $researchRoot 'run_study.py'), '--profile', $profile, '--scenarios', 'all', '--solver', $solver, '--seed', $seed, '--workers', [string]$Workers, '--out', $outputDirectory)
    Invoke-LoggedCommand -Program $pythonPath -CommandArgs $runnerArgs -Label $Action.ToLowerInvariant()
    Write-Host 'Completed. See RESULTS.md and the CSV summaries in the output directory.'
}
finally {
    Pop-Location
}
