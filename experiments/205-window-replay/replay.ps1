param([Parameter(Mandatory)][ValidateSet('1','2','3')][string]$Slot)
$ErrorActionPreference='Stop'
Push-Location $PSScriptRoot
try {
    if (Test-Path "results/slot$Slot-*.csv") { throw "Slot $Slot already recorded" }
    $env:Path="C:\msys64\ucrt64\bin;$env:Path"
    $bin="$env:TEMP\opencode"
    $flags=@('-std=c++17','-O2','-Wall','-Wextra','-Wpedantic','-static')
    & g++.exe @flags ../203-window-blocks/src/main.cpp -o "$bin\exp205run.exe"
    if ($LASTEXITCODE) { throw 'Build failed' }
    & g++.exe @flags src/main.cpp -o "$bin\exp205.exe"
    if ($LASTEXITCODE) { throw 'Verifier build failed' }
    $stamp=Get-Date -Format yyyyMMdd-HHmmss
    cmd /c "`"$bin\exp205run.exe`" > results\slot$Slot-$stamp.csv 2> results\summary-$stamp.csv"
    if ($LASTEXITCODE) { throw 'Replay failed' }
    $files=@(Get-ChildItem results -Filter '*.csv' | Where-Object Name -Match '^(pre|slot[123])-' | Sort-Object Name | ForEach-Object {"results/$($_.Name)"})
    $data=& "$bin\exp205.exe" ../203-window-blocks/results/runs.csv @files
    if ($LASTEXITCODE) { throw 'Comparison failed' }
    $data | Set-Content -Encoding ascii results/comparison.csv
    $data
    if ($Slot -eq '3') { & "$PSScriptRoot/aggregate.ps1" }
} finally {
    Pop-Location
}
