param([string]$Directory = "$PSScriptRoot/results")
$ErrorActionPreference = 'Stop'
$rows = @(Import-Csv (Join-Path $Directory 'comparison.csv') |
    Where-Object { $_.file -match '^results/slot[123]-\d{8}-\d{6}\.csv$' })
if ($rows.Count -ne 12) { throw 'Expected 3 scheduled slots x 4 groups' }
foreach ($slot in 1..3) {
    $files = @($rows | Where-Object { $_.file -like "results/slot$slot-*" } |
        Select-Object -ExpandProperty file -Unique)
    if ($files.Count -ne 1) { throw "Expected exactly one source for slot $slot" }
    $stamp = [IO.Path]::GetFileNameWithoutExtension($files[0]).Substring(6)
    $start = [datetime]::ParseExact($stamp,'yyyyMMdd-HHmmss',[cultureinfo]::InvariantCulture)
    $due = [datetime]::new(2027,1,1,9,7,15).AddMinutes(30*($slot-1))
    if ($start -lt $due -or $start -ge $due.AddMinutes(30)) {
        throw "Outside scheduled window: $stamp for slot $slot"
    }
}
$out = foreach ($b in '0.113','0.237') {
    foreach ($ref in '0','1') {
        $times = foreach ($slot in 1..3) {
            $group = @($rows | Where-Object {
                $_.file -like "results/slot$slot-*" -and $_.b -eq $b -and $_.ref -eq $ref
            })
            if ($group.Count -ne 1 -or $group[0].matched -ne '12') {
                throw "Missing or invalid group: $slot $b $ref"
            }
            [double]$group[0].replay_ms
        }
        $stats = $times | Measure-Object -Average -Minimum -Maximum
        [pscustomobject]@{
            b=$b; ref=$ref; matched=36
            slot1_ms=$times[0]; slot2_ms=$times[1]; slot3_ms=$times[2]
            mean_ms=$stats.Average
            range_ms=($stats.Maximum-$stats.Minimum)
            range_pct=(100*($stats.Maximum-$stats.Minimum)/$stats.Average)
        }
    }
}
$out | Export-Csv (Join-Path $Directory 'scheduled.csv') -NoTypeInformation -Encoding ascii
$out
