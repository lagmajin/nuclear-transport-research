$ErrorActionPreference='Stop'
$lower=Import-Csv "$PSScriptRoot/results/lower.csv"
$upper=Import-Csv "$PSScriptRoot/../214-window-resolution/results/resolution.csv"
$mc=Import-Csv "$PSScriptRoot/../215-window-replicates/results/summary.csv"
if ($lower.Count -ne 90 -or $upper.Count -ne 90) {throw 'missing grid rows'}
$out=for ($i=0; $i -lt 90; ++$i) {
    $l=$lower[$i]
    $u=$upper[$i]
    foreach ($key in 'b','ref','bins','depth','split') {
        if ($l.$key -ne $u.$key) {throw "key mismatch $key at $i"}
    }
    $lo=[double]$l.lower
    $hi=[double]$u.bound
    if (!($lo -ge 0 -and $lo -le $hi)) {throw "invalid bounds at $i"}
    $avg=@($mc | Where-Object { [double]$_.b -eq [double]$l.b -and $_.ref -eq $l.ref })
    if ($avg.Count -ne 1) {throw "missing MC at $i"}
    $v=[double]$avg[0].avgVar
    [pscustomobject]@{b=$l.b;ref=$l.ref;bins=$l.bins;depth=$l.depth;lower=$l.lower;upper=$u.bound
        widthPctUpper=100*(1-$lo/$hi);average=$v;inside=($v -ge $lo -and $v -le $hi)}
}
$out | Export-Csv "$PSScriptRoot/results/bracket.csv" -NoTypeInformation -Encoding ascii
$out | Where-Object { $_.bins -eq 256 -and $_.depth -eq 96 } | Format-Table
