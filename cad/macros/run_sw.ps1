# Runs one macro in its own SolidWorks process and closes that process when the macro logs "done" or "ERROR" (or after the time limit).
param([string]$macro, [int]$limit = 600)
$root = Split-Path $PSScriptRoot; $log = "$root\out\build.txt"; Set-Content $log "" -Encoding ascii
$p = Start-Process "D:\SOLIDWORKS\SLDWORKS.exe" -ArgumentList "/m `"$root\macros\$macro.swb`"" -PassThru
$t = 0
while ($t -lt $limit) { Start-Sleep 3; $t += 3; if (Select-String -Path $log -Pattern ' done$|^ERROR' -Quiet) { Start-Sleep 3; break } }
"$macro finished after $t s"; Get-Content $log
Stop-Process -Id $p.Id -Force
