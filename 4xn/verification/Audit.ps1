[CmdletBinding()]
param()
$ErrorActionPreference = 'Stop'
$oldPath = $env:PYTHONPATH
$oldEnc = $env:PYTHONUTF8
function Invoke-NashAudit {
    param([string]$Name, [string[]]$Parameters)
    & $Name @Parameters
    if ($LASTEXITCODE -ne 0) { throw "$Name failed ($LASTEXITCODE)" }
}
Push-Location -LiteralPath $PSScriptRoot
try {
    $env:PYTHONUTF8 = '1'
    $env:PYTHONPATH = "$PSScriptRoot\tmp\lib;$PSScriptRoot\tmp\deps;$oldPath"
    if ((Get-FileHash data/ten.txt).Hash -ne 'E8134E887707012D55B99FBC17CC638071C82F112A951BAB4C4C0FBF4391BA3C') {throw 'Ten-label table changed'}
    if ((Get-FileHash data/eleven.txt).Hash -ne 'AA25EE4DBD075710F1435DF4DDCA710AE0C3186A8F38B89D10A6EAC98C69C768') {throw 'Eleven-label table changed'}
    Invoke-NashAudit py @('-c','import sys,pysat;assert __debug__;print(sys.version,pysat.__version__)')
    Invoke-NashAudit 'tmp/cc/ziglang/zig.exe' @('cc','-O3','-UNDEBUG','-o','tmp/alt_shell.exe','code/alt_shell.c')
    Invoke-NashAudit py @('code/alt_audit.py')
    Invoke-NashAudit py @('code/alt_signs.py')
    Invoke-NashAudit py @('code/check.py')
    Write-Output 'PASS. The alternate shelling, two-color test and Boolean sign test matched the primary records. Shared catalogues and final certificates remain external inputs.'
} finally {
    $env:PYTHONPATH = $oldPath
    $env:PYTHONUTF8 = $oldEnc
    Pop-Location
}
