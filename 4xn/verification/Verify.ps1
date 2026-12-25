param([switch]$Full,[switch]$RebuildData,[switch]$Relabel,[switch]$Bootstrap)
$ErrorActionPreference='Stop'
Set-Location -LiteralPath $PSScriptRoot
$env:OPENBLAS_NUM_THREADS='1'
$env:PYTHONUTF8='1'
function Invoke-ResearchTool {
    param([String]$Program,[String[]]$Parameters)
    & $Program @Parameters
    if ($LASTEXITCODE -ne 0) {throw "$Program failed with exit code $LASTEXITCODE"}
}
if (!(Test-Path -LiteralPath tmp)) {New-Item -ItemType Directory tmp | Out-Null}
$lean = Join-Path $PSScriptRoot 'tmp/lean-4.12.0-windows/bin/lean.exe'
if ($Bootstrap) {
    if (!(Test-Path -LiteralPath $lean)) {Invoke-ResearchTool py @('code/getlean.py')}
    if ($Full -or $Relabel) {
        if (!(Test-Path -LiteralPath 'tmp/cc/ziglang/zig.exe')) {
            Invoke-ResearchTool py @('-m','pip','install','--target','tmp/cc','ziglang==0.14.1')
        }
    }
}
if (!(Test-Path -LiteralPath $lean)) {$lean='lean'}

if ($RebuildData) {Invoke-ResearchTool py @('code/inputs.py')}
if ((Get-FileHash data/ten.txt).Hash -ne 'E8134E887707012D55B99FBC17CC638071C82F112A951BAB4C4C0FBF4391BA3C') {throw '10-vertex input mismatch (check CRLF on Windows)'}
if ((Get-FileHash data/eleven.txt).Hash -ne 'AA25EE4DBD075710F1435DF4DDCA710AE0C3186A8F38B89D10A6EAC98C69C768') {throw '11-vertex input mismatch (check CRLF on Windows)'}
if ($Full -or $Relabel) {
    foreach ($n in 'screen','orient','rup') {
        Invoke-ResearchTool 'tmp/cc/ziglang/zig.exe' @('cc','-O3','-UNDEBUG','-o',"tmp/$n.exe","code/$n.c")
    }
}
if ($Full) {
    Invoke-ResearchTool py @('code/catalogue.py')
    Invoke-ResearchTool py @('code/launch.py','17')
    Invoke-ResearchTool py @('code/pass2.py','17')
    Invoke-ResearchTool py @('code/stats.py')
    foreach ($item in @('13 52 0','13 52 1','13 52 3','15 74 0')) {
        Invoke-ResearchTool py (@('code/odd_sat.py')+$item.Split(' ')+@('0'))
    }
    Invoke-ResearchTool py @('code/visible.py')
    Invoke-ResearchTool py @('code/extbuild.py')
    foreach ($n in 's13','o13') {
        Invoke-ResearchTool 'tmp/cc/ziglang/zig.exe' @('cc','-O3','-UNDEBUG','-o',"tmp/$n.exe","tmp/$n.c")
    }
    Invoke-ResearchTool py @('code/vispass.py')
    Invoke-ResearchTool py @('code/games.py')
    Invoke-ResearchTool py @('code/relax.py')
    Invoke-ResearchTool py @('code/family.py')
}
if ($Relabel) {Invoke-ResearchTool py @('code/rerun.py')}
& (Join-Path $PSScriptRoot 'lean/VerifyLean.ps1') -LeanPath $lean
Invoke-ResearchTool py @('code/check.py')
Write-Output 'OK. Default scope is the last-stage certificates and conditional Lean lemmas. -Full also reruns the C enumeration and RUP checks.'
