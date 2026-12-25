[CmdletBinding()]
param(
    [string]$LeanPath = '',
    [switch]$SkipNegative
)
$ErrorActionPreference = 'Stop'
$here = Split-Path -Parent $PSScriptRoot
if ($LeanPath) {
    $program = (Get-Command -Name $LeanPath -CommandType Application -ErrorAction Stop).Source
} else {
    $program = Join-Path $here 'tmp/lean-4.12.0-windows/bin/lean.exe'
    if (!(Test-Path -LiteralPath $program)) {
        $program = (Get-Command lean -CommandType Application -ErrorAction Stop).Source
    }
}
function Invoke-NashLeanStep {
    param([string[]]$LeanArguments)
    $lines = @(& $program @LeanArguments)
    $code = $LASTEXITCODE
    $lines | Write-Output
    if ($code -ne 0) { throw "Lean failed with exit code $code" }
    if ($lines -match 'sorryAx|declaration uses .sorry.|warning:') {
        throw 'Lean reported a warning or an incomplete proof.'
    }
}
Push-Location -LiteralPath $here
try {
    Invoke-NashLeanStep @('--version')
    Invoke-NashLeanStep @('lean/Lemmas.lean')
    Invoke-NashLeanStep @('lean/EdgeLinks.lean')
    $flags = @('--run','lean/Check.lean')
    if (!$SkipNegative) { $flags += 'test' }
    Invoke-NashLeanStep $flags
    Write-Output 'OK. Conditional kernel proofs and last-stage certificate checks complete.'
} finally {
    Pop-Location
}
