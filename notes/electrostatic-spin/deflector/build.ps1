# Build the deflector spin note.
#   .\build.ps1

$ErrorActionPreference = 'Stop'
Set-StrictMode -Version Latest

$Root = $PSScriptRoot
$TexLive = 'C:\texlive\2024\bin\windows'
$Pdflatex = Join-Path $TexLive 'pdflatex.exe'
$OutDir = Join-Path $Root 'build'

if (-not (Test-Path -LiteralPath $Pdflatex)) {
    throw "pdflatex not found: $Pdflatex"
}

$env:PATH = "$TexLive;$env:PATH"
Set-Location -LiteralPath $Root
New-Item -ItemType Directory -Force -Path $OutDir | Out-Null

function Invoke-BuildPass {
    & $Pdflatex -interaction=nonstopmode -halt-on-error -file-line-error `
        "-output-directory=$OutDir" main.tex
    if ($LASTEXITCODE -ne 0) {
        throw "pdflatex failed (exit $LASTEXITCODE)"
    }
}

Invoke-BuildPass
Invoke-BuildPass

$log = Join-Path $OutDir 'main.log'
$bad = Select-String -LiteralPath $log -Pattern @(
    'undefined on input line',
    'There were undefined references',
    'multiply defined'
)
if ($bad) {
    $bad | ForEach-Object { Write-Host $_.Line }
    throw 'undefined or multiply defined references'
}

Copy-Item -LiteralPath (Join-Path $OutDir 'main.pdf') -Destination (Join-Path $Root 'main.pdf') -Force
Write-Host "Done: $Root\main.pdf"
