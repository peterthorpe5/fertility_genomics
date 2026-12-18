# Compile a standalone Windows launcher and compare its extracted copy to index.html.
[CmdletBinding()]
param()

Set-StrictMode -Version Latest
$ErrorActionPreference = 'Stop'
$root = Split-Path -Parent $PSScriptRoot
$page = Join-Path -Path $root -ChildPath 'index.html'
$source = Join-Path -Path $PSScriptRoot -ChildPath 'Launcher.cs'
$folder = Join-Path -Path $root -ChildPath 'dist'
$output = Join-Path -Path $folder -ChildPath 'SpermGenomics.exe'
$compiler = Join-Path -Path $env:WINDIR -ChildPath 'Microsoft.NET\Framework64\v4.0.30319\csc.exe'
if (-not (Test-Path -LiteralPath $compiler)) {
    $compiler = Join-Path -Path $env:WINDIR -ChildPath 'Microsoft.NET\Framework\v4.0.30319\csc.exe'
}
foreach ($path in @($page, $source, $compiler)) {
    if (-not (Test-Path -LiteralPath $path -PathType Leaf)) {
        throw "Required input missing at $path"
    }
}

New-Item -ItemType Directory -Path $folder -Force | Out-Null
Write-Information -MessageData 'Compiling the embedded page' -InformationAction Continue
& $compiler /nologo /target:winexe /platform:anycpu /optimize+ /warnaserror+ /reference:System.Windows.Forms.dll "/resource:$page,App.html" "/out:$output" $source
if ($LASTEXITCODE -ne 0) { throw "Compiler failed with exit code $LASTEXITCODE" }

$hash = (Get-FileHash -LiteralPath $page -Algorithm SHA256).Hash
$cached = Join-Path -Path $env:LOCALAPPDATA -ChildPath "SpermGenomics\$hash\index.html"
foreach ($pass in 1..2) {
    $test = Start-Process -FilePath $output -ArgumentList '--check' -Wait -PassThru
    if ($test.ExitCode -ne 0) { throw "Launcher self-test $pass failed" }
    if ((Get-FileHash -LiteralPath $cached -Algorithm SHA256).Hash -ne $hash) {
        throw "The embedded page differs from index.html"
    }
}
Write-Output -InputObject "Verified the embedded HTML and built $output"
