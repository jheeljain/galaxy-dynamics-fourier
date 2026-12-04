# Waits for the SDSS Science Archive Server to answer, then runs the 5,000-galaxy chain:
# image download (skips cutouts already on disk), measurement, mask and geometry audits,
# and the hypothesis tests. Each step logs to logs\<step>_stage5000.log.
# Usage: powershell -File scripts\run_stage5000_chain.ps1
$ErrorActionPreference = "Continue"
Set-Location (Split-Path $PSScriptRoot -Parent)
$py = ".venv\Scripts\python.exe"
$sample = "data\processed\samples\stage5000.csv"
$probe = "https://data.sdss.org/sas/dr17/eboss/photoObj/frames/301/"

function Wait-Sas {
    while ($true) {
        try {
            Invoke-WebRequest -Uri $probe -Method Head -TimeoutSec 30 -UseBasicParsing | Out-Null
            "$(Get-Date -Format s) SAS reachable" | Add-Content logs\chain_stage5000.log
            return
        } catch {
            "$(Get-Date -Format s) SAS not reachable; retry in 5 min" | Add-Content logs\chain_stage5000.log
            Start-Sleep -Seconds 300
        }
    }
}

# download, repeated until every cutout is on disk (a pass can stop if the server drops again)
$ids = (Import-Csv $sample).dr8objid
for ($pass = 1; $pass -le 6; $pass++) {
    $missing = @($ids | Where-Object { -not (Test-Path "data\raw\cutouts\$($_)_i.fits") }).Count
    "$(Get-Date -Format s) pass $pass, missing $missing" | Add-Content logs\chain_stage5000.log
    if ($missing -eq 0) { break }
    Wait-Sas
    & $py -W ignore scripts\acquire_cutouts.py $sample *>> logs\acquire_stage5000_resume.log
}
$missing = @($ids | Where-Object { -not (Test-Path "data\raw\cutouts\$($_)_i.fits") }).Count
"$(Get-Date -Format s) download finished, missing $missing" | Add-Content logs\chain_stage5000.log

& $py -W ignore scripts\run_galaxies.py $sample stage5000 *> logs\run_stage5000.log
"$(Get-Date -Format s) measurement done" | Add-Content logs\chain_stage5000.log
& $py -W ignore scripts\audit_masks.py $sample stage5000 *> logs\audit_stage5000.log
"$(Get-Date -Format s) mask audit done" | Add-Content logs\chain_stage5000.log
& $py -W ignore scripts\geometry_systematic.py $sample stage5000 *> logs\geometry_stage5000.log
"$(Get-Date -Format s) geometry systematic done" | Add-Content logs\chain_stage5000.log
& $py -W ignore scripts\run_analysis.py stage5000 *> logs\run_analysis_stage5000.log
"$(Get-Date -Format s) analysis done (exit $LASTEXITCODE)" | Add-Content logs\chain_stage5000.log
