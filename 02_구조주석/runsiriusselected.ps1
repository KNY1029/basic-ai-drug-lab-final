$ErrorActionPreference = "Continue"

$SIRIUS = "D:\sirius\sirius.bat"
$OUT    = "D:\기초ai신약실습\final_results\sirius_selected"
$MGF    = Join-Path $OUT "selected_peaks_all53.mgf"
$PROJ   = Join-Path $OUT "selected_peaks_all53.sirius"
$SUMDIR = Join-Path $OUT "summaries_out"
$LOGDIR = Join-Path $OUT "logs"

New-Item -ItemType Directory -Force -Path $LOGDIR | Out-Null
New-Item -ItemType Directory -Force -Path $SUMDIR | Out-Null

function Run-Step {
    param(
        [string]$StepName,
        [string[]]$SiriusArgs
    )
    $logFile = Join-Path $LOGDIR ("step_" + $StepName + ".log")
    $t0 = Get-Date
    Write-Host ("[{0}] === START {1} ===" -f $t0.ToString("HH:mm:ss"), $StepName)
    & $SIRIUS @SiriusArgs *> $logFile
    $code = $LASTEXITCODE
    $elapsed = [math]::Round(((Get-Date) - $t0).TotalSeconds, 1)
    $computed = Select-String -Path $logFile -Pattern "Computed \d+ instances|Writing summary|Summary written|successfully" -SimpleMatch:$false | Select-Object -Last 3
    Write-Host ("[{0}] === END {1} (exit={2}, {3}s) ===" -f (Get-Date).ToString("HH:mm:ss"), $StepName, $code, $elapsed)
    if ($computed) {
        $computed | ForEach-Object { Write-Host ("  " + $_.Line) }
    }
    if ($code -ne 0 -and -not $computed) {
        Write-Host ("WARNING: step {0} exited with {1} and no completion marker. Check {2}" -f $StepName, $code, $logFile)
    }
}

# 1. formulas (import MGF -> .sirius project + compute formulas)
Run-Step -StepName "1_formulas" -SiriusArgs @("-i", $MGF, "-o", $PROJ, "formulas")

# 2. fingerprints
Run-Step -StepName "2_fingerprints" -SiriusArgs @("-i", $PROJ, "-o", $PROJ, "fingerprints")

# 3. classes (CANOPUS)
Run-Step -StepName "3_classes" -SiriusArgs @("-i", $PROJ, "-o", $PROJ, "classes")

# 4. structures (5 databases per BHM29-2_work_record.docx)
Run-Step -StepName "4_structures" -SiriusArgs @("-i", $PROJ, "-o", $PROJ, "structures", "-d", "COCONUT,GNPS,LOTUS,MiMeDB,SuperNatural")

# 5. summaries (XLSX + TSV top-10)
Run-Step -StepName "5_summaries_xlsx" -SiriusArgs @("-i", $PROJ, "-o", $SUMDIR, "summaries", "--format", "XLSX", "--top-k-summary", "10")
Run-Step -StepName "6_summaries_tsv"  -SiriusArgs @("-i", $PROJ, "-o", $SUMDIR, "summaries", "--format", "TSV",  "--top-k-summary", "10")

Write-Host ("[{0}] ALL SIRIUS STEPS FINISHED." -f (Get-Date).ToString("HH:mm:ss"))
