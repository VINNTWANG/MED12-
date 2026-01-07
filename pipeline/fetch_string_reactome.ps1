param(
  [string]$Gene='MED12',
  [int]$Species=9606,
  [int]$RequiredScore=400
)

$outDir = Join-Path $PSScriptRoot 'out'
New-Item -ItemType Directory -Force -Path $outDir | Out-Null

# STRING network
$stringUrl = "https://string-db.org/api/json/network?identifiers=$Gene&species=$Species&required_score=$RequiredScore"
$stringJson = Join-Path $outDir 'string_med12_network.json'
& curl.exe -s "$stringUrl" -o "$stringJson"
if (Test-Path $stringJson) {
  $edges = Get-Content $stringJson -Raw | ConvertFrom-Json
  $tsv = Join-Path $outDir 'string_med12_network.tsv'
  "A`tB`tscore" | Out-File -FilePath $tsv -Encoding utf8
  $genes = New-Object System.Collections.Generic.HashSet[string]
  foreach ($e in $edges) {
    $a = $e.preferredName_A
    $b = $e.preferredName_B
    $s = $e.score
    if ($a -and $b) { "$a`t$b`t$s" | Out-File -FilePath $tsv -Append -Encoding utf8 }
    if ($a) { $genes.Add($a) | Out-Null }
    if ($b) { $genes.Add($b) | Out-Null }
  }
  Write-Host "STRING network -> $tsv"
  # Reactome enrichment
  $geneList = ($genes | Sort-Object) -join "`n"
  $reactJson = Join-Path $outDir 'reactome_from_string.json'
  try {
    $resp = Invoke-WebRequest -UseBasicParsing -Method Post -Uri https://reactome.org/AnalysisService/identifiers/projection -ContentType 'text/plain' -Body $geneList
    $resp.Content | Out-File -FilePath $reactJson -Encoding utf8
    $obj = $resp.Content | ConvertFrom-Json
    $tsv2 = Join-Path $outDir 'reactome_from_string.tsv'
    "Pathway`tFDR`tEntitiesFound`tEntitiesRatio`tstId" | Out-File -FilePath $tsv2 -Encoding utf8
    foreach ($p in $obj.pathways) {
      $line = "{0}`t{1}`t{2}`t{3}`t{4}" -f $p.name, $p.fdr, $p.entities.found, $p.entities.ratio, $p.stId
      $line | Out-File -FilePath $tsv2 -Append -Encoding utf8
    }
    Write-Host "Reactome enrichment -> $tsv2"
  } catch {
    Write-Host "Reactome enrichment failed: $($_.Exception.Message)"
  }
}

