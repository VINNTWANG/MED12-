param(
  [string]$Gene='MED12'
)

$outDir = Join-Path $PSScriptRoot 'out'
New-Item -ItemType Directory -Force -Path $outDir | Out-Null

function Get-EnsemblId($gene){
  $u = "https://mygene.info/v3/query?q=symbol:$gene&species=human&fields=ensembl.gene&size=1"
  $obj = (& curl.exe -s "$u" | ConvertFrom-Json)
  if ($null -eq $obj -or -not $obj.hits) { return $null }
  $ens = $obj.hits[0].ensembl
  if ($ens -is [System.Collections.IEnumerable]) { return $ens[0].gene }
  return $ens.gene
}

$ensg = Get-EnsemblId $Gene
if (-not $ensg) { Write-Host "Failed to resolve Ensembl id"; exit 1 }
Write-Host "Ensembl: $ensg"

$gtexUrl = "https://gtexportal.org/rest/v1/expression/geneExpression?gencodeId=$ensg&format=json"
$resp = (& curl.exe -s "$gtexUrl")
if (-not $resp) { Write-Host "GTEx request failed"; exit 1 }
($outDir + '\gtex_raw.json') | ForEach-Object { $resp | Out-File -FilePath $_ -Encoding utf8 }
$obj = $resp | ConvertFrom-Json
$rows = @()
foreach ($it in $obj.geneExpression){
  $rows += [PSCustomObject]@{ tissue=$it.tissueSiteDetailId; tpm=$it.median }
}
$tsv = Join-Path $outDir 'gtex_med12_tpm.tsv'
"tissue`tpm" | Out-File -FilePath $tsv -Encoding utf8
foreach ($r in $rows | Sort-Object -Property tpm -Descending){
  "{0}`t{1}" -f $r.tissue, $r.tpm | Out-File -FilePath $tsv -Append -Encoding utf8
}
Write-Host "GTEx expression -> $tsv"

