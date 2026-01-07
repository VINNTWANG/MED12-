# Fetch MED12 variants from MyVariant.info using curl.exe and save paginated JSON locally.
# Two queries:
#  1) dbnsfp.genename:MED12  (rich with prediction scores)
#  2) clinvar.gene.symbol:MED12 (to capture ClinVar-only records)

param(
  [string]$Gene = 'MED12',
  [int]$PageSize = 1000,
  [int]$MaxPages = 30
)

$outDir = Join-Path $PSScriptRoot 'out'
New-Item -ItemType Directory -Force -Path $outDir | Out-Null

function Fetch-Pages {
  param(
    [string]$Query,
    [string]$Prefix
  )
  $from = 0
  for ($page = 0; $page -lt $MaxPages; $page++) {
    $u = "https://myvariant.info/v1/query?q=$([uri]::EscapeDataString($Query))&fields=clinvar,dbnsfp,gnomad&size=$PageSize&from=$from"
    $dst = Join-Path $outDir ("${Prefix}_page_$page.json")
    try {
      & curl.exe -s "$u" -o "$dst"
      if (-not (Test-Path $dst)) { break }
      $json = Get-Content $dst -Raw | ConvertFrom-Json
      if ($null -eq $json -or $null -eq $json.hits) { break }
      $count = $json.hits.Count
      if ($count -eq 0) { break }
      Write-Host "$Prefix page $page -> $count hits"
      $from += $count
      if ($from -ge [int]$json.total) { break }
    } catch { break }
  }
}

Fetch-Pages -Query "dbnsfp.genename:$Gene" -Prefix "myvariant_dbnsfp"
Fetch-Pages -Query "clinvar.gene.symbol:$Gene" -Prefix "myvariant_clinvar"

Write-Host "MyVariant pages saved to $outDir"

