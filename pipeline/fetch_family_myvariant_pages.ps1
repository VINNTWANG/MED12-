param(
  [int]$PageSize = 1000,
  [int]$MaxPages = 30
)

$root = Split-Path -Parent $MyInvocation.MyCommand.Path
$outDir = Join-Path $root 'out'
New-Item -ItemType Directory -Force -Path $outDir | Out-Null

# Parse family.yaml minimally
$famFile = Join-Path $root 'family.yaml'
if (-not (Test-Path $famFile)) { Write-Host "family.yaml not found."; exit 1 }
$lines = Get-Content $famFile
$entries = @()
$cur = @{}
foreach ($ln in $lines) {
  $s = $ln.Trim()
  if (-not $s) { continue }
  if ($s -like 'family:*') { continue }
  if ($s -like '- *') {
    if ($cur.Count -gt 0) { $entries += ,$cur; $cur=@{} }
    # inline key: value on same line, e.g., "- gene: MED12"
    $rest = $s.Substring(2).Trim()
    if ($rest -and $rest -match '^(\w+):\s*(.+)$') {
      $cur[$matches[1]] = $matches[2]
    }
    continue
  }
  if ($s -match '^(\w+):\s*(.+)$') {
    $k=$matches[1]; $v=$matches[2]
    $cur[$k]=$v
  }
}
if ($cur.Count -gt 0) { $entries += ,$cur }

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

foreach ($e in $entries) {
  $gene = $e['gene']
  if (-not $gene) { continue }
  Fetch-Pages -Query "dbnsfp.genename:$gene" -Prefix ("myvariant_${gene}_dbnsfp")
  Fetch-Pages -Query "clinvar.gene.symbol:$gene" -Prefix ("myvariant_${gene}_clinvar")
}

Write-Host "Family MyVariant pages saved to $outDir"
