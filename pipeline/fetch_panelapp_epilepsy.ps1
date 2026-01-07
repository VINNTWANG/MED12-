param()

$outDir = Join-Path $PSScriptRoot 'out'
New-Item -ItemType Directory -Force -Path $outDir | Out-Null

function Get-AllPanels($keyword){
  $url = "https://panelapp.genomicsengland.co.uk/api/v1/panels/?search=$keyword"
  $res = @()
  for($i=0;$i -lt 5 -and $url;$i++){
    try{ $obj = Invoke-WebRequest -UseBasicParsing -Uri $url -TimeoutSec 20 | ConvertFrom-Json } catch { break }
    if($obj -and $obj.results){ $res += $obj.results }
    $url = $obj.next
  }
  return $res
}

$panels = Get-AllPanels 'epilepsy'
$eps = $panels | Where-Object { $_.name -match '(?i)epilep' }
if(-not $eps){ $eps = $panels }
$chosen = $eps | Sort-Object -Property number_of_genes -Descending | Select-Object -First 3

foreach($p in $chosen){
  $panelId = $p."id"
  try{ $detail = Invoke-WebRequest -UseBasicParsing -Uri ("https://panelapp.genomicsengland.co.uk/api/v1/panels/$panelId/") -TimeoutSec 20 | ConvertFrom-Json } catch { continue }
  $genes = @()
  foreach($g in $detail.genes){
    $sym = $g.gene_data.gene_symbol
    $conf = $g.confidence_level
    if($sym){ $genes += [PSCustomObject]@{symbol=$sym; confidence=$conf} }
  }
  $name = $detail.name
  $safe = ($name -replace '[^A-Za-z0-9]','_').Substring(0, [Math]::Min(50,$name.Length))
  $tsv = Join-Path $outDir ("panelapp_${safe}.tsv")
  "symbol`tconfidence" | Out-File -FilePath $tsv -Encoding utf8
  foreach($g in $genes){ "{0}`t{1}" -f $g.symbol, $g.confidence | Out-File -FilePath $tsv -Append -Encoding utf8 }
  Write-Host "Panel genes -> $tsv"
}
