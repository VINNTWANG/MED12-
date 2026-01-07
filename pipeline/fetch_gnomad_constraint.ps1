param([string]$Gene='MED12',[string]$Ref='GRCh38')

$outDir = Join-Path $PSScriptRoot 'out'
New-Item -ItemType Directory -Force -Path $outDir | Out-Null

$query = @'
query($symbol:String!,$ref:ReferenceGenomeId!){
  gene(symbol:$symbol, reference_genome:$ref){
    gene_id symbol gencode_id
    gnomad_constraint{ pLI oe_lof oe_mis oe_syn lof_z mis_z }
  }
}
'@

$body = @{query=$query; variables=@{symbol=$Gene; ref=$Ref}} | ConvertTo-Json -Depth 5
try {
  $resp = Invoke-WebRequest -UseBasicParsing -Method Post -Uri https://gnomad.broadinstitute.org/api -ContentType application/json -Body $body -TimeoutSec 30
  $json = $resp.Content | ConvertFrom-Json
  $out = Join-Path $outDir 'gnomad_constraint.json'
  $resp.Content | Out-File -FilePath $out -Encoding utf8
  Write-Host "gnomAD constraint -> $out"
} catch {
  Write-Host "Failed to fetch gnomAD constraint: $($_.Exception.Message)"
}

