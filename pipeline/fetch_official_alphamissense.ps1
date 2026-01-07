param()

$root = Split-Path -Parent $MyInvocation.MyCommand.Path
$outDir = Join-Path $root 'data/alphamissense'
New-Item -ItemType Directory -Force -Path $outDir | Out-Null

# Parse family.yaml
$fam = Get-Content (Join-Path $root 'family.yaml')
$entries = @()
$cur=@{}
foreach ($ln in $fam) {
  $s=$ln.Trim(); if (-not $s) { continue }
  if ($s -like 'family:*') { continue }
  if ($s -like '- *') { if ($cur.Count -gt 0){ $entries += ,$cur; $cur=@{} }; continue }
  if ($s -match '^(\w+):\s*(.+)$') { $cur[$matches[1]]=$matches[2] }
}
if ($cur.Count -gt 0) { $entries += ,$cur }

foreach ($e in $entries) {
  $acc = $e['uniprot']
  if (-not $acc) { continue }
  $dst = Join-Path $outDir ("$acc.tsv")
  $url = "https://storage.googleapis.com/alphamissense/AlphaMissense-Search-$acc.tsv"
  try {
    & curl.exe -s -f -L "$url" -o "$dst"
    if (Test-Path $dst) {
      $sz=(Get-Item $dst).Length
      if ($sz -gt 0) { Write-Host "Downloaded $acc -> $dst ($sz bytes)" }
      else { Remove-Item $dst -Force -ErrorAction SilentlyContinue }
    }
  } catch {
    Write-Host "Failed to download $acc from storage; will fallback to MyVariant reconstruction if needed."
  }
}

Write-Host "Official AlphaMissense fetch attempt finished."

