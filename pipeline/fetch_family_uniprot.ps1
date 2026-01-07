param()

$root = Split-Path -Parent $MyInvocation.MyCommand.Path
$outDir = Join-Path $root 'out'
New-Item -ItemType Directory -Force -Path $outDir | Out-Null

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
    continue
  }
  if ($s -match '^(\w+):\s*(.+)$') {
    $k=$matches[1]; $v=$matches[2]
    $cur[$k]=$v
  }
}
if ($cur.Count -gt 0) { $entries += ,$cur }

foreach ($e in $entries) {
  $acc = $e['uniprot']
  if (-not $acc) { continue }
  $u = "https://rest.uniprot.org/uniprotkb/$acc.json"
  $dst = Join-Path $outDir ("uniprot_${acc}.json")
  & curl.exe -s -L "$u" -o "$dst"
  if (Test-Path $dst) { Write-Host "Uniprot -> $dst" }
}

