扩展分析与抓取指引

1) PanelApp 癫痫面板（基因集）
- 抓取：`powershell -ExecutionPolicy Bypass -File pipeline/fetch_panelapp_epilepsy.ps1`
- 产出：`pipeline/out/panelapp_*epilep*.tsv`
- 与 STRING 网络叠加：`python pipeline/21_epilepsy_panel_network.py`
  - 产出：`pipeline/out/string_med12_epilepsy_highlight.(png|svg|pdf)` 与指标 JSON

2) gnomAD 基因级约束（GraphQL）
- 尝试：`powershell -ExecutionPolicy Bypass -File pipeline/fetch_gnomad_constraint.ps1 -Gene MED12 -Ref GRCh38`
- 若接口变更或限流失败，可改用离线 `pipeline/out/gnomad_constraint.json` 模板，并在报告中注明来源与日期。

3) CCR/MTR 区域约束映射
- 准备：下载 CCR BED 至 `pipeline/data/constraint/ccr.bed`（或 `.bed.gz`，列：chrom, start, end, score）
- 映射：`python pipeline/22_ccr_mtr_mapping.py`
- 产出：`pipeline/out/ccr_by_residue.tsv`、`pipeline/out/ccr_by_residue.(png|svg|pdf)`

4) BrainSpan 发育/脑区表达（可选）
- 准备：将 BrainSpan 基因表达矩阵 zip 放至 `pipeline/data/brainspan/genes_matrix_csv.zip`
- 解析：`python pipeline/23_brainspan_parser.py`（生成 MED12 的时空曲线与按脑区聚合图）

说明：若任何在线接口受限，均可走“下载→放置→解析”的离线路径，脚本已内置友好提示与跳过逻辑，保证管线可重复运行。

