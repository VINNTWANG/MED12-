目标
- 围绕患者病灶发现的 MED12:D100I（FCDII）开展“从整体到位点到疾病/通路/家族”的可发表级别整合生信分析。
- 复用你已有的 AlphaMissense 与图形成果，在不覆盖既有产出的前提下，补齐结构、PPI/通路、表达与家族层面的证据链。

目录结构
- `pipeline/config.yaml`：基础配置（基因、Uniprot、关键位点等）。
- `pipeline/01_prepare_alphamissense.py`：统一读取并汇总 AlphaMissense 数据，输出按位点的统计。
- `pipeline/02_d100_focus.py`：D100 全替换谱与 D100I 指标导出及可视化。
- `pipeline/03_structure_plddt.py`：解析 AlphaFold PDB，绘制全蛋白 pLDDT 并高亮 100 位点。
- `pipeline/04_domains_map.py`：结构域/功能区间解析与导出（基于 `MED12_domains_*.csv`）。
- `pipeline/05_ppi_reactome_placeholder.py`：PPI 与通路富集脚本骨架（需联网后获取 STRING/Reactome 结果或放入本地 data/）。
- `pipeline/06_expression_placeholders.py`：GTEx/单细胞表达骨架（本地或联网数据）。
- `pipeline/07_integrative_report.py`：汇总关键结果为 Markdown 报告草稿。
- `pipeline/out/`：该管线生成的全部中间与终稿输出，避免覆盖已有成果。

所需本地文件（首批）
- 根目录：`AlphaMissense-Search-Q93074.tsv`（已存在）、`AF-Q93074-2-F1-model_v6.pdb`（已存在）。
- 可选：`MED12_domains_Klatt2020_complete (1).csv`（已存在）。
- 其他数据库（可选，放入 `pipeline/data/`，脚本将自动探测）：
  - ClinVar：`clinvar_variants_med12.tsv`（至少含 `Protein_change`/`HGVSp`, `ClinicalSignificance`）。
  - gnomAD：`gnomad_variants_med12.tsv`（含 `HGVSp`, `AF`, `popmax_af`）；约束：`gnomad_constraint_med12.tsv`（含 `pLI`/`LOEUF`）。
  - STRING：`string_interactions_med12.tsv`（含 `preferredName_A`, `preferredName_B`, `score`）。
  - Reactome富集：`reactome_enrichment_med12.tsv`（含 `Pathway`, `FDR`, `Genes`）。
  - GTEx：`gtex_med12_tpm_by_tissue.tsv`（含 `tissue`, `tpm`）。
  - 单细胞：`scrna_med12_expr_by_celltype.tsv`（含 `cell_type`, `expr`）。

运行顺序（离线友好）
1) `python pipeline/01_prepare_alphamissense.py`
2) `python pipeline/02_d100_focus.py`
3) `python pipeline/03_structure_plddt.py`
4) `python pipeline/04_domains_map.py`
5) 如有外部数据，运行 `05_`, `06_`；
6) `python pipeline/07_integrative_report.py`

建议发表图（与现有图互补）
- F1：AlphaMissense 全蛋白位点致病性分布 + 结构域条 + 高亮 D100。
- F2：D100 各替换氨基酸致病性条形图（突出 I）。
- F3：AlphaFold pLDDT 全长曲线，高亮 D100（结构置信度/无序性背景）。
- F4（外部数据）：MED12 模块 PPI 网络与通路富集（mTOR/Wnt/转录调控）。
- F5（外部数据）：GTEx/单细胞脑区与细胞类型表达分布，定位皮层相关细胞亚群。

