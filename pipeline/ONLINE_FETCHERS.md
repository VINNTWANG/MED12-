在线抓取（自动下载常用数据库）

可直接运行以下脚本，抓取 MED12 所需的外部数据库信息并写入 `pipeline/out/`：

- `python pipeline/fetch_myvariant.py`
  - 来源：MyVariant.info（ClinVar / gnomAD / dbNSFP: CADD/REVEL/SIFT/PolyPhen 等）
  - 输出：`out/myvariant_med12_variants.tsv`、`out/myvariant_d100.tsv`

- `python pipeline/fetch_gnomad_constraint.py`
  - 来源：gnomAD GraphQL（基因级约束 pLI/LOEUF/oe_* 等）
  - 输出：`out/gnomad_constraint.json`

- `python pipeline/fetch_string_reactome.py`
  - 来源：STRING（MED12 邻域）+ Reactome 富集（自动提交 STRING 邻域基因集）
  - 输出：`out/string_med12_network.tsv`、`out/reactome_from_string.tsv`

- `python pipeline/fetch_gtex.py`
  - 来源：GTEx 门户（按组织表达，脚本先解析 MED12 的 Ensembl ID）
  - 输出：`out/gtex_med12_tpm.tsv`、`out/gtex_med12_tpm_bar.png`

- `python pipeline/fetch_conservation.py`
  - 来源：Ensembl（蛋白位点→基因组坐标映射）+ UCSC（phyloP100way/PhastCons）
  - 输出：`out/conservation_by_residue.tsv`、`out/d100_conservation.json`

注：若任何在线接口失败，可改用 `pipeline/data/` 下的本地 TSV 路径并运行对应占位脚本（见 `pipeline/README_pipeline.md`）。

