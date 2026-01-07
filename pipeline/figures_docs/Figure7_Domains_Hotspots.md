Figure 7: Domain-level Profiles and Local Enrichment

Assembly
- Assembled by: pipeline/16_build_figures.py
- Output: pipeline/out/figures/Figure7_Domains_Hotspots.(png|svg|pdf)

Panel A: Domain-level mean AlphaMissense
- Image: pipeline/out/med12_domain_mean_bar.(png|svg|pdf)
- Script: pipeline/32_domain_stats.py
- X-axis: Domain name
- Y-axis: Mean per-position AlphaMissense score within domain
- Data sources and locations: pipeline/out/med12_alphamissense_per_position.csv (from 01_prepare_alphamissense), domains from pipeline/out/domains_parsed.tsv (from 04_domains_map.py)

Panel B: Domain-level high-risk fractions
- Image: pipeline/out/med12_domain_fraction_stacked.(png|svg|pdf)
- Script: pipeline/32_domain_stats.py
- X-axis: Domain name
- Y-axis: Proportion of positions (0..1)
- Stacks: >=0.9 (red), 0.7–0.9 (purple)

Panel C: D100 local enrichment (empirical)
- Image: pipeline/out/d100_hotspot_significance.(png|svg|pdf)
- Script: pipeline/28_hotspot_significance.py
- X-axis: Count of positions with mean >= 0.9 within window (size=21)
- Y-axis: Frequency across permutations (trials=5000)
- Statistic: Empirical p-value = P(random window count >= observed)
- Parameters: Window W=21 (±10 aa around center), RNG seed=1

Panel D: Sliding-window enrichment scan
- Image: pipeline/out/window_enrichment_scan.(png|svg|pdf)
- Script: pipeline/31_window_enrichment_scan.py
- X-axis: Window center position (residue index)
- Y-axis: -log10(empirical p-value) for count of positions >= 0.9
- Parameters: Window W=21; trials=2000; RNG seed=2

Data sources and locations
- AlphaMissense per-position: pipeline/out/med12_alphamissense_per_position.csv
- Domains CSV: MED12_domains_Klatt2020_complete (1).csv (root) → parsed to pipeline/out/domains_parsed.tsv via 04_domains_map.py

Notes
- Results support a “band-like” sensitive region near the N-terminus rather than a sharp hotspot.

Conclusions
- Domain summaries and enrichment scans indicate distributed sensitivity across the N-terminus, with D100 embedded in a broader band.
- Empirical p-values do not support a sharp hotspot at D100 under the window model used.
