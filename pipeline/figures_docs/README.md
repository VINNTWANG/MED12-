Per-Figure Explanations and Data Sources

Overview
- This folder contains detailed documentation for each assembled figure (Figure1–8), including:
  - Panel descriptions, axes, units
  - Computation parameters and algorithms
  - Generating script names
  - Data sources and local file locations

Files
- Figure1_MED12_overview.md
- Figure2_Constraint_Overlay.md
- Figure3_Family_Compare.md
- Figure4_Network_Pathway.md
- Figure5_SingleCell.md
- Figure6_BrainSpan.md
- Figure7_Domains_Hotspots.md
- Figure8_Structure.md

Global configuration and style
- Config: pipeline/config.yaml
- Unified Matplotlib rcParams (Arial): pipeline/utils_config.py and top-level matplotlibrc

Assembly script
- The multi-panel figures are assembled by pipeline/16_build_figures.py from component images produced under pipeline/out/.

