# MED12 Gene Analysis Project / MED12 基因分析项目

**English**:
This project focuses on a comprehensive bioinformatics analysis of the **MED12** gene, with a specific emphasis on the **D100I** mutation (associated with FCDII). It integrates AlphaMissense pathogenicity scores, structural data (AlphaFold), ClinVar variants, and multi-omics data (expression, networks) to generate publication-quality figures and reports.

**中文**:
本项目专注于 **MED12** 基因的综合生物信息学分析，特别关注与 FCDII 相关的 **D100I** 突变。项目整合了 AlphaMissense 致病性评分、AlphaFold 结构数据、ClinVar 变异以及多组学数据（表达量、网络分析），旨在生成达到发表质量的图表和报告。

---

## 📂 Directory Structure Overview / 目录结构概览

### 1. `pipeline/` (Core Analysis Workflow / 核心分析流程)
**English**:
This is the main standardized analysis pipeline. It is designed to be run sequentially to process data and generate integrated reports.
**中文**:
这是主要的标准化分析流程文件夹。设计为按顺序运行，用于处理数据并生成综合报告。

*   **Workflow Steps / 流程步骤**:
    *   `01_prepare_alphamissense.py`: Processes AlphaMissense data. (处理 AlphaMissense 数据)
    *   `02_d100_focus.py`: Deep dive into the D100 site and specific mutations. (深入分析 D100 位点及特定突变)
    *   `03_structure_plddt.py`: Analyzes AlphaFold PDB structure and pLDDT scores. (分析 AlphaFold PDB 结构和 pLDDT 分数)
    *   `04_domains_map.py`: Maps functional domains. (映射功能结构域)
    *   `05` - `06`: Placeholders/Scripts for PPI, Pathways, and Expression analysis. (PPI、通路和表达分析的脚本/占位符)
    *   `07_integrative_report.py`: Generates a summary Markdown report. (生成 Markdown 汇总报告)
    *   `08` - `34`: Advanced analyses (sliding windows, family comparisons, network enrichment, etc.). (高级分析：滑动窗口、家族比较、网络富集等)
*   **Configuration / 配置**: `config.yaml` controls gene settings and paths. (控制基因设置和路径)
*   **Documentation / 文档**: See `pipeline/README_pipeline.md` for detailed instructions. (详细说明请参阅 `pipeline/README_pipeline.md`)

### 2. `001.大部分图和代码.../` (Custom Figures & Plots / 定制图表绘制)
**English**:
Contains specific, high-quality plotting scripts and their outputs, organized by figure type. Use these for generating specific visual styles.
**中文**:
包含特定的高质量绘图脚本及其输出，按图表类型组织。用于生成特定风格的图表。

*   `01_D100I_and_Overall_Summary`: Summary plots for D100I. (D100I 的汇总图表)
*   `density_curve_plot`: Scripts for mutation density curves. (突变密度曲线脚本)
*   `hexbin_plot`: Hexbin density plots for pathogenicity vs. position. (致病性 vs 位置的六边形密度图)
*   `lollipop_plot`: Lollipop charts for variant distribution. (变异分布的棒棒糖图)
*   `average_score_plot`: Trends of average pathogenicity scores. (平均致病性评分趋势图)

### 3. `Initial_Analysis_Results/` (Initial Results / 初始分析结果)
**English**:
Storage for initially generated figures and analysis results.
**中文**:
存储最初生成的图表和分析结果。

*   Nature/Science style figures (Hexbins, Pie charts, Polar plots). (Nature/Science 风格的图表：六边形图、饼图、极坐标图)
*   PyMOL scripts (`.pml`) for structural visualization. (用于结构可视化的 PyMOL `.pml` 脚本)
*   Intermediate CSV data. (中间 CSV 数据)

### 4. Root Directory Scripts & Files / 根目录脚本与文件
**English**:
Ad-hoc analysis scripts and primary data files.
**中文**:
临时分析脚本和主要数据文件。

*   **Key Data Files / 关键数据文件**:
    *   `AF-Q93074-2-F1-model_v6.pdb`: MED12 AlphaFold structure. (MED12 AlphaFold 结构)
    *   `AlphaMissense-Search-Q93074.tsv`: Pathogenicity scores. (致病性评分)
    *   `clinvar_variants.csv`: ClinVar variant data. (ClinVar 变异数据)
    *   `MED12_domains_...`: Domain definitions. (结构域定义)
*   **Key Scripts / 关键脚本**:
    *   `analyze_med12.py`: General analysis script. (通用分析脚本)
    *   `integrate_annotations.py`: Integrates various annotation sources. (整合各种注释源)
    *   `compare_sensitivity.py`, `investigate_pos100.py`: Specific investigative scripts. (特定调查脚本)

---

## 🚀 Quick Start / 快速开始

**English**:
To run the standardized analysis pipeline:
1.  Navigate to the root directory.
2.  Ensure dependencies are installed (pandas, matplotlib, seaborn, biopython, etc.).
3.  Run the pipeline steps in order:
    ```bash
    python pipeline/01_prepare_alphamissense.py
    python pipeline/02_d100_focus.py
    # ... continue as needed
    ```
4.  Check `pipeline/out/` for generated results.

**中文**:
运行标准化分析流程：
1.  进入项目根目录。
2.  确保已安装依赖项（pandas, matplotlib, seaborn, biopython 等）。
3.  按顺序运行流程步骤：
    ```bash
    python pipeline/01_prepare_alphamissense.py
    python pipeline/02_d100_focus.py
    # ... 根据需要继续运行后续脚本
    ```
4.  查看 `pipeline/out/` 获取生成的结果。

---

## 📊 Key Outputs / 主要输出
*   **Integrated Report / 综合报告**: `pipeline/out/integrative_report.md`
*   **Figures / 图表**: Found in `Initial_Analysis_Results/` and `pipeline/out/` (and respective subfolders in `001...`). (位于 `Initial_Analysis_Results/` 和 `pipeline/out/` 以及 `001...` 下的相应子文件夹中)