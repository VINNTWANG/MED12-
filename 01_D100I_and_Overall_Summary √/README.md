
# Analysis 01: D100I Query and Overall Data Summary

## Purpose

This analysis step serves as the initial exploration of the integrated `MED12_master_annotations.csv` dataset. The primary goals are:
1.  To isolate all available information for the specific **D100I** mutation, which is the core of this research project.
2.  To generate a high-level summary of the entire dataset, focusing on the distribution of clinical significance from ClinVar and its correlation with AlphaMissense pathogenicity scores.
3.  To create a publication-quality visualization that tells the scientific story of the D100I mutation's significance.

## Files

- `analysis.py`: The Python script that performs the primary analysis, outputting a text summary.
- `summary_output.txt`: A text file containing all the results from the `analysis.py` script.
- `create_summary_plot.py`: The Python script that generates the summary box plot. It has been updated multiple times, with the final version being `create_summary_plot_v3.py`.
- `create_summary_plot_v3.py`: The final Python script that generates the summary plot, stratified by phenotype.
- `ClinVar_vs_AlphaMissense_Scores_v3.png`: The final PNG image of the output plot.
- `ClinVar_vs_AlphaMissense_Scores_v3.pdf`: The final PDF version of the output plot, suitable for publication.

## How to Run

To regenerate the results, execute the following commands from this directory (`E:\MED12\01_D100I_and_Overall_Summary`):

```bash
python analysis.py
python create_summary_plot_v3.py
```

## Key Findings

1.  The **D100I** mutation, found in our FCD II patient, has a very high AlphaMissense pathogenicity score of **0.9965** ("likely_pathogenic").
2.  This mutation is **novel**, as it is not currently cataloged in the ClinVar database.
3.  The final visualization (`..._v3.pdf`) effectively tells our core scientific story:
    *   It shows that while ClinVar does have a "Likely Pathogenic" MED12 variant, it is associated with a different disease (FG Syndrome).
    *   It highlights a **gap in the clinical database** regarding MED12 mutations specifically linked to FCD.
    *   It positions the D100I score (represented by a dashed red line) at the same high level as the known pathogenic variant for FG Syndrome.
4.  This strongly supports the hypothesis that **D100I is the first potential pathogenic variant to be identified for MED12-associated FCD II**, filling a critical knowledge gap.
