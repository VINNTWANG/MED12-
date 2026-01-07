
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu
import numpy as np

# ============ 0. Setup ============ 
OUTPUT_DIR = "E:/MED12/D100_Analysis"

# Set publication-ready style for plots
plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 12,
    "axes.linewidth": 1.5,
    "axes.titlesize": 16,
    "axes.labelsize": 14,
    "xtick.labelsize": 12,
    "ytick.labelsize": 12,
    "figure.dpi": 300,
})
sns.set_style("whitegrid")

# ============ 1. Load and Prepare Data ============ 
try:
    df = pd.read_csv("../AlphaMissense-Search-Q93074.tsv", sep="\t")
    df.rename(columns={df.columns[0]: df.columns[0].lstrip('# ')}, inplace=True)
    df.columns = df.columns.str.strip()
    df.rename(columns={'pathogenicity score': 'pathogenicity_score', 'pathogenicity class': 'pathogenicity_class'}, inplace=True)
except FileNotFoundError:
    print("Error: Main data file not found.")
    exit()

# ============ 2. Data Subsetting ============ 
df_d100 = df[df['position'] == 100].copy()
df_others = df[df['position'] != 100].copy()

# ============ 3. Statistical Analysis ============ 
# Perform Mann-Whitney U test
stat, p_value = mannwhitneyu(df_d100['pathogenicity_score'], df_others['pathogenicity_score'], alternative='greater')

# Summary statistics
summary_d100 = df_d100['pathogenicity_score'].describe()
summary_others = df_others['pathogenicity_score'].describe()

# Save statistical results
with open(f"{OUTPUT_DIR}/statistical_summary.txt", "w") as f:
    f.write("Analysis of MED12 Pathogenicity: D100 vs. Other Positions\n")
    f.write("="*60 + "\n")
    f.write("Hypothesis: Mutations at D100 are significantly more pathogenic.\n")
    f.write(f"Mann-Whitney U test result: U-statistic={stat}, p-value={p_value}\n\n")
    if p_value < 0.001:
        f.write("Conclusion: The result is highly statistically significant. Mutations at D100 are indeed more pathogenic.\n")
    else:
        f.write("Conclusion: The result is not statistically significant at the 0.001 level.\n")
    f.write("\n" + "="*60 + "\n")
    f.write("Summary Statistics for D100:\n")
    f.write(str(summary_d100) + "\n\n")
    f.write("Summary Statistics for Other Positions:\n")
    f.write(str(summary_others) + "\n")

print("Statistical summary saved to statistical_summary.txt")

# ============ 4. Comparative Visualization (Box Plot) ============ 
# Create a combined dataframe for plotting
df['Group'] = np.where(df['position'] == 100, 'D100', 'Other Positions')

fig, ax = plt.subplots(figsize=(8, 8))

sns.boxplot(data=df, x='Group', y='pathogenicity_score', order=['Other Positions', 'D100'], palette=['#7570B3', '#D73027'], ax=ax)

# Add statistical annotation
y_max = df['pathogenicity_score'].max()
ax.plot([0, 0, 1, 1], [y_max + 0.05, y_max + 0.1, y_max + 0.1, y_max + 0.05], lw=1.5, c='black')
ax.text(0.5, y_max + 0.1, f"p = {p_value:.2e}", ha='center', va='bottom', color='black', fontsize=12)

ax.set_title("Pathogenicity Score Comparison: D100 vs. Other Positions")
ax.set_xlabel("Position Group")
ax.set_ylabel("AlphaMissense Pathogenicity Score")
ax.set_ylim(top=y_max + 0.2)

plt.tight_layout()
plt.savefig(f"{OUTPUT_DIR}/D100_vs_Others_Boxplot.png")
plt.savefig(f"{OUTPUT_DIR}/D100_vs_Others_Boxplot.pdf")
print("Comparative box plot saved.")

# ============ 5. Amino Acid Property Analysis (Heatmap) ============ 
# Define biochemical properties of amino acids
aa_properties = {
    'A': 'Nonpolar', 'V': 'Nonpolar', 'I': 'Nonpolar', 'L': 'Nonpolar', 'M': 'Nonpolar', 'F': 'Aromatic', 'Y': 'Aromatic', 'W': 'Aromatic',
    'G': 'Nonpolar', 'C': 'Polar', 'S': 'Polar', 'T': 'Polar', 'N': 'Polar', 'Q': 'Polar',
    'D': 'Acidic', 'E': 'Acidic', 'K': 'Basic', 'R': 'Basic', 'H': 'Basic',
    'P': 'Unique'
}

df_d100['property'] = df_d100['a.a.2'].map(aa_properties)

# Create a pivot table for the heatmap
pivot_data = df_d100.pivot_table(index='property', columns='a.a.2', values='pathogenicity_score')

fig, ax = plt.subplots(figsize=(12, 6))
sns.heatmap(pivot_data, cmap="viridis", annot=True, fmt=".3f", linewidths=.5, cbar_kws={'label': 'Pathogenicity Score'}, ax=ax)

ax.set_title("Pathogenicity of D100 Substitutions by Amino Acid Property")
ax.set_xlabel("Mutated Amino Acid")
ax.set_ylabel("Biochemical Property of Mutated Amino Acid")
plt.xticks(rotation=0)
plt.yticks(rotation=0)

plt.tight_layout()
plt.savefig(f"{OUTPUT_DIR}/D100_Substitution_Properties_Heatmap.png")
plt.savefig(f"{OUTPUT_DIR}/D100_Substitution_Properties_Heatmap.pdf")
print("D100 properties heatmap saved.")

plt.show()
