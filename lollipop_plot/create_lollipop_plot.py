import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

# ============ 1. Load Data ============ 
try:
    df_mutations = pd.read_csv("AlphaMissense-Search-Q93074.tsv", sep="\t")
    # Clean up column names
    df_mutations.rename(columns={df_mutations.columns[0]: df_mutations.columns[0].lstrip('# ')}, inplace=True)
    df_mutations.columns = df_mutations.columns.str.strip()
except FileNotFoundError as e:
    print(f"Error: Data file not found. {e}")
    exit()

# Rename columns for clarity
df_mutations.rename(columns={
    'pathogenicity score': 'pathogenicity_score',
    'pathogenicity class': 'pathogenicity_class'
}, inplace=True)

# ============ 2. Prepare Data for Plotting ============ 
# Find the most pathogenic variant at each position
df_max_patho = df_mutations.loc[df_mutations.groupby('position')['pathogenicity_score'].idxmax()]

# Define colors for pathogenicity classes
color_map = {
    'likely_pathogenic': '#D73027', # Red
    'ambiguous': '#7570B3',         # Purple
    'likely_benign': '#1B9E77'          # Green
}
df_max_patho['color'] = df_max_patho['pathogenicity_class'].map(color_map)

# ============ 3. Prepare for Plotting ============ 
# Set publication-ready style
plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 12,
    "axes.linewidth": 1.5,
    "axes.titlesize": 16,
    "axes.labelsize": 14,
    "xtick.labelsize": 10,
    "ytick.labelsize": 12,
    "figure.dpi": 300,
})
sns.set_style("whitegrid")

# ============ 4. Create Lollipop Plot ============ 
fig, ax = plt.subplots(figsize=(18, 6))

# Create the "stems" of the lollipops
(markerline, stemlines, baseline) = ax.stem(
    df_max_patho['position'],
    df_max_patho['pathogenicity_score'],
    linefmt='grey', 
    markerfmt=' ', # Hide the default markers
    basefmt='black'
)
plt.setp(stemlines, 'linewidth', 0.5)
plt.setp(baseline, 'linewidth', 2)

# Create the "heads" of the lollipops with colors based on pathogenicity
ax.scatter(
    df_max_patho['position'], 
    df_max_patho['pathogenicity_score'], 
    c=df_max_patho['color'], 
    s=25, 
    zorder=3
)

# ============ 5. Customize the Plot ============ 
ax.set_title("Maximum Pathogenicity Score at Each Position in MED12", pad=20)
ax.set_xlabel("Amino Acid Position")
ax.set_ylabel("Max Pathogenicity Score")

# Set axis limits
ax.set_xlim(0, df_mutations['position'].max() + 50)
ax.set_ylim(0, 1.1)

# Add horizontal lines for pathogenicity thresholds
ax.axhline(0.7, ls="--", lw=1, color="#D73027", label="Pathogenic Threshold (0.7)")
ax.axhline(0.3, ls="--", lw=1, color="#7570B3", label="Ambiguous Threshold (0.3)")

# Create a custom legend
from matplotlib.lines import Line2D
legend_elements = [
    Line2D([0], [0], marker='o', color='w', label='Likely Pathogenic', markerfacecolor='#D73027', markersize=10),
    Line2D([0], [0], marker='o', color='w', label='Ambiguous', markerfacecolor='#7570B3', markersize=10),
    Line2D([0], [0], marker='o', color='w', label='Likely Benign', markerfacecolor='#1B9E77', markersize=10)
]
ax.legend(handles=legend_elements, loc='upper right', frameon=True)

plt.tight_layout()

# ============ 6. Save and Show the Plot ============ 
try:
    plt.savefig("MED12_Lollipop_Max_Pathogenicity.png", dpi=300)
    plt.savefig("MED12_Lollipop_Max_Pathogenicity.pdf", format='pdf')
    print("Lollipop plot saved as MED12_Lollipop_Max_Pathogenicity.png and .pdf")
except Exception as e:
    print(f"Error saving plot: {e}")

plt.show()
