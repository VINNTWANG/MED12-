import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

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
    'pathogenicity score': 'pathogenicity_score'
}, inplace=True)

# ============ 2. Prepare for Plotting ============ 
# Set publication-ready style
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

# Extract data for plotting
x = df_mutations['position']
y = df_mutations['pathogenicity_score']

# ============ 3. Create Hexbin Plot ============ 
fig, ax = plt.subplots(figsize=(14, 8))

# Use a logarithmic color scale to handle large variations in density
# The `bins='log'` argument in hexbin is crucial here.
gridsize = 100 # Controls the number of hexagons in the x-direction
hb = ax.hexbin(x, y, gridsize=gridsize, bins='log', cmap='viridis')

# ============ 4. Customize the Plot ============ 
ax.set_title("Density of MED12 Variants by Position and Pathogenicity Score", pad=20)
ax.set_xlabel("Amino Acid Position")
ax.set_ylabel("AlphaMissense Pathogenicity Score")

# Set axis limits
ax.set_xlim(0, df_mutations['position'].max() + 50)
ax.set_ylim(0, 1.05)

# Add a color bar to show the density scale
cb = fig.colorbar(hb, ax=ax)
cb.set_label('log10(Number of Variants)')

# Add horizontal lines for pathogenicity thresholds
ax.axhline(0.7, ls="--", lw=1.5, color="red", label="Pathogenic Threshold (0.7)")
ax.axhline(0.3, ls="--", lw=1.5, color="orange", label="Benign Threshold (0.3)")

ax.legend(loc='upper right', frameon=False)

# Use a white background
ax.set_facecolor('white')
fig.patch.set_facecolor('white')

plt.tight_layout()

# ============ 5. Save and Show the Plot ============ 
try:
    plt.savefig("MED12_Hexbin_Density_Plot.png", dpi=300)
    plt.savefig("MED12_Hexbin_Density_Plot.pdf", format='pdf')
    print("Hexbin plot saved as MED12_Hexbin_Density_Plot.png and .pdf")
except Exception as e:
    print(f"Error saving plot: {e}")

plt.show()