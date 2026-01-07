
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

# ============ 1. Load Data ============ 
try:
    df_mutations = pd.read_csv("AlphaMissense-Search-Q93074.tsv", sep="\t")
    # Clean up column names: remove '#' from the first column and strip whitespace
    df_mutations.rename(columns={df_mutations.columns[0]: df_mutations.columns[0].lstrip('# ')}, inplace=True)
    df_mutations.columns = df_mutations.columns.str.strip()
    df_domains = pd.read_csv("MED12_domains_Klatt2020_complete (1).csv")
except FileNotFoundError as e:
    print(f"Error: Data file not found. {e}")
    exit()

# Rename columns for clarity
df_mutations.rename(columns={
    'pathogenicity score': 'pathogenicity_score',
    'pathogenicity class': 'pathogenicity_class'
}, inplace=True)

# ============ 2. Map Mutations to Domains ============ 
# Function to assign a domain to each mutation based on its position
def assign_domain(position, domains_df):
    for _, domain in domains_df.iterrows():
        if domain['Start_AA'] <= position <= domain['End_AA']:
            return domain['Domain / Region']
    return 'Inter-domain'

# Apply the function to create a new 'domain' column
df_mutations['domain'] = df_mutations['position'].apply(assign_domain, args=(df_domains,))

# ============ 3. Prepare for Plotting ============ 
# Set publication-ready style for the plot
plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 12,
    "axes.linewidth": 1.5,
    "axes.titlesize": 16,
    "axes.labelsize": 14,
    "xtick.labelsize": 12,
    "ytick.labelsize": 12,
    "legend.fontsize": 12,
    "figure.dpi": 300,
})
sns.set_style("whitegrid")

# Define a color palette for domains
domain_order = df_domains['Domain / Region'].tolist() + ['Inter-domain']
palette = sns.color_palette("viridis", n_colors=len(domain_order))
domain_palette = dict(zip(domain_order, palette))


# ============ 4. Create Violin Plot ============ 
fig, ax = plt.subplots(figsize=(14, 8))

sns.violinplot(
    data=df_mutations,
    x='domain',
    y='pathogenicity_score',
    order=domain_order,
    palette=domain_palette,
    inner='quartile',  # Show quartiles inside the violins
    linewidth=1.5,
    ax=ax
)

# Add horizontal lines for pathogenicity thresholds
ax.axhline(0.7, ls="--", lw=1.5, color="#D73027", label="Pathogenic Threshold (0.7)")
ax.axhline(0.3, ls="--", lw=1.5, color="#1B9E77", label="Benign Threshold (0.3)")

# ============ 5. Customize the Plot ============ 
ax.set_title("Distribution of AlphaMissense Pathogenicity Scores by MED12 Domain", pad=20)
ax.set_xlabel("MED12 Functional Domain")
ax.set_ylabel("AlphaMissense Pathogenicity Score")

# Rotate x-axis labels for better readability
plt.xticks(rotation=45, ha='right')

# Add a legend
ax.legend(loc='upper right', frameon=False)

# Improve layout
plt.tight_layout()

# ============ 6. Save and Show the Plot ============ 
try:
    plt.savefig("MED12_Domain_Pathogenicity_Violin.png", dpi=300)
    plt.savefig("MED12_Domain_Pathogenicity_Violin.pdf", format='pdf')
    print("Violin plot saved as MED12_Domain_Pathogenicity_Violin.png and .pdf")
except Exception as e:
    print(f"Error saving plot: {e}")

plt.show()
