import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import os

# --- Setup ---
# Get the directory where the script is located
script_dir = os.path.dirname(os.path.abspath(__file__))

# Define file paths
master_file = os.path.join(script_dir, '..', 'MED12_master_annotations.csv')
output_png = os.path.join(script_dir, 'ClinVar_vs_AlphaMissense_Scores_v2.png')
output_pdf = os.path.join(script_dir, 'ClinVar_vs_AlphaMissense_Scores_v2.pdf')

# --- Main Plotting Function ---
def create_publication_plot(data_path):
    try:
        df = pd.read_csv(data_path)
    except FileNotFoundError:
        print(f"Error: Master file not found at {data_path}")
        return

    # --- Data Preparation ---
    annotated_df = df[df['clinvar_significance'] != 'N/A'].copy()
    annotated_df['pathogenicity_score'] = pd.to_numeric(annotated_df['pathogenicity_score'], errors='coerce')
    d100i_score = df[(df['position'] == 100) & (df['aa1'] == 'D') & (df['aa2'] == 'I')]['pathogenicity_score'].iloc[0]

    # --- Plotting Aesthetics (for publication quality) ---
    plt.style.use('seaborn-v0_8-whitegrid')
    try:
        plt.rcParams['font.family'] = 'Arial' # Use a clean, standard font
    except:
        print("Arial font not found, using default.")
    plt.rcParams['axes.labelweight'] = 'bold'
    
    fig, ax = plt.subplots(figsize=(10, 8))

    # Define a professional color palette
    palette = {
        'Likely pathogenic': '#d62728', # Muted Red
        'Conflicting': '#ff7f0e',       # Muted Orange
        'Uncertain significance': '#1f77b4'  # Muted Blue
    }

    # --- Plotting Core Elements ---
    # 1. Boxplot
    sns.boxplot(
        x='clinvar_significance',
        y='pathogenicity_score',
        data=annotated_df,
        ax=ax,
        order=['Likely pathogenic', 'Conflicting', 'Uncertain significance'],
        palette=palette,
        width=0.5,
        boxprops=dict(alpha=.7),
        whiskerprops=dict(linestyle='-', color='.2'),
        capprops=dict(color='.2'),
        medianprops=dict(color='black', linewidth=2)
    )
    
    # 2. Strip plot for individual points
    sns.stripplot(
        x='clinvar_significance',
        y='pathogenicity_score',
        data=annotated_df,
        ax=ax,
        order=['Likely pathogenic', 'Conflicting', 'Uncertain significance'],
        color='black',
        alpha=0.6,
        jitter=0.15,
        size=6
    )

    # 3. Horizontal line for D100I score (THE KEY CHANGE)
    ax.axhline(
        y=d100i_score, 
        color='#e377c2', # A distinct pink/purple color
        linestyle='--',
        linewidth=2, 
        label=f'D100I Score ({d100i_score:.4f})'
    )

    # --- Final Touches ---
    ax.set_title('MED12: AlphaMissense Score vs. ClinVar Classification', fontsize=18, fontweight='bold', pad=20)
    ax.set_xlabel('ClinVar Clinical Significance', fontsize=14)
    ax.set_ylabel('AlphaMissense Pathogenicity Score', fontsize=14)
    ax.tick_params(axis='both', which='major', labelsize=12)
    ax.set_ylim(-0.05, 1.05)
    
    # Rotate x-axis labels slightly for better fit
    plt.setp(ax.get_xticklabels(), rotation=8, ha='right')

    # Improve legend
    ax.legend(fontsize=12, frameon=True, facecolor='white', framealpha=0.9, loc='upper left')

    # Remove top and right spines for a cleaner look
    sns.despine()

    plt.tight_layout()

    # --- Save Files ---
    try:
        plt.savefig(output_png, dpi=300)
        plt.savefig(output_pdf)
        print(f"Successfully created and saved new plots to:\n- {os.path.basename(output_png)}\n- {os.path.basename(output_pdf)}")
    except Exception as e:
        print(f"Error saving plot: {e}")

# --- Execution ---
if __name__ == "__main__":
    create_publication_plot(master_file)