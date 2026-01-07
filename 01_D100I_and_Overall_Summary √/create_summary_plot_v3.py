import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import os

# --- Setup ---
# Get the directory where the script is located
script_dir = os.path.dirname(os.path.abspath(__file__))

# Define file paths
master_file = os.path.join(script_dir, '..', 'MED12_master_annotations.csv')
output_png = os.path.join(script_dir, 'ClinVar_vs_AlphaMissense_Scores_v3.png')
output_pdf = os.path.join(script_dir, 'ClinVar_vs_AlphaMissense_Scores_v3.pdf')

# --- Phenotype Categorization Function ---
def categorize_phenotype(condition):
    if not isinstance(condition, str):
        return 'Not Specified'
    condition = condition.lower()
    if 'fg syndrome' in condition:
        return 'FG Syndrome'
    if 'lujan' in condition:
        return 'Lujan Syndrome'
    if 'thoracic aortic' in condition:
        return 'Aortic Disorder'
    if 'epilepsy' in condition or 'intellectual disability' in condition:
        return 'Other Neuro/Dev. Disorder'
    if 'not provided' in condition or 'not specified' in condition:
        return 'Not Specified'
    return 'Other'

# --- Main Plotting Function ---
def create_faceted_plot(data_path):
    try:
        df = pd.read_csv(data_path)
    except FileNotFoundError:
        print(f"Error: Master file not found at {data_path}")
        return

    # --- Data Preparation ---
    # Filter for rows that have a ClinVar annotation
    annotated_df = df[df['clinvar_significance'] != 'N/A'].copy()
    annotated_df['pathogenicity_score'] = pd.to_numeric(annotated_df['pathogenicity_score'], errors='coerce')
    
    # Apply phenotype categorization
    annotated_df['phenotype_group'] = annotated_df['clinvar_condition'].apply(categorize_phenotype)

    # Get the D100I score
    d100i_row = df[(df['position'] == 100) & (df['aa1'] == 'D') & (df['aa2'] == 'I')]
    if not d100i_row.empty:
        d100i_score = d100i_row['pathogenicity_score'].iloc[0]
    else:
        print("D100I variant not found, cannot draw reference line.")
        d100i_score = None

    # --- Plotting Aesthetics ---
    plt.style.use('seaborn-v0_8-whitegrid')
    try:
        plt.rcParams['font.family'] = 'Arial'
    except RuntimeError:
        print("Arial font not found, using default.")
    
    fig, ax = plt.subplots(figsize=(12, 8))

    # --- Plotting Core Elements ---
    # Use stripplot to show individual points, colored by phenotype
    sns.stripplot(
        x='clinvar_significance',
        y='pathogenicity_score',
        hue='phenotype_group',
        data=annotated_df,
        ax=ax,
        order=['Likely pathogenic', 'Conflicting', 'Uncertain significance', 'Likely benign', 'Benign'],
        hue_order=['FG Syndrome', 'Other Neuro/Dev. Disorder', 'Aortic Disorder', 'Not Specified', 'Other'],
        dodge=True,
        size=8,
        alpha=0.8
    )

    # Add the horizontal line for the D100I score
    if d100i_score is not None:
        ax.axhline(
            y=d100i_score, 
            color='red', 
            linestyle='--',
            linewidth=2,
            label=f'D100I (FCD II) Score ({d100i_score:.4f})' # Updated label
        )

    # --- Final Touches ---
    ax.set_title('MED12: AlphaMissense Score vs. ClinVar Classification by Phenotype', fontsize=18, fontweight='bold', pad=20)
    ax.set_xlabel('ClinVar Clinical Significance', fontsize=14, fontweight='bold')
    ax.set_ylabel('AlphaMissense Pathogenicity Score', fontsize=14, fontweight='bold')
    ax.tick_params(axis='both', which='major', labelsize=12)
    ax.set_ylim(-0.05, 1.05)

    # Improve legend
    handles, labels = ax.get_legend_handles_labels()
    # The axhline label is now the last one
    ax.legend(handles=handles, labels=labels, title='Phenotype / Variant', bbox_to_anchor=(1.05, 1), loc='upper left', borderaxespad=0.)

    sns.despine()
    plt.tight_layout(rect=[0, 0, 0.85, 1]) # Adjust layout to make space for legend

    # --- Save Files ---
    try:
        plt.savefig(output_png, dpi=300)
        plt.savefig(output_pdf)
        print(f"Successfully created and saved new plots to:\n- {os.path.basename(output_png)}\n- {os.path.basename(output_pdf)}")
    except Exception as e:
        print(f"Error saving plot: {e}")

# --- Execution ---
if __name__ == "__main__":
    create_faceted_plot(master_file)