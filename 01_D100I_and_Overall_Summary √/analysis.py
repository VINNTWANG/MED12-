
import pandas as pd
import sys
import os

# --- Setup ---
# Get the directory where the script is located
script_dir = os.path.dirname(os.path.abspath(__file__))

# Define file paths relative to the script's location
master_file = os.path.join(script_dir, '..', 'MED12_master_annotations.csv')
output_file = os.path.join(script_dir, 'summary_output.txt')

# --- Main Analysis Function ---
def analyze_master_file(data_path, result_path):
    # Redirect stdout to the output file
    original_stdout = sys.stdout
    with open(result_path, 'w', encoding='utf-8') as f:
        sys.stdout = f

        print("--- MED12 Master Annotation File Analysis ---")
        print("="*40)

        # Load the data
        try:
            df = pd.read_csv(data_path)
            print(f"Successfully loaded {os.path.basename(data_path)} with {len(df)} rows.\n")
        except FileNotFoundError:
            print(f"Error: Master file not found at {data_path}")
            sys.stdout = original_stdout # Restore stdout before exiting
            return

        # 1. Query for D100I mutation
        print("--- Analysis of D100I Mutation ---")
        d100i_variant = df[(df['position'] == 100) & (df['aa1'] == 'D') & (df['aa2'] == 'I')]

        if not d100i_variant.empty:
            print("Found D100I variant with the following details:")
            # Transpose for better readability
            print(d100i_variant.iloc[0].to_string())
        else:
            print("D100I variant not found in the dataset.")
        print("\n" + "="*40 + "\n")

        # 2. Overall ClinVar Significance Summary
        print("--- ClinVar Significance Summary ---")
        # Exclude 'N/A' for a cleaner summary of actual ClinVar entries
        clinvar_counts = df[df['clinvar_significance'] != 'N/A']['clinvar_significance'].value_counts()
        print("Counts of variants with ClinVar annotations:")
        print(clinvar_counts.to_string())
        print("\n" + "="*40 + "\n")

        # 3. AlphaMissense Score vs. ClinVar Significance
        print("--- AlphaMissense Score Statistics per ClinVar Category ---")
        # Filter for rows that have a ClinVar annotation
        annotated_df = df[df['clinvar_significance'] != 'N/A'].copy()
        
        # Ensure score is numeric
        annotated_df['pathogenicity_score'] = pd.to_numeric(annotated_df['pathogenicity_score'], errors='coerce')

        stats_by_clinvar = annotated_df.groupby('clinvar_significance')['pathogenicity_score'].describe()
        print("Descriptive statistics for AlphaMissense score, grouped by ClinVar classification:")
        print(stats_by_clinvar.to_string())
        print("\n" + "="*40)

    # Restore stdout
    sys.stdout = original_stdout
    print(f"Analysis complete. Results saved to {os.path.basename(result_path)}")

# --- Execution ---
if __name__ == "__main__":
    analyze_master_file(master_file, output_file)
