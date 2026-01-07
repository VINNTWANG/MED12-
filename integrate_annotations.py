import pandas as pd

def integrate_data(alphamissense_file, clinvar_file, output_file):
    """
    Integrates AlphaMissense prediction data with ClinVar clinical annotations.
    """
    try:
        # --- AlphaMissense Data Loading and Cleaning ---
        # Define the correct column names, as the file's header is commented out
        am_column_names = [
            'uniprot_acc', 'entry_name', 'gene_name', 'ensembl_id', 
            'protein_variant', 'is_snv', 'aa1', 'position', 'aa2', 
            'pathogenicity_score', 'pathogenicity_class'
        ]
        
        # Read the TSV, specifying no header and providing our own column names
        am_df = pd.read_csv(
            alphamissense_file, 
            sep='\t', 
            comment='#', 
            header=None, 
            names=am_column_names
        )

        # --- ClinVar Data Loading and Cleaning ---
        cv_df = pd.read_csv(clinvar_file)

        # --- Data Preparation for Merging ---
        # 1. Prepare AlphaMissense DataFrame key
        # The 'protein_variant' column (e.g., p.Ala2Cys) is our key.
        # We create a clean key by stripping the 'p.' prefix.
        am_df['merge_key'] = am_df['protein_variant'].str.replace('p.', '', regex=False)

        # 2. Prepare ClinVar DataFrame key
        cv_df = cv_df[cv_df['name'].str.startswith('p.')].copy()
        cv_df['merge_key'] = cv_df['name'].str.replace('p.', '', regex=False)
        
        cv_df.rename(columns={
            'clinical_significance': 'clinvar_significance',
            'condition': 'clinvar_condition'
        }, inplace=True)

        # --- Merging ---
        master_df = pd.merge(
            am_df, 
            cv_df[['merge_key', 'clinvar_significance', 'clinvar_condition']], 
            on='merge_key', 
            how='left'
        )

        # Fill NaN values for non-matching rows
        master_df['clinvar_significance'].fillna('N/A', inplace=True)
        master_df['clinvar_condition'].fillna('N/A', inplace=True)
        
        master_df.drop(columns=['merge_key'], inplace=True)

        # --- Save Output ---
        master_df.to_csv(output_file, index=False)
        
        print(f"Successfully integrated data and saved to {output_file}")
        num_annotated = len(master_df[master_df['clinvar_significance'] != 'N/A'])
        print(f"Found and annotated {num_annotated} variants with ClinVar data.")

    except FileNotFoundError as e:
        print(f"Error: Input file not found. {e}")
    except Exception as e:
        print(f"An error occurred: {e}")

# --- Main Execution ---
if __name__ == "__main__":
    alphamissense_input = 'AlphaMissense-Search-Q93074.tsv'
    clinvar_input = 'clinvar_variants.csv'
    master_output = 'MED12_master_annotations.csv'
    
    integrate_data(alphamissense_input, clinvar_input, master_output)
