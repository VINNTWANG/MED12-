
'''
This script calculates the average pathogenicity score for position 100 and compares it to the global average for the entire MED12 protein.
'''
import pandas as pd

# Define column names manually, based on the file's commented header
header = "Uniprot ACC\tEntry name\tGene name\tEnsemble id\tprotein variant\tis_snv\ta.a.1\tposition\ta.a.2\tpathogenicity score\tpathogenicity class"
column_names = [name.strip() for name in header.split('\t')]

try:
    # Load the data, skip the commented header, and assign the column names
    df = pd.read_csv('AlphaMissense-Search-Q93074.tsv', sep='\t', comment='#', names=column_names)
    print("File loaded successfully.")
    
    # Calculate the average score for position 100
    pos_100_scores = df[df['position'] == 100]['pathogenicity score']
    avg_score_pos_100 = pos_100_scores.mean()
    
    # Calculate the global average score for the entire protein
    global_avg_score = df['pathogenicity score'].mean()
    
    print(f"\nAverage pathogenicity score for position 100: {avg_score_pos_100:.4f}")
    print(f"Global average pathogenicity score for MED12: {global_avg_score:.4f}")
    
    # Calculate and print the fold difference
    if global_avg_score > 0:
        fold_difference = avg_score_pos_100 / global_avg_score
        print(f"\nPosition 100 is {fold_difference:.2f} times more sensitive to mutation than the average residue in the protein.")

except Exception as e:
    print(f"An error occurred: {e}")
