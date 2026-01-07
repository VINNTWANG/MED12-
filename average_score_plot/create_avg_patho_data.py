
'''
This script creates the med12_average_pathogenicity_by_position.csv file required for PyMOL visualization.
'''
import pandas as pd

# Define column names manually
header = "Uniprot ACC\tEntry name\tGene name\tEnsemble id\tprotein variant\tis_snv\ta.a.1\tposition\ta.a.2\tpathogenicity score\tpathogenicity class"
column_names = [name.strip() for name in header.split('\t')]

output_filename = 'med12_average_pathogenicity_by_position.csv'

try:
    # Load the raw data
    df = pd.read_csv('AlphaMissense-Search-Q93074.tsv', sep='\t', comment='#', names=column_names)
    print("File loaded successfully.")
    
    # Group by position and calculate the mean pathogenicity score
    average_scores = df.groupby('position')['pathogenicity score'].mean().reset_index()
    average_scores.columns = ['position', 'average_pathogenicity_score']
    
    # Save the results to the CSV file
    average_scores.to_csv(output_filename, index=False)
    print(f"Successfully created {output_filename}")

except Exception as e:
    print(f"An error occurred: {e}")

