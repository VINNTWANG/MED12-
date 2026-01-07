
'''
This script investigates the presence of position 100 in the AlphaMissense data, v2.
This version manually assigns the correct column headers to fix the KeyError.
'''
import pandas as pd

# Define column names manually, based on the file's commented header
header = "Uniprot ACC\tEntry name\tGene name\tEnsemble id\tprotein variant\tis_snv\ta.a.1\tposition\ta.a.2\tpathogenicity score\tpathogenicity class"
column_names = [name.strip() for name in header.split('\t')]

try:
    # Load the data, skip the commented header, and assign the column names
    df = pd.read_csv('AlphaMissense-Search-Q93074.tsv', sep='\t', comment='#', names=column_names)
    print("File loaded successfully with correct column names.")
    
    # Filter for position 100. The column should now be correctly named.
    pos_100_data = df[df['position'] == 100]
    
    # Check if any data was found
    if not pos_100_data.empty:
        print("\nData for position 100 found:")
        # Print all found rows for position 100
        print(pos_100_data.to_string())
    else:
        print("\nNo data found for position 100 in the dataframe.")

except Exception as e:
    print(f"An error occurred: {e}")
