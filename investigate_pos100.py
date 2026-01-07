
'''
This script investigates the presence of position 100 in the AlphaMissense data.
'''
import pandas as pd

# Load the data, specifying tab separator and handling comments
try:
    df = pd.read_csv('AlphaMissense-Search-Q93074.tsv', sep='\t', comment='#')
    print("File loaded successfully.")
    
    # Filter for position 100
    pos_100_data = df[df['position'] == 100]
    
    # Check if any data was found
    if not pos_100_data.empty:
        print("Data for position 100 found:")
        print(pos_100_data.to_string())
    else:
        print("No data found for position 100 in the 'position' column.")
        
        # As a fallback, check if '100' exists anywhere in the file as a string in case of format issues
        with open('AlphaMissense-Search-Q93074.tsv', 'r') as f:
            lines_with_100 = [line for line in f if '100' in line]
            if lines_with_100:
                print("\nFound lines containing '100' (fallback search):")
                for line in lines_with_100[:10]: # Print first 10 matches
                    print(line.strip())
            else:
                print("\nFallback search also found no lines containing '100'.")

except Exception as e:
    print(f"An error occurred: {e}")
