
# PyMOL Script: visualize_pathogenicity_v2.pml
# ---------------------------------------------
# This is a revised script that uses absolute paths and removes inline comments to prevent errors.

# --- 1. Setup ---
# Use the full, absolute path to load the PDB file.
# NOTE: Please ensure you have downloaded the PDB file to this exact path.
load E:/MED12/AF-Q93074-2-F1-model_v6.pdb

hide everything
show cartoon

# --- 2. Data Loading and Processing ---

python
import csv

# Use the full, absolute path to the CSV file.
csv_path = 'E:/MED12/med12_average_pathogenicity_by_position.csv'

try:
    with open(csv_path, 'r') as f:
        reader = csv.reader(f)
        next(reader) # Skip header
        for row in reader:
            position = int(row[0])
            score = float(row[1])
            # Store the score in the b-factor field for the corresponding residue
            cmd.alter(f'resi {position}', f'b={score}')
    print(f"Successfully loaded scores from {csv_path}")
except FileNotFoundError:
    print(f"ERROR: Data file not found at {csv_path}. Please ensure the file exists.")

python end

# --- 3. Visualization ---

# Color the protein based on the b-factor scores.
# The range is set from 0.5 to 1.0 to enhance the contrast for high-pathogenicity regions.
spectrum b, blue_white_red, minimum=0.5, maximum=1.0

# Highlight the critical D100 residue
select d100, resi 100
show spheres, d100
color magenta, d100

# --- 4. Final Touches ---

bg_color white
set cartoon_fancy_helices, 1

# Set spec_reflect on its own line
set spec_reflect, 0

# Zoom in on the area around D100
zoom resi 90-110, complete=1, buffer=10

# --- 5. Save Image ---

print("Generating image... This may take a moment.")

# Set image dimensions (ray command)
ray 1200, 1200

# Save the PNG image to an absolute path
png E:/MED12/med12_pathogenicity_map_v2.png, dpi=300

print("Done! Image saved as E:/MED12/med12_pathogenicity_map_v2.png")
