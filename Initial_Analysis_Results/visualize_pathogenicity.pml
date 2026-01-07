
# PyMOL Script: visualize_pathogenicity.pml
# ---------------------------------------------
# This script visualizes the average pathogenicity scores on the MED12 structure.

# --- 1. Setup ---
# Fetch the protein structure and set a clean view
load AF-Q93074-F1-model_v4.pdb
hide everything
show cartoon

# --- 2. Data Loading and Processing ---
# This block will read our CSV data and store it in PyMOL

# Initialize an empty dictionary to hold our scores: {position: score}
patho_scores = {}

# Use a python block to read the CSV file
python
import csv
with open('med12_average_pathogenicity_by_position.csv', 'r') as f:
    reader = csv.reader(f)
    next(reader) # Skip the header row
    for row in reader:
        position = int(row[0])
        score = float(row[1])
        # In PyMOL, b-factor is a good place to store custom numeric data
        cmd.alter(f'resi {position}', f'b={score}')
python end

print("Successfully loaded pathogenicity scores into the b-factor field.")

# --- 3. Visualization ---

# Color the protein using a spectrum based on the scores we just loaded.
# blue_white_red is a good gradient: Blue (low score) -> White (mid) -> Red (high score)
# You can adjust the min/max range to fine-tune the color contrast.
spectrum b, blue_white_red, minimum=0.5, maximum=1.0

# Highlight the critical D100 residue
select d100, resi 100
show spheres, d100
color magenta, d100

# --- 4. Final Touches ---

# Set a nice background color and orientation
bg_color white
set cartoon_fancy_helices, 1
set spec_reflect, 0 # Dull the surface to make colors clearer

# Zoom in on the area around D100
zoom resi 90-110, complete=1, buffer=10

# --- 5. Save Image ---

# Generate a high-quality ray-traced image
print("Generating image... This may take a moment.")
ray 1200, 1200 # Set image dimensions (width, height)
png med12_pathogenicity_map.png, dpi=300 # Save the image

print("Done! Image saved as med12_pathogenicity_map.png")
