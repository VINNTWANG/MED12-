
# PyMOL Script: visualize_pathogenicity_v3_publication.pml
# -----------------------------------------------------------
# Publication-quality visualization of pathogenicity scores.

# --- 1. Setup ---
# Load the PDB file with the correct, user-verified name
load E:/MED12/AF-Q93074-2-F1-model_v6.pdb

# --- 2. Data Loading ---
python
import csv
csv_path = 'E:/MED12/med12_average_pathogenicity_by_position.csv'
try:
    with open(csv_path, 'r') as f:
        reader = csv.reader(f)
        next(reader) # Skip header
        for row in reader:
            cmd.alter(f'resi {row[0]}', f'b={row[1]}')
    print(f"Successfully loaded scores from {csv_path}")
except FileNotFoundError:
    print(f"ERROR: Data file not found at {csv_path}.")
python end

# --- 3. Aesthetics and Styling (Publication Quality) ---

# Set a clean background and view
bg_color white
hide everything
show cartoon

# Improve the quality of the cartoon representation
set cartoon_smooth_loops, 1
set cartoon_fancy_helices, 1

# Set lighting and material properties for a professional look
set ambient, 0.4
set spec_reflect, 0.5
set spec_power, 50
set shininess, 50
set ray_shadows, on

# --- 4. Visualization ---

# Color the protein by pathogenicity score stored in the b-factor
# The range is set from 0.5 (blue) to 1.0 (red) to highlight pathogenic regions.
spectrum b, blue_white_red, minimum=0.5, maximum=1.0

# Highlight the critical D100 residue
select d100, resi 100
show spheres, d100
color magenta, d100

# Set a good view, centered on D100
zoom resi 100, complete=1, buffer=15

# --- 5. Render and Save ---

# Use anti-aliasing for smoother edges
set antialias, 2

# Ray trace for high-quality rendering
print("Generating publication-quality pathogenicity map...")
ray 1600, 1600

# Save the final image
png E:/MED12/med12_pathogenicity_map_v3_publication.png, dpi=600

print("Done! Publication-quality image saved as E:/MED12/med12_pathogenicity_map_v3_publication.png")
