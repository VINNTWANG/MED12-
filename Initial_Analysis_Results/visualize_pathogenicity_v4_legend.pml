
# PyMOL Script: visualize_pathogenicity_v4_legend.pml
# -----------------------------------------------------------
# Publication-quality visualization with a built-in legend.

# --- 1. Setup & Data Loading ---

# Load the PDB file
load E:/MED12/AF-Q93074-2-F1-model_v6.pdb

# Load the pathogenicity data into b-factors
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

# --- 2. Aesthetics and Styling ---

bg_color white
hide everything
show cartoon
set cartoon_smooth_loops, 1
set cartoon_fancy_helices, 1
set ambient, 0.4
set spec_reflect, 0.5
set spec_power, 50
set shininess, 50
set ray_shadows, on
set antialias, 2

# --- 3. Visualization ---

# Color the protein by pathogenicity score
spectrum b, blue_white_red, minimum=0.5, maximum=1.0

# Highlight the D100 residue
select d100, resi 100
show spheres, d100
color magenta, d100

# Set a good view
zoom resi 100, complete=1, buffer=15

# --- 4. Create Legend using CGO ---

python
from pymol.cgo import *
from pymol import cmd

# Define the position for the legend (top right corner)
x_pos = 0.80
y_pos = 0.95

# Define legend properties
font_size = 16.0
box_size = 0.03
line_height = 0.05

# Create a list to hold all CGO objects for the legend
legend = []

# Set to Ortho mode for 2D drawing on screen
legend.extend([BEGIN, LINES, COLOR, 0.0, 0.0, 0.0])

# Title
cgo_text(legend, ORTHO, [x_pos, y_pos, 0], 'Avg. Pathogenicity', size=font_size+2, color=[0,0,0])
y_pos -= line_height * 1.5

# Magenta swatch for D100
legend.extend([COLOR, 1.0, 0.0, 1.0]) # Magenta
legend.extend([BEGIN, TRIANGLE_STRIP, VERTEX, x_pos, y_pos, 0, VERTEX, x_pos + box_size, y_pos, 0, VERTEX, x_pos, y_pos - box_size, 0, VERTEX, x_pos + box_size, y_pos - box_size, 0, END])
cgo_text(legend, ORTHO, [x_pos + box_size + 0.01, y_pos - 0.015, 0], 'D100 Residue', size=font_size, color=[0,0,0])
y_pos -= line_height

# Red swatch for High Pathogenicity
legend.extend([COLOR, 1.0, 0.0, 0.0]) # Red
legend.extend([BEGIN, TRIANGLE_STRIP, VERTEX, x_pos, y_pos, 0, VERTEX, x_pos + box_size, y_pos, 0, VERTEX, x_pos, y_pos - box_size, 0, VERTEX, x_pos + box_size, y_pos - box_size, 0, END])
cgo_text(legend, ORTHO, [x_pos + box_size + 0.01, y_pos - 0.015, 0], '1.0 (High)', size=font_size, color=[0,0,0])
y_pos -= line_height

# White swatch
legend.extend([COLOR, 0.9, 0.9, 0.9]) # Light Grey for White
legend.extend([BEGIN, TRIANGLE_STRIP, VERTEX, x_pos, y_pos, 0, VERTEX, x_pos + box_size, y_pos, 0, VERTEX, x_pos, y_pos - box_size, 0, VERTEX, x_pos + box_size, y_pos - box_size, 0, END])
cgo_text(legend, ORTHO, [x_pos + box_size + 0.01, y_pos - 0.015, 0], '0.75', size=font_size, color=[0,0,0])
y_pos -= line_height

# Blue swatch for Low Pathogenicity
legend.extend([COLOR, 0.0, 0.0, 1.0]) # Blue
legend.extend([BEGIN, TRIANGLE_STRIP, VERTEX, x_pos, y_pos, 0, VERTEX, x_pos + box_size, y_pos, 0, VERTEX, x_pos, y_pos - box_size, 0, VERTEX, x_pos + box_size, y_pos - box_size, 0, END])
cgo_text(legend, ORTHO, [x_pos + box_size + 0.01, y_pos - 0.015, 0], '0.5 (Low)', size=font_size, color=[0,0,0])

# Load the CGO object into PyMOL
cmd.load_cgo(legend, 'legend', 1)

python end

# --- 5. Render and Save ---

# Ray trace for high-quality rendering
print("Generating final image with legend...")
ray 1600, 1600

# Save the final image
png E:/MED12/med12_pathogenicity_map_v4_publication.png, dpi=600

print("Done! Final image with legend saved as E:/MED12/med12_pathogenicity_map_v4_publication.png")
