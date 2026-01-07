
# PyMOL Script: visualize_confidence.pml
# ---------------------------------------------
# This script visualizes the AlphaFold model confidence (pLDDT scores)
# on the MED12 structure, highlighting the low-confidence nature of the D100 region.

# --- 1. Setup ---
# Use the full, absolute path to the PDB file.
load E:/MED12/AF-Q93074-2-F1-model_v6.pdb

hide everything
show cartoon

# --- 2. Visualization based on Confidence (pLDDT) ---

# The pLDDT scores are already stored in the B-factor column of the AlphaFold PDB file.
# We can directly use the `spectrum` command on the `b` property.
# The color scheme blue-cyan-green-yellow-orange-red is a standard for confidence scores,
# where blue is high confidence (>90) and yellow/orange/red are low confidence (<70).

spectrum b, blue_cyan_green_yellow_orange_red

# --- 3. Highlight the D100 residue ---

# Select and show the D100 residue so we can see where it is on the confidence map.
select d100, resi 100
show spheres, d100
color magenta, d100

# --- 4. Final Touches ---

bg_color white
set cartoon_fancy_helices, 1
set spec_reflect, 0

# Center the view on the D100 residue and zoom in.
zoom resi 100, complete=1, buffer=15

# --- 5. Save Image ---

print("Generating confidence map image... This may take a moment.")

# Set image dimensions
ray 1200, 1200

# Save the image to an absolute path with a new name
png E:/MED12/med12_confidence_map.png, dpi=300

print("Done! Image saved as E:/MED12/med12_confidence_map.png")
