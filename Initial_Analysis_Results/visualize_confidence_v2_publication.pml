
# PyMOL Script: visualize_confidence_v2_publication.pml
# -----------------------------------------------------------
# Publication-quality visualization of AlphaFold pLDDT confidence scores.

# --- 1. Setup ---
# Load the PDB file with the correct, user-verified name
load E:/MED12/AF-Q93074-2-F1-model_v6.pdb

# --- 2. Aesthetics and Styling (Publication Quality) ---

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

# --- 3. Visualization ---

# The pLDDT scores are in the b-factor column. We color by this.
# This color scheme matches the standard AlphaFold confidence colors.
spectrum b, blue_cyan_green_yellow_orange_red

# Highlight the critical D100 residue
select d100, resi 100
show spheres, d100
color magenta, d100

# Set a good view, centered on D100
zoom resi 100, complete=1, buffer=15

# --- 4. Render and Save ---

# Use anti-aliasing for smoother edges
set antialias, 2

# Ray trace for high-quality rendering
print("Generating publication-quality confidence map...")
ray 1600, 1600

# Save the final image
png E:/MED12/med12_confidence_map_v2_publication.png, dpi=600

print("Done! Publication-quality image saved as E:/MED12/med12_confidence_map_v2_publication.png")
