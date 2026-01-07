load ../AF-Q93074-2-F1-model_v6.pdb

# Basic visualization
show cartoon
color lightblue

# Highlight position 100
select pos100, resi 100
show spheres, pos100
color red, pos100

# Zoom in on position 100
zoom pos100, 20

# Introduce the D100I mutation
wizard mutagenesis
refresh_wizard
select resi 100
get_wizard().set_mode("Isoleucine")
get_wizard().apply()

# Color the mutated residue
color yellow, resn ILE and resi 100

# Show side chains of surrounding residues
select surrounding, byres pos100 around 5
show sticks, surrounding

# Label the mutated residue
label name I and resi 100, "D100I"

print("PyMOL script to visualize D100I mutation created as visualize_D100I.pml")
