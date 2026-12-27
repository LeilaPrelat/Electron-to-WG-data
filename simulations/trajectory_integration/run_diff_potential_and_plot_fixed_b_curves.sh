#!/bin/bash

# Generate potential data normalized by V1 - V0 and plot theta curves for fixed b.
# The Python script plots:
#   dashed lines: without image force
#   solid lines : with image force

# --- Settings ---
w=500 ## nm
wp_norm_w=0.5
d_norm_w=0.2
h_norm_w=0.6
Np=400
x0_norm_w=0.0 # Options: 0.0, 0.2, 0.4, 0.6, relative to the width of the middle waveguide
x1_norm_w=$x0_norm_w
z0_norm_w=$(echo "$h_norm_w * 1.001" | bc -l) # z0 close to h
z1_norm_w=$(echo "$z0_norm_w + 4000 / $w" | bc -l)
nz=200
nx=1
epsilon=9 ## DC of sapphire for the voltage of the waveguides
Ee_electron_keV=100

# Fixed b values to plot, in nm.
b_values_nm="10,50,100"

# Input and output paths
base_dir="potential_data"
mkdir -p "$base_dir"

# Build output filename
filename_potential="potential_wp${wp_norm_w}_d${d_norm_w}_h${h_norm_w}_N${Np}_xe${x0_norm_w}.txt"

# Step 1: Compute normalization factor for phi/(V1 - V0)
# Evaluate the potential close to the central gate and close to one side gate.
# Delta phi = phi_side - phi_central corresponds to the internal gate-voltage difference.

phi_central=$(./e.out "$wp_norm_w" "$d_norm_w" "$h_norm_w" "$Np" "$epsilon" \
"0" "0" "1" "$z0_norm_w" "$z0_norm_w" "2" | \
awk 'NR==1 {print $2}')

x_side_norm_w=$(echo "0.5 + $d_norm_w + 0.5*$wp_norm_w" | bc -l)

phi_side=$(./e.out "$wp_norm_w" "$d_norm_w" "$h_norm_w" "$Np" "$epsilon" \
"$x_side_norm_w" "$x_side_norm_w" "1" "$z0_norm_w" "$z0_norm_w" "2" | \
awk 'NR==1 {print $2}')

normalization_factor=$(echo "$phi_side - $phi_central" | bc -l)

echo "phi_central = $phi_central"
echo "phi_side    = $phi_side"
echo "Normalization factor phi_side - phi_central = $normalization_factor"

# Step 2: Run e.out to create potential data normalized by V1 - V0
./e.out "$wp_norm_w" "$d_norm_w" "$h_norm_w" "$Np" "$epsilon" \
"$x0_norm_w" "$x1_norm_w" "$nx" "$z0_norm_w" "$z1_norm_w" "$nz" | \
awk -v factor="$normalization_factor" \
'BEGIN { print "# z/w phi/(V1-V0)" } { printf "%s %.10f\n", $1, $2 / factor }' \
> "${base_dir}/${filename_potential}"

echo "Potential data normalized by V1 - V0 saved to ${base_dir}/${filename_potential}"

# Step 3: Check Python script exists
PYTHON_SCRIPT="postprocessing/plot_Fig3c_diff_potential_theta_curves_for_fixed_b.py"
if [ ! -f "$PYTHON_SCRIPT" ]; then
    echo "Error: $PYTHON_SCRIPT not found in the current directory."
    exit 1
fi

# Step 4: Run Python script with all required parameters
echo "Running Python script with input parameters:"
echo "w=$w, wp_norm_w=$wp_norm_w, d_norm_w=$d_norm_w, h_norm_w=$h_norm_w, x0_norm_w=$x0_norm_w, Ee_electron_keV=$Ee_electron_keV, b_values_nm=$b_values_nm"

python3 "$PYTHON_SCRIPT" "$w" "$wp_norm_w" "$d_norm_w" "$h_norm_w" "$x0_norm_w" "$Ee_electron_keV" "$b_values_nm"

echo "All steps completed."
