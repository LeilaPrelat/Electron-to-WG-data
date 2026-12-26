#!/bin/bash

# Generate potential data and plot V0(theta) curves for several fixed b values.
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
z0_norm_w=$(echo "$h_norm_w * 1.001" | bc) # z0 close to h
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

# Step 1: Get normalization factor, absolute value of first V
normalization_factor=$(./e.out "$wp_norm_w" "$d_norm_w" "$h_norm_w" "$Np" "$epsilon" "0" "0" "1" "$z0_norm_w" "$z0_norm_w" "2" | \
awk 'NR==1 { print ($2 < 0) ? -$2 : $2 }')

echo "Normalization factor: $normalization_factor"

# Step 2: Run e.out to create normalized potential data
./e.out "$wp_norm_w" "$d_norm_w" "$h_norm_w" "$Np" "$epsilon" "$x0_norm_w" "$x1_norm_w" "$nx" "$z0_norm_w" "$z1_norm_w" "$nz" | \
awk -v factor="$normalization_factor" 'BEGIN { print "# z/w V/V0" } { printf "%s %.10f\n", $1, $2 / factor }' > "${base_dir}/${filename_potential}"

echo "Potential data saved to ${base_dir}/${filename_potential}"

# Step 3: Check Python script exists
PYTHON_SCRIPT="plot_V0_theta_curves_for_fixed_b.py"
if [ ! -f "$PYTHON_SCRIPT" ]; then
    echo "Error: $PYTHON_SCRIPT not found in the current directory."
    exit 1
fi

# Step 4: Run Python script with all required parameters
echo "Running Python script with input parameters:"
echo "w=$w, wp_norm_w=$wp_norm_w, d_norm_w=$d_norm_w, h_norm_w=$h_norm_w, x0_norm_w=$x0_norm_w, Ee_electron_keV=$Ee_electron_keV, b_values_nm=$b_values_nm"

python3 "$PYTHON_SCRIPT" "$w" "$wp_norm_w" "$d_norm_w" "$h_norm_w" "$x0_norm_w" "$Ee_electron_keV" "$b_values_nm"

echo "All steps completed."
