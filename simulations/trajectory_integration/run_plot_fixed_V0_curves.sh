#!/bin/bash

# Plot b(theta) curves for several fixed voltages V0 (beam-averaging input, Fig. 4).
# The Python script plots:
#   dashed lines: without image force
#   solid lines : with image force
#   dots        : collision point (theta_c, b_th)
#
# By default the potential file that was used for Fig. 3c is REUSED, so both
# figures are computed from exactly the same potential. Set regenerate_potential=1
# to recompute it with e.out (same commands as run_potential_and_plot_fixed_b_curves.sh).

export LC_NUMERIC=C   # decimal points in printf/awk regardless of locale

# --- Settings (keep identical to run_potential_and_plot_fixed_b_curves.sh) ---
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

# Fixed voltages. Either explicit values in V, e.g. "0.2" or "0.05,0.1,0.2,0.5",
# or "theta:..." to pick, for each angle, the V0 that puts the central ray at
# b = b_ref_nm on the Fig. 3c curve (operating points of Fig. 3d).
V0_values="theta:0.6,1.0,1.5,2.0"
V0_values="0.1,0.2,0.3,0.4"
b_ref_nm=50

regenerate_potential=1   # 0 = reuse existing potential file, 1 = recompute with e.out

# Input and output paths
base_dir="potential_data"
mkdir -p "$base_dir"

# Build the filename exactly as the Python scripts do (%.1f formatting)
filename_potential=$(printf "potential_wp%.1f_d%.1f_h%.1f_N%i_xe%.1f.txt" \
    "$wp_norm_w" "$d_norm_w" "$h_norm_w" "$Np" "$x0_norm_w")
full_path_potential="${base_dir}/${filename_potential}"

# Step 1-2: potential data (reuse or regenerate)
if [ "$regenerate_potential" -eq 1 ] || [ ! -f "$full_path_potential" ]; then
    if [ ! -x ./e.out ]; then
        echo "Error: ./e.out not found or not executable, and ${full_path_potential} is missing."
        exit 1
    fi
    echo "Computing potential with e.out ..."

    # Get normalization factor, absolute value of first V
    normalization_factor=$(./e.out "$wp_norm_w" "$d_norm_w" "$h_norm_w" "$Np" "$epsilon" "0" "0" "1" "$z0_norm_w" "$z0_norm_w" "2" | \
    awk 'NR==1 { print ($2 < 0) ? -$2 : $2 }')
    echo "Normalization factor: $normalization_factor"

    # Normalized potential data
    ./e.out "$wp_norm_w" "$d_norm_w" "$h_norm_w" "$Np" "$epsilon" "$x0_norm_w" "$x1_norm_w" "$nx" "$z0_norm_w" "$z1_norm_w" "$nz" | \
    awk -v factor="$normalization_factor" 'BEGIN { print "# z/w V/V0" } { printf "%s %.10f\n", $1, $2 / factor }' > "$full_path_potential"

    echo "Potential data saved to $full_path_potential"
else
    echo "Reusing existing potential file $full_path_potential (set regenerate_potential=1 to recompute)"
fi

# Step 3: Check Python script exists
PYTHON_SCRIPT="plot_b_theta_curves_for_fixed_V0.py"
if [ ! -f "$PYTHON_SCRIPT" ]; then
    echo "Error: $PYTHON_SCRIPT not found in the current directory."
    exit 1
fi

# Step 4: Run Python script with all required parameters
echo "Running Python script with input parameters:"
echo "w=$w, wp_norm_w=$wp_norm_w, d_norm_w=$d_norm_w, h_norm_w=$h_norm_w, x0_norm_w=$x0_norm_w, Ee_electron_keV=$Ee_electron_keV, V0_values=$V0_values, b_ref_nm=$b_ref_nm"

python3 "$PYTHON_SCRIPT" "$w" "$wp_norm_w" "$d_norm_w" "$h_norm_w" "$x0_norm_w" "$Ee_electron_keV" "$V0_values" "$b_ref_nm" || exit 1

echo "All steps completed."
