#include "complex.h"
#include "jga.h"
#include "EELS_integrated_over_z_no_image_charge_SI_NEW.h"
#include <string.h>

// ============================================================================
// Fixed-V0 version (beam averaging, Fig. 4).
//
// Input : the b(theta) table written by run_plot_fixed_V0_curves.sh
//         potential_data/b_theta_curve_with_and_without_image_force_for_V0<V0>V_..._.txt
//         columns: theta_mrad  b_with_image_nm  b_no_image_nm  status_with  status_no
//         V0, Ee and W are read from its header.
// Uses  : b_no_image_nm (column 3), only rows with status 0.
// Output: one file per (theta_k, b_k) with "energy  P_integrated", plus an index file
//         EELS_integrated/index_P_integrated_over_z_no_image_charge_fixed_V0_V0<V0>V_mode<m>...txt  (V0, theta, b, file)
//
// Usage : ./EELS_integrated_over_z_no_image_charge_fixed_V0.out <b_theta_file> [mode=1] [stride=1] [theta_min_mrad] [theta_max_mrad]
//
// Before integrating, every b_k is checked so that the integration interval
// [zmin, zmax] = [b_k/W + h/W, last z of the potential table] lies inside BOTH
// the potential table and the z-range of the BEM EELS files of ALL energies.
// linear_interp() clamps outside its table, so a b_k outside these ranges would
// silently use the end value instead of failing.
// ============================================================================

#define IMAGE_FORCE 0                    // 1: b_with_image, 0: b_no_image
#define MIN_INTEGRATION_RANGE_NM 500.0         // zmax - zmin must exceed this (several decay lengths of Gamma)

double listz_norm_w_program[Nz_program];   // data from c++ program. needs to be loaded
double listV_norm_V0_program[Nz_program];  // data from c++ program. needs to be loaded
///////////////////////////////////////////////////////////////////////////

double listq_dat[Nz_EELS];         // EELS>0 data, lenght Nz
double listx_dat[Nz_EELS];        // EELS>0 data, lenght Nz
double listEnergy_dat[Nz_EELS];  // EELS>0 data, lenght Nz
double listz_norm_dat[Nz_EELS];  // EELS>0 data, lenght Nz
double listz_dat[Nz_EELS];       // EELS>0 data, lenght Nz
double listEELS_dat[Nz_EELS];   // EELS>0 data, lenght Nz

// Global arrays init (list_V0_sols / list_theta_mrad_sols are declared extern in the header)
double list_V0_sols[MAX_SOLUTIONS];
double list_theta_mrad_sols[MAX_SOLUTIONS];
double list_b_nm_sols[MAX_SOLUTIONS];        // NEW: turning point b_k for each theta_k
double list_energy_BEM[MAX_ENERGY_POINTS];   // list of energy to iterate

int Nsolutions = 0;
int num_energy_points = 0; // number of energies from bem2D with EELS>0

// ---------------------------------------------------------------------------
// Load (theta_k, b_k) at fixed V0 from the b(theta) table
// ---------------------------------------------------------------------------
int load_fixed_V0_table(const char *filename, double *V0_out, double *Ee_keV_out, double *w_out,
                        int stride, double theta_min, double theta_max) {
    FILE *f = fopen(filename, "r");
    if (f == NULL) { printf("Error: Cannot open file %s\n", filename); return 0; }

    char line[1024];
    double V0 = -1, Ee = -1, wfile = -1;
    int nvalid = 0, nkept = 0;
    Nsolutions = 0;
    while (fgets(line, sizeof(line), f)) {
        if (line[0] == '#') {                              // header lines written by numpy
            char *p;
            if ((p = strstr(line, "V0 = ")) && V0 < 0) sscanf(p, "V0 = %lf", &V0);
            if ((p = strstr(line, "Ee = ")) && Ee < 0) sscanf(p, "Ee = %lf", &Ee);
            if ((p = strstr(line, "W = "))  && wfile < 0) sscanf(p, "W = %lf", &wfile);
            continue;
        }
        double th, b_im, b_no, st_im, st_no;
        if (sscanf(line, "%lf %lf %lf %lf %lf", &th, &b_im, &b_no, &st_im, &st_no) != 5) continue;
        double b = IMAGE_FORCE ? b_im : b_no;
        int status = (int)(IMAGE_FORCE ? st_im : st_no);
        if (status != 0 || !isfinite(b)) continue;          // collision or above the table
        if (th < theta_min || th > theta_max) continue;
        if ((nvalid++) % stride != 0) continue;
        if (Nsolutions >= MAX_SOLUTIONS) { printf("[ERROR] MAX_SOLUTIONS exceeded\n"); break; }
        list_theta_mrad_sols[Nsolutions] = th;
        list_b_nm_sols[Nsolutions] = b;
        Nsolutions++; nkept++;
    }
    fclose(f);
    if (V0 <= 0) { printf("[ERROR] could not read V0 from the header of %s\n", filename); return 0; }
    for (int j = 0; j < Nsolutions; j++) list_V0_sols[j] = V0;
    *V0_out = V0; *Ee_keV_out = Ee; *w_out = wfile;
    printf("Loaded %d (theta, b) pairs at V0 = %.6g V (%d valid rows, stride %d)\n", nkept, V0, nvalid, stride);
    return Nsolutions;
}

void load_energy_from_EELS_files(int w, double h, double x0_norm_w, int Eelectron_keV, int N, int mode){

    FILE *inputFile_energy;
    char filename_energy[256];
    int L = 500; // nm . convergency parameter for the virtual geometry

    // Open the energy file to loop over all energies
    sprintf(filename_energy, "datfiles_EELS_along_z/new_files/energy_list_SI_substrate_epsi3_mode%i_N%i_W%.0dnm_h%.0fnm_L%inm_Ee%ikeV_xe%.2f.txt",mode,N,w,h,L,Eelectron_keV,x0_norm_w);

    inputFile_energy=fopen(filename_energy,"r");
    if (inputFile_energy == NULL) {
        printf("Error opening %s\n", filename_energy);
        return;
    }

    int i=0;
    double list_energy_load_data;
    while (fscanf(inputFile_energy, "%lf\n", &list_energy_load_data) == 1) {
        if (i >= MAX_ENERGY_POINTS) {
            printf("[ERROR] Too many energy points in %s (max = %d)\n", filename_energy, MAX_ENERGY_POINTS);
            break;
        }
        list_energy_BEM[i] = list_energy_load_data;
        i++;
    }
    num_energy_points=i;
    fclose(inputFile_energy);
}

int main(int argc, char **argv) {
    double wp_norm_w = 0.5;  // example value
    double d_norm_w = 0.2;   // example value
    double h_norm_w = 0.6;   // example value
    double x0_norm_w = 0.0;  // example value
    int Eelectron_keV = 100; // example value
    int N = 500;             // example value
    double w = 500;          // example value
    double h=h_norm_w*w ;
    int save_integrand=0;    // save z/w vs P(z/w)

    if (argc < 2) {
        printf("Usage: %s <b_theta_file> [mode=1] [stride=1] [theta_min_mrad] [theta_max_mrad]\n", argv[0]);
        return 1;
    }
    const char *b_theta_file = argv[1];
    int mode       = (argc > 2) ? atoi(argv[2]) : 1;   // mode one is the highest peak
    int stride     = (argc > 3) ? atoi(argv[3]) : 1;   // use every stride-th theta
    double th_lo   = (argc > 4) ? atof(argv[4]) : 0.0;
    double th_hi   = (argc > 5) ? atof(argv[5]) : 1e9;
    if (stride < 1) stride = 1;

    // ---------------- Load (theta_k, b_k) at fixed V0 ----------------
    double V0, Ee_file, w_file;
    if (load_fixed_V0_table(b_theta_file, &V0, &Ee_file, &w_file, stride, th_lo, th_hi) == 0) {
        printf("ERROR: No (theta, b) pairs loaded.\n");
        return 1;
    }
    if ((Ee_file > 0 && fabs(Ee_file - Eelectron_keV) > 1e-9) || (w_file > 0 && fabs(w_file - w) > 1e-9)) {
        printf("ERROR: table was made for Ee = %g keV, W = %g nm, but this code uses Ee = %d keV, W = %g nm.\n",
               Ee_file, w_file, Eelectron_keV, w);
        return 1;
    }

    load_energy_from_EELS_files(w, h, x0_norm_w, Eelectron_keV, N, mode);
    if (num_energy_points == 0) {
        printf("ERROR: No energy points loaded.\n");
        return 1;
    }

    // ---------------- Integration ranges available in the data ----------------
    // Potential table (same file P_integrated() reads). zmax used by P_integrated().
    load_potential_from_file(wp_norm_w, d_norm_w, h_norm_w, x0_norm_w);
    if (Nz_program_real < 2) { printf("ERROR: potential table not loaded.\n"); return 1; }
    double zpot_lo = listz_norm_w_program[0];
    double zpot_hi = listz_norm_w_program[Nz_program_real - 1];

    // BEM EELS tables: EELS>0 filtering can give a different z-range for every
    // energy, so take the range common to all of them.
    double zeels_lo = -1e300, zeels_hi = 1e300;
    int min_count = Nz_EELS + 1;
    for (int k = 0; k < num_energy_points; k++) {
        load_EELS_from_file(list_energy_BEM[k], w, h, x0_norm_w, Eelectron_keV, N);
        if (Nz_EELS_real < 2) { printf("ERROR: EELS table for %.4f eV not loaded.\n", list_energy_BEM[k]); return 1; }
        if (listz_norm_dat[0] > zeels_lo) zeels_lo = listz_norm_dat[0];
        if (listz_norm_dat[Nz_EELS_real - 1] < zeels_hi) zeels_hi = listz_norm_dat[Nz_EELS_real - 1];
        if (Nz_EELS_real < min_count) min_count = Nz_EELS_real;
    }
    // P_integrated() shortens the potential table to Nz_EELS_real points if it is
    // longer (count, not range). Reproduce that to know the real zmax it uses.
    double zmax_used = (Nz_program_real > min_count) ? listz_norm_w_program[min_count - 1] : zpot_hi;

    printf("Potential table : z/W in [%.6f, %.6f]  (b in [%.2f, %.2f] nm)\n",
           zpot_lo, zpot_hi, (zpot_lo - h_norm_w) * w, (zpot_hi - h_norm_w) * w);
    printf("EELS tables     : z/W in [%.6f, %.6f]  (common to all %d energies)\n",
           zeels_lo, zeels_hi, num_energy_points);
    printf("zmax used by P_integrated(): z/W = %.6f\n", zmax_used);
    if (zeels_hi < zmax_used) {
        printf("[WARNING] EELS data end at z/W = %.6f < zmax = %.6f: between them linear_interp()\n"
               "          holds Gamma at its last value. Extend the BEM z-range or shorten the potential table.\n",
               zeels_hi, zmax_used);
    }

    char label_txt[200];
    sprintf(label_txt, "_mode%i_Ee%ikeV_wp%.2f_h%.2f_d%.2f_xe%.2f", mode, Eelectron_keV, wp_norm_w, h_norm_w, d_norm_w, x0_norm_w);

    char filename_index[600];
    sprintf(filename_index, "EELS_integrated/index_P_integrated_over_z_no_image_charge_fixed_V0_V0%.6gV_w%.0fnm%s.txt", V0, w, label_txt);
    FILE *index_file = fopen(filename_index, "w");
    if (index_file == NULL) { printf("ERROR: cannot create %s (does EELS_integrated/ exist?)\n", filename_index); return 1; }
    fprintf(index_file, "# fixed V0 = %.10g V, image_force = %d, source = %s\n", V0, IMAGE_FORCE, b_theta_file);
    fprintf(index_file, "# V0_V\ttheta_mrad\tb_nm\tfile\n");

    int n_done = 0, n_skipped = 0;

    // ---------------- Loop over (theta_k, b_k) at fixed V0 ----------------
    for (int j = 0; j < Nsolutions; j++) {
        double theta_mrad = list_theta_mrad_sols[j];
        double b_nm = list_b_nm_sols[j];
        double b_norm_w = b_nm / w;
        double zmin_norm_w = b_norm_w + h_norm_w;   // same definition as in P_integrated()

        // ---- guarantee [zmin, zmax] lies inside both tables ----
        if (zmin_norm_w < zpot_lo || zmin_norm_w < zeels_lo) {
            printf("[SKIP] theta = %.5f mrad: b = %.3f nm below the tabulated data (zmin/W = %.6f)\n",
                   theta_mrad, b_nm, zmin_norm_w);
            n_skipped++; continue;
        }
        if ((zmax_used - zmin_norm_w) * w < MIN_INTEGRATION_RANGE_NM) {
            printf("[SKIP] theta = %.5f mrad: b = %.3f nm leaves only %.1f nm up to zmax (< %.0f nm)\n",
                   theta_mrad, b_nm, (zmax_used - zmin_norm_w) * w, MIN_INTEGRATION_RANGE_NM);
            n_skipped++; continue;
        }

        char info_b[310];
        sprintf(info_b, "_V0_%.6gV_theta%.5fmrad_b%.4fnm", V0, theta_mrad, b_nm);

        char all_info_label[830];
        sprintf(all_info_label, "_w%.0fnm%s%s", w, label_txt, info_b);

        double list_P_integrated_over_z[num_energy_points];
        double list_energies_P_integrated_over_z[num_energy_points];

        for (int k = 0; k < num_energy_points; k++) {
            double energy = list_energy_BEM[k];
            double result = P_integrated(b_norm_w, energy, w, wp_norm_w, h_norm_w, d_norm_w, x0_norm_w,
                                         Eelectron_keV, N, theta_mrad, V0, save_integrand);
            list_P_integrated_over_z[k]=result;
            list_energies_P_integrated_over_z[k]=energy;
        }

        // Save the results (energy, Pintegrated over z) for each (theta_k, b_k)
        char filename_Pintegrated[1024];
        sprintf(filename_Pintegrated, "EELS_integrated/P_integrated_over_z_no_image_charge_fixed_V0%s.dat", all_info_label);
        FILE* output_file = fopen(filename_Pintegrated, "w");
        if (output_file == NULL) { printf("ERROR: cannot create %s\n", filename_Pintegrated); return 1; }

        fprintf(output_file, "# Energy(eV)\tP_integrated for V0 = %.6g V, theta = %.5f mrad, b = %.4f nm\n", V0, theta_mrad, b_nm);
        for (int i = 0; i < num_energy_points; i++) {
            fprintf(output_file, "%.10f %.10f\n", list_energies_P_integrated_over_z[i], list_P_integrated_over_z[i]);
        }
        fclose(output_file);

        fprintf(index_file, "%.10g\t%.10f\t%.10f\t%s\n", V0, theta_mrad, b_nm, filename_Pintegrated);
        n_done++;
        printf("Data saved for j = %d, V0 = %.6g V, theta = %.5f mrad, b = %.3f nm\n", j, V0, theta_mrad, b_nm);
    }
    fclose(index_file);
    printf("Done: %d computed, %d skipped. Index: %s\n", n_done, n_skipped, filename_index);
    return 0;
}

// 1- ./run_plot_fixed_V0_curves.sh  -> potential_data/b_theta_curve_..._for_V0<V0>V_...txt
// 2- g++ -O2 -o EELS_integrated_over_z_no_image_charge_fixed_V0.out EELS_integrated_over_z_no_image_charge_SI_fixed_V0.cpp
// 3- ./EELS_integrated_over_z_no_image_charge_fixed_V0.out potential_data/b_theta_curve_with_and_without_image_force_for_V0<V0>V_Ee100keV_wp0.50_h0.60_d0.20_xe0.0.txt 1
