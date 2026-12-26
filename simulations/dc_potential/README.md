# DC potential of the laterally gated waveguide (Fig. 6)

`e.cpp` / `e.h` solve the electrostatics of three parallel perfectly conducting wires lying on a
dielectric substrate (paper Appendix C, Eqs. `eq_potential_aux_3n`–`VMsigma`):

* central wire of width W at potential V₀ (the waveguide),
* two side wires of width W′ at V₁ (the gates), at surface-to-surface distance d,
* all of height h, standing on a dielectric of DC permittivity ε (sapphire: ε = 9).

The induced surface charges are found with a boundary-element method that uses the mirror symmetry
x → −x and the analytic integral along y (the log kernel `M(x,z,s)` of the paper). The potential is
then evaluated on a grid in the vacuum region. All lengths are in units of W and all potentials in
units of V₁ − V₀.

## Build and run

```bash
cd simulations/dc_potential
g++ -O2 -o e.out e.cpp           # needs only qfint.h, rmatrix.h, jga.h (included here)
./e.out Wp/W d/W h/W N epsilon x0/W x1/W nx z0/W z1/W nz [err=1e-12 nmax=2000]
```

Here z = 0 is the substrate surface, so the waveguide occupies 0 < z < h and the electron region is z > h.
Example (Fig. 6c geometry, grid 200 × 200):
`./e.out 0.5 0.2 0.6 400 9 -2 2 200 0.6006 3.1 200`.
The output has one line per grid point with columns `x z V`. `x` is omitted if `nx = 1` and `z` if `nz = 1`.
Avoid grid points inside or on the conductors, where the integrals diverge.

`../trajectory_integration/run_potential_and_find_bmin.sh` shows the normalisation used there:
the potential is divided by the value just above the waveguide, which gives V(z)/V₀.
`figures/Fig6_dc_potential_lateral_gating.py --recompute` instead normalises by ΔV = φ(side gate) − φ(central wire), probed at z = 1.001·h, which is what `Fig6b/6c` show.

## Figures

* Fig. 6: `figures/Fig6_dc_potential_lateral_gating.py` (plots `data/Fig6b.txt`, `Fig6c.txt`;
  `--recompute` rebuilds them with this program).
* The potential V(z)/V₀ above the waveguide feeds the turning-point calculation of Fig. 3
  (`../trajectory_integration`).
