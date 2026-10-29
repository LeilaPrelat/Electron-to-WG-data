# DC potential of the vertically gated waveguide (Fig. 7)

`d.h` / `dy.cpp` compute the potential of a self-standing perfectly conducting wire with rounded
corners (width W, thickness h = bb·W, rounding radius s = ss·W) at distance d from a grounded
planar gate (paper Appendix D). The image of the wire in the gate is included through g_ε = −1.
The potential is evaluated along the vertical line above the wire; all lengths are in units of W.

## Build and run

```bash
cd simulations/vertical_gating
g++ -O2 -o dy.out dy.cpp          # needs qfint.h, rmatrix.h, jga.h (included here)
./dy.out bb ss dd N               # aspect ratio h/W, rounding radius, d/W, number of points
```

The output is a text table with the height above the wire and the potential V/V₀.

## Figure

`figures/Fig7_dc_potential_vertical_gating.py` plots `data/Fig7b.txt` (varying d/W, h/W = 0.5) and
`data/Fig7c.txt` (varying h/W, d/W = 0.2). With `--recompute` it rebuilds them with `dy.cpp`.
The slope of the potential is much weaker than with lateral gating (Fig. 6), so no photon-yield
calculation was done for this geometry.
