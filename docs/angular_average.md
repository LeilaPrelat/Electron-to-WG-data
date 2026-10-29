# Angular-average calculation: what the codes solve

## 1. The physical calculation

We want to calculate how an angular spread in the incoming electron beam changes the excitation of waveguide modes.

The calculation has four steps:

1. Determine the minimum electron–waveguide separation for each incident angle.
2. Integrate the local EELS rate along that electron trajectory.
3. Integrate the resulting spectrum over a waveguide mode to obtain its yield.
4. Average the single-electron yields over the beam’s angular distribution.

The present codes use your existing classical-trajectory and local-EELS model. They do not calculate a focused beam’s finite spatial distribution.

---

## 2. Coordinates and quantities

| Symbol | Meaning | Units |
|---|---|---|
| \(W\) | Waveguide width, here 500 nm | nm |
| \(h\) | Waveguide height, here 300 nm | nm |
| \(x\) | Lateral electron position, here fixed at 0 | nm |
| \(y\) | Direction along the waveguide | nm |
| \(z\) | Electron height measured from the substrate plane | nm |
| \(b=z-h\) | Separation above the waveguide surface | nm |
| \(b_{\min}\) | Minimum separation along a trajectory | nm |
| \(\theta\) | Individual electron’s incident grazing angle | radians in equations |
| \(\bar\theta\) | Mean angle of the beam | radians |
| \(\sigma_\theta\) | RMS angular width of the beam | radians |
| \(V_0\) | Gate-voltage parameter used in your model | V |
| \(E=\hbar\omega\) | Electron energy loss / excitation energy | eV |

In the scripts, angles are entered in **mrad**:

\[
\theta_{\mathrm{rad}}=10^{-3}\theta_{\mathrm{mrad}}.
\]

**Important:** \(b_{\min}\) is not the initial beam position \(b_0\). The current scripts calculate turning points using your asymptotic-incidence model; they do not sample entrance-plane positions.

---

## 3. What the input tables contain

### 3.1 Electrostatic potential

Your potential file contains

\[
s=\frac{z}{W},
\qquad
F(s),
\]

where \(F\) is the normalized potential used by your original scripts.

The new codes use the same voltage scaling convention as your current turning-point equation.

They construct a cubic spline so that the potential can be evaluated between tabulated heights:

\[
F(s)\longrightarrow F_{\mathrm{interp}}(s).
\]

The same interpolated potential is used to determine the turning point and to calculate the trajectory weight.

### 3.2 Local EELS rate

Each BEM `.dat` file contains five columns:

```text
energy_eV    q    x_nm    z_nm    EELS
```

The last column is the local rate

\[
G(E,x,z)=\frac{d\Gamma_{\mathrm{EELS}}(E,x,z)}{dy},
\]

with units of \(1/(\mathrm{eV}\,\mathrm{nm})\), according to your workflow.

For each excitation energy, the table describes how strongly an electron couples at different heights.

These local tables do not need to be recalculated for every new incident angle. They can be reused when the electron energy, geometry, lateral position, and required height range remain covered.

The mode lists specify which excitation energies belong to each calculation:

- Mode 1: 0.4–0.8 eV.
- Mode 2: 0.85–1.6 eV.

---

## 4. Step 1: find the electron’s turning point

For a 100 keV electron,

\[
\gamma=1+\frac{E_{\mathrm{kin}}}{m_ec^2},
\qquad
\beta=\sqrt{1-\gamma^{-2}}.
\]

Define the effective image-force length used in your code:

\[
r_{\mathrm{eff}}
=
\frac{2.818\times10^{-6}\ \mathrm{nm}}{\gamma^2}.
\]

When image force is disabled, the code sets \(r_{\mathrm{eff}}=0\).

Your current turning-point equation can be written as

\[
D(z;\theta,V_0)
=
\beta^2\sin^2\theta
+
\frac{2V_0F(z/W)}{m_ec^2\gamma}
+
\frac{r_{\mathrm{eff}}}{2(z-h)}.
\]

Here \(m_ec^2\) is expressed in eV, and the voltage term follows your original convention, in which the elementary-charge conversion is implicit numerically.

Within this model, \(D\) represents the dimensionless squared transverse speed:

\[
D(z)=\left(\frac{v_z(z)}{c}\right)^2.
\]

A turning point satisfies

\[
D(z_{\min};\theta,V_0)=0,
\qquad
z_{\min}=h+b_{\min}.
\]

The electron stops approaching the surface at this height and turns away.

### Why can there be more than one root?

The gate repulsion and image attraction compete. Consequently, the equation can have more than one root.

The code selects the **outer turning point**, which an electron arriving from larger heights encounters first.

It also checks that the root is simple and that \(D\) increases immediately above it. A double root, such as a critical barrier point, requires different numerical treatment.

### How does the code find the roots?

On each interval, the cubic potential spline is a polynomial of degree three.

Multiplying the turning-point equation by the positive separation \(b/W\) removes the \(1/b\) term. The resulting equation is a polynomial of degree at most four.

The code finds its real roots on every spline interval and selects the outer valid root.

It does not extrapolate the potential outside the supplied table.

**Relevant code:** `outer_turning_point()` in `turning_points.py`.

---

## 5. Step 2: integrate the EELS rate along the trajectory

For one electron trajectory, the spectrum is calculated as

\[
P(E;\theta,V_0)
=
2\int_{z_{\min}}^{z_{\max}}
dz\,
\frac{\beta}{\sqrt{D(z;\theta,V_0)}}
G(E,0,z).
\]

This follows your original grazing-trajectory approximation:

\[
\frac{dy}{dz}\approx\frac{v}{|v_z|}
=\frac{\beta}{\sqrt D}.
\]

### Meaning of the factors

- \(G(E,0,z)\): local excitation rate at height \(z\).
- \(\beta/\sqrt D\): distance travelled along the waveguide per change in height.
- Factor 2: equal contributions from the incoming and outgoing branches of a reflected trajectory.

Thus, a trajectory that spends a longer distance near the waveguide contributes more strongly.

The result has units of \(1/\mathrm{eV}\).

### Connection to your NEW C++ formula

Define

\[
R(z)=\frac{F(z/W)}{F(z_{\min}/W)}.
\]

Using the turning-point equation to eliminate \(V_0\), the denominator becomes

\[
D(z)
=
\beta^2\sin^2\theta\,[1-R(z)]
+
\frac{r_{\mathrm{eff}}}{2}
\left[
\frac{1}{z-h}
-
\frac{R(z)}{b_{\min}}
\right].
\]

This is the expression implemented in your NEW C++ header and in the new Python integration.

### How is the turning-point singularity handled?

At \(z=z_{\min}\),

\[
D(z_{\min})=0.
\]

For a simple turning point,

\[
D(z)\approx D'(z_{\min})(z-z_{\min}),
\]

so the integrand behaves as \(1/\sqrt{z-z_{\min}}\).

This singularity is integrable, but a direct numerical sample at the endpoint is problematic.

The new code uses

\[
s=s_{\min}+u^2,
\qquad
ds=2u\,du.
\]

The factor \(2u\) cancels the square-root divergence. Gaussian quadrature can then integrate the transformed expression without dropping the first part of the trajectory.

### What are “trajectory weights”?

The integral is linear in the tabulated EELS values. The code therefore builds numerical weights \(w_i\) such that

\[
P(E)\approx\sum_i w_iG(E,0,z_i).
\]

The same weights apply to every excitation energy for a given trajectory and height grid.

This is a computational shortcut for evaluating the trajectory integral, not a different physical approximation.

**Relevant code:** `trajectory_weights()` in `beam_core.py`.

---

## 6. Step 3: obtain the yield of each mode

The codes calculate two versions of the modal yield.

### 6.1 Direct integration over the supplied energy band

\[
N_j^{\mathrm{band}}
=
\int_{E_{j,\min}}^{E_{j,\max}}P(E)\,dE.
\]

The code evaluates this with the trapezoidal rule.

This includes all contributions inside the selected band, including any background.

### 6.2 Lorentzian peak area

Your submitted calculation uses a Lorentzian fit:

\[
P_{\mathrm{fit}}(E)
=
A\frac{\gamma_L^2}
{(E-E_j)^2+\gamma_L^2}
+C.
\]

Here:

- \(A\): peak height above the fitted background.
- \(E_j\): fitted peak energy.
- \(\gamma_L\): half-width at half-maximum.
- \(C\): fitted background.

The integrated Lorentzian peak area is

\[
N_j^{\mathrm{Lorentzian}}=\pi A\gamma_L.
\]

The background \(C\) is excluded from this peak area.

**This is the definition used for the original Fig. 3(d) curves.**

The new fitting routine constrains amplitude and width to positive values. Failed or poor fits are flagged.

Use:

```python
YIELD_METHOD = 'lorentzian'
```

for comparison with the submitted curves.

The direct finite-band integral is saved separately as a diagnostic. It need not equal the Lorentzian area.

**Relevant code:** `modal_yields()` in `beam_core.py`.

---

## 7. Step 4: average over electron angles

For a Gaussian angular distribution,

\[
f(\theta;\bar\theta,\sigma_\theta)
=
\frac{1}{\sqrt{2\pi}\sigma_\theta}
\exp\left[
-\frac{(\theta-\bar\theta)^2}{2\sigma_\theta^2}
\right],
\]

the mean modal yield is

\[
\overline N_j(\bar\theta,\sigma_\theta;V_0)
=
\int d\theta\,
f(\theta;\bar\theta,\sigma_\theta)
N_j(\theta;V_0).
\]

Every electron in this average experiences the **same voltage \(V_0\)**.

The code averages yields, not complex field amplitudes. This represents an incoherent ensemble of classical electron trajectories.

Between calculated angles, the code interpolates \(N_j\) linearly and integrates that linear function against the Gaussian analytically.

The Gaussian density and integration variable use the same angular units, so using mrad consistently is valid.

### Zero angular width

When \(\sigma_\theta=0\), the distribution becomes a delta function:

\[
f(\theta)\rightarrow\delta(\theta-\bar\theta).
\]

Therefore,

\[
\overline N_j(\bar\theta,0;V_0)
=
N_j(\bar\theta;V_0).
\]

**Relevant code:** `angular_average()` in `beam_core.py`.

---

## 8. Two different voltage scans

This distinction determines whether the zero-width result should reproduce Fig. 3(d).

### A. One fixed voltage for the entire scan

`run_angular_average.py` uses one voltage for all mean angles.

If `FIXED_V0_V=None`, the code first chooses the voltage so that the reference trajectory has

\[
\theta_{\mathrm{ref}}=1\ \mathrm{mrad},
\qquad
b_{\min,\mathrm{ref}}=50\ \mathrm{nm}.
\]

For your supplied potential, this is approximately 0.1626 V.

It then holds that voltage fixed while varying the angle. Consequently, \(b_{\min}\) generally changes.

The full zero-width curve does not follow the parameter scan of submitted Fig. 3(d).

### B. Voltage adjusted between mean angles

For comparison with Fig. 3(d), choose a voltage separately for each mean angle:

\[
V_0(\bar\theta)
=
-
\frac{m_ec^2\gamma}
{2F((h+b_{\mathrm{target}})/W)}
\left[
\beta^2\sin^2\bar\theta
+
\frac{r_{\mathrm{eff}}}{2b_{\mathrm{target}}}
\right].
\]

This keeps the central trajectory at

\[
b_{\min}=b_{\mathrm{target}}=50\ \mathrm{nm},
\]

provided that this is the accessible outer turning point.

For a finite-width beam at that mean angle, the correct average would be

\[
\overline N_j(\bar\theta,\sigma_\theta)
=
\int d\theta\,
f(\theta;\bar\theta,\sigma_\theta)
N_j\bigl(\theta;V_0(\bar\theta)\bigr).
\]

The voltage changes **between beam means**, but stays fixed **inside each beam’s angular distribution**.

**Current implementation:** `check_fig3d_sigma0.py` implements scan B only at zero width as a sanity check. It does not yet implement finite-width averaging for scan B.

---

## 9. What the Fig. 3(d) sanity check verifies

The check reports three separate comparisons.

### Check 1: turning point

Does the calculated accessible turning point satisfy

\[
b_{\min}\approx50\ \mathrm{nm}?
\]

Some low-angle parameter choices can place the target at an inner root. Those are flagged instead of accepted.

### Check 2: zero-width identity

Does

\[
\overline N_j(\bar\theta,0)=N_j(\bar\theta)
\]

hold in the averaging routine?

This checks the implementation of the zero-width limit.

### Check 3: submitted curves

Does the recalculated yield agree with the saved original Fig. 3(d) yield?

The comparison uses

\[
|N_{\mathrm{new}}-N_{\mathrm{submitted}}|
\le
\mathrm{atol}
+
\mathrm{rtol}|N_{\mathrm{submitted}}|.
\]

Defaults:

```python
SUBMITTED_RELATIVE_TOLERANCE = 0.05
SUBMITTED_ABSOLUTE_TOLERANCE = 1e-4
```

These are configurable comparison criteria, not experimental error bars.

Differences can arise from potential interpolation, treatment of the turning-point singularity, height truncation, and peak fitting.

Passing the first two checks does not prove agreement with the submitted calculation. That requires the original saved curves.

---

## 10. Why can the plots contain gaps?

A trajectory yield remains unresolved when, for example:

- No turning point is found inside the supplied potential domain.
- The turning point lies outside the EELS height range.
- The trajectory integration does not converge sufficiently.
- The Lorentzian fit fails.

The code uses `NaN` for these cases.

An unresolved electron is not automatically assigned zero excitation.

For a finite-width beam, the code calculates the Gaussian probability covered by valid adjacent trajectory samples:

\[
p_{\mathrm{resolved}}
=
\int_{\mathrm{resolved\ intervals}}f(\theta)\,d\theta.
\]

It also saves the resolved weighted contribution:

\[
N_{\mathrm{resolved}}
=
\int_{\mathrm{resolved\ intervals}}
f(\theta)N_j(\theta)\,d\theta.
\]

If unresolved probability exceeds the chosen tolerance, the full average is reported as `NaN`.

The code does not divide by \(p_{\mathrm{resolved}}\), because that would give a conditional average over the resolved part of the beam.

---

## 11. Numerical checks and remaining limitations

### Quadrature convergence

The trajectory integral is evaluated using two quadrature orders, normally 8 and 16.

The spectra must agree within the configured tolerance before a yield is accepted.

This checks the numerical integration, not the accuracy of the BEM or potential tables.

### Finite height coverage

Integration ends at the common upper height available across the mode’s EELS tables, or at the potential boundary, whichever is lower.

The endpoint diagnostic helps identify a possibly significant remaining tail, but does not quantify the omitted integral.

### Spatial beam size

The present codes keep \(x=0\) and do not average over entrance positions.

A full beam calculation would require

\[
\overline N_j
=
\int db_0\,d\theta\,
f(b_0,\theta)
N_j(b_0,\theta;V_0),
\]

with consistent entrance conditions and potentially position–angle correlations.

Angular averaging alone therefore addresses only part of the reviewer’s comment.

---

## 12. Which file does what?

| File | Main purpose |
|---|---|
| `turning_points.py` | Solve the turning-point equation and select the outer root |
| `beam_core.py` | Load EELS tables, integrate trajectories, obtain modal yields, and perform Gaussian averaging |
| `run_angular_average.py` | Run the angular-average calculation at one fixed voltage |
| `check_fig3d_sigma0.py` | Recalculate the fixed-central-separation, zero-width baseline and compare it with Fig. 3(d) |
| `README.txt` | Explain setup, inputs, settings, and output files |

### Suggested order

1. Set the local paths in `run_angular_average.py`.
2. Run the input check:

   ```bash
   python run_angular_average.py --check-only
   ```

3. Run the zero-width sanity check:

   ```bash
   python check_fig3d_sigma0.py
   ```

4. Inspect the submitted-curve comparison and any discrepancies.
5. Run the fixed-voltage angular average:

   ```bash
   python run_angular_average.py
   ```

6. Inspect both the averaged yields and unresolved probabilities.

The finite-width scan with voltage adjusted between mean angles remains the next extension if we want a broadened counterpart of the entire submitted Fig. 3(d).
