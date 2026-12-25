# 3D Tokamak & Magnetic Mirror Confinement Inspector

**Live Simulator:** [https://karanveersinghb.github.io/Tokamak-Plasma-Confinement/](https://karanveersinghb.github.io/Tokamak-Plasma-Confinement/)

This repository combines an interactive 3D browser simulator (`index.html`) with a headless Python computational physics engine (`engine/tokamak_research.py`) to study charged-particle confinement in simplified magnetic fusion geometries. Everything runs in true SI units (meters, seconds, Tesla, V/m, kg, and Coulombs), supporting standard Fortran **G-EQDSK (`.geqdsk`)** magnetic equilibrium files, **Boris** vs. **RK4** integrators, **Poincaré field-line tracing**, **Littlejohn guiding-center dynamics**, **3D magnetic perturbations**, and **Bohdansky first-wall sputtering**.

I built this as a computer science undergraduate interested in computational plasma physics and fusion engineering, extending the Lorentz-force and electromagnetism fundamentals I learned during JEE preparation into toroidal magnetic equilibria and numerical particle pushers.

---

## Research Study: Magnetic Configuration & Perturbation Effects

**Research Question:** *How do magnetic configuration changes and field perturbations affect particle confinement in simplified tokamak geometries?*

The Python study (`engine/tokamak_research.py`) evaluates six coupled diagnostics and exports raw outputs to `data/research_results.json` and `figures/`:

1. **Magnetic Field-Line Tracing:** Integrates $\frac{dR}{d\phi} = \frac{R B_R}{B_\phi}$ and $\frac{dZ}{d\phi} = \frac{R B_Z}{B_\phi}$ over 160 toroidal turns to build Poincaré $(R, Z)$ sections at $\phi = 0$.
2. **Guiding-Center Simulation:** Solves Littlejohn's energy-conserving $\mathbf{B}^* = \mathbf{B} + \frac{m v_\parallel}{q}\nabla \times \hat{\mathbf{b}}$ drift equations with `DOP853` and overlays them directly on full-orbit Boris trajectories.
3. **Perturbation Modeling:** Introduces divergence-free ($\nabla \cdot \mathbf{B} = 0$) helical resonant magnetic perturbations (RMP modes $m/n = 2/1, 3/1$) and discrete toroidal-field (TF) coil ripple.
4. **Magnetic Configuration Experiments:** Compares **MIT SPARC** ($+\delta = 0.54$), **Negative Triangularity** ($-\delta = -0.45$), **ITER** ($+\delta = 0.33$), and a **Circular Tokamak** ($\kappa = 1.0$).
5. **Confinement Time Estimation:** Tracks 200 isotropically initialized 3.5 MeV fusion alpha markers per case to compute total loss fraction, prompt first-orbit loss, loss rate ($\text{s}^{-1}$), and effective confinement time ($\tau_{\text{eff}}$).
6. **Numerical Benchmarking:** Benchmarks Boris and RK4 position and kinetic-energy errors against SciPy's 8th-order reference solver (`DOP853`) across dimensionless timesteps $\omega_c \Delta t \in [0.05, 0.65]\text{ rad}$.

### Quantitative Results (`data/research_results.json`)

**Axisymmetric Confinement Across Configurations ($N = 200$ 3.5 MeV $\alpha$ markers, 8,000 steps at $\omega_c \Delta t = 0.35$)**

| Configuration | Field $B_0$ | Sim Window ($\mu\text{s}$) | Total Loss | Prompt Loss | Loss Rate ($\text{s}^{-1}$) | Effective $\tau_{\text{eff}}$ ($\mu\text{s}$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **MIT SPARC ($+\delta = 0.54$)** | 12.2 T | 4.76 | 0.0% | 0.0% | 0.0 | $>4.76$ (no losses) |
| **ITER Baseline ($+\delta = 0.33$)** | 5.3 T | 10.96 | 0.0% | 0.0% | 0.0 | $>10.96$ (no losses) |
| **Negative Triangularity ($-\delta = -0.45$)** | 12.2 T | 4.76 | 5.5% | 0.0% | $1.19 \times 10^4$ | 84.13 |
| **Circular Tokamak ($\kappa = 1.0$)** | 5.0 T | 11.61 | 43.0% | 8.5% | $4.84 \times 10^4$ | 20.66 |

**SPARC Perturbation Sensitivity ($4.76\ \mu\text{s}$ window, $N = 200$ markers)**

| Perturbation Case | Total Loss | Loss Rate ($\text{s}^{-1}$) | Effective $\tau_{\text{eff}}$ ($\mu\text{s}$) |
| :--- | :---: | :---: | :---: |
| **Axisymmetric / RMP 1% / TF Ripple 1.5%** | 0.0% | 0.0 | $>4.76$ |
| **RMP 2.5%** | 0.5% | $1.05 \times 10^3$ | 949.45 |
| **RMP 2% + TF Ripple 1.5%** | 0.5% | $1.05 \times 10^3$ | 949.45 |

**Guiding-Center & Numerical Validation (MIT SPARC, 3.5 MeV $\alpha$)**

| Validation Metric | Measured Result |
| :--- | :--- |
| **Guiding-Center (`DOP853`) vs. Full-Orbit Boris Speedup** | `3.25x` (`0.49 s` vs. `1.59 s` over $16\ \mu\text{s}$) |
| **Boris Relative Energy Drift ($\vert{}\Delta E / E_0\vert{}$ over $16\ \mu\text{s}$)** | `2.63e-14` |
| **Boris Canonical Toroidal Momentum Bound ($\vert{}\Delta P_\phi / P_{\phi,0}\vert{}$)** | `1.52%` (bounded half-step leapfrog stagger) |
| **Fine Step ($\omega_c \Delta t = 0.05\text{ rad}$) vs. `DOP853`** | RK4: `7.72e-6 m` (`|\Delta E/E_0| = 6.35e-6`) vs. Boris: `8.91e-3 m` (`|\Delta E/E_0| = 2.12e-14`) |
| **Coarse Step ($\omega_c \Delta t = 0.65\text{ rad}$) vs. `DOP853`** | Boris: `0.121 m` (`|\Delta E/E_0| = 3.24e-15`) vs. RK4: `1.50 m` (`|\Delta E/E_0| = 79.1%`) |

### Validation Figures

* **Field-Line Topology:** Nested axisymmetric flux surfaces vs. $(m/n = 2/1, 3/1)$ magnetic islands and edge stochasticity under $\epsilon_{\text{RMP}} = 0.018$.
  ![Poincaré Topology](figures/fig1_poincare_topology.png)

* **Guiding-Center vs. Full-Orbit Benchmark:** Direct overlay of full-orbit Boris gyration and Littlejohn $\mathbf{B}^*$ guiding-center banana motion inside the SPARC separatrix.
  ![Guiding-Center Benchmark](figures/fig2_guiding_center_benchmark.png)

* **Configuration & Perturbation Confinement:** Alpha survival curves across shaped and circular tokamaks alongside SPARC RMP/ripple loss sensitivity.
  ![Confinement Comparison](figures/fig3_config_perturbation_confinement.png)

* **Numerical Validation:** Log-log trajectory convergence against `DOP853` and kinetic energy conservation across timesteps, illustrating why plasma PIC codes use the volume-preserving Boris pusher over RK4.
  ![Numerical Validation](figures/fig4_numerical_validation.png)

---

## Interactive Browser Inspector (`index.html`)

* **Fortran `G-EQDSK` Parser:** Drag and drop any standard `5E16.9` EFIT `.geqdsk` / `.gfile` file onto the browser window to reconstruct $\mathbf{B}(R, \phi, Z) = \frac{1}{R}(\nabla\psi \times \hat{\phi}) + \frac{F(\psi)}{R}\hat{\phi}$, morph the 3D TF coils and limiter wall, or export a sample `.geqdsk` file for round-trip verification.
* **Built-In Presets:** One-click switching across **MIT SPARC**, **ITER**, **Uncompensated $\nabla B$ Wall Loss** ($q \to \infty$), and an axisymmetric **Magnetic Mirror Bottle** demonstrating loss-cone escape ($\theta_c = \arcsin(1/\sqrt{R_m})$).
* **Live 2D Poloidal $(R, Z)$ Inset & Radial $E_r$:** Plots normalized flux contours $\psi_N$, the dashed LCFS separatrix, banana/passing projections, $\mathbf{E} \times \mathbf{B}$ drift, and red wall-impact markers in real time.
* **IAEA Plasma-Wall Interaction (PWI) Readout:** Computes empirical Bohdansky physical sputtering yields (atoms/ion) for Tungsten (W), Beryllium (Be), or Graphite (C) whenever markers strike the limiter polygon, plus CSV orbit export.

---

## Scope Boundary & Model Simplifications

* **Test-Particle Limit (Not Full MHD or Turbulence):** This codebase models collisionless single-particle dynamics (full-orbit Lorentz and guiding-center drifts) in prescribed static and perturbed magnetic fields. It is distinct from self-consistent magnetohydrodynamic (MHD), Maxwell-Vlasov, or gyrokinetic plasma turbulence simulations; it isolates orbit topology, magnetic island formation, ripple trapping, and prompt alpha-loss scaling so geometric and perturbation effects can be verified directly against analytical invariants.
* **No Collisional Slowing-Down:** Coulomb pitch-angle scattering, alpha thermalization, and neoclassical bootstrap currents are not modeled.
* **Non-Relativistic Kinematics:** Uses classical momentum $m\mathbf{v}$, which is accurate for 3.5 MeV fusion alpha particles ($v/c \approx 0.043$) and keV fuel ions, though relativistic equations are required for multi-MeV runaway electrons.
