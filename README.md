# 3D Tokamak & Magnetic Mirror Confinement Inspector

**Live Simulator:** (https://karanveersinghb.github.io/Tokamak-Plasma-Confinement/)

This is an interactive 3D plasma confinement simulator that traces charged particle trajectories (3.5 MeV fusion alpha particles, deuterium, and tritium ions) in true SI units inside magnetic fusion geometries. It reads standard Fortran **G-EQDSK (`.geqdsk`)** magnetic equilibrium grids, compares **Boris** and **4th-Order Runge-Kutta (RK4)** integrators, projects trajectories onto a live 2D poloidal $(R, Z)$ cross-section, and estimates first-wall physical sputtering when ions escape confinement.

I built this as a computer science undergraduate interested in computational plasma physics and fusion engineering, extending the Lorentz-force and electromagnetism fundamentals I learned during JEE preparation into real toroidal equilibrium grids and numerical particle pushers.

---

## Core Physics & Numerical Methods

1. **Lorentz Force in True SI Units:**
   Particles move according to:
   $$m \frac{d\mathbf{v}}{dt} = q\left(\mathbf{E} + \mathbf{v} \times \mathbf{B}(\mathbf{r})\right)$$
   evaluated in meters, seconds, Tesla, V/m, kg, and Coulombs.
2. **Axisymmetric Tokamak Field Reconstruction:**
   From a 2D poloidal magnetic flux grid $\psi(R, Z)$ and toroidal flux function $F(\psi) = R B_\phi$, the solver reconstructs the divergence-free 3D magnetic field via bilinear interpolation and finite differences:
   $$\mathbf{B}(R, \phi, Z) = \frac{1}{R}\left(\nabla\psi \times \hat{\phi}\right) + \frac{F(\psi)}{R}\hat{\phi}$$
3. **Why Tokamaks Need a Poloidal Twist ($q_{95}$):**
   Because the toroidal field drops off as $B_\phi \propto 1/R$, ions experience vertical $\nabla B$ and curvature drift. Without a poloidal field ($q \to \infty$), ions drift straight into the top or bottom wall. Adding a finite safety factor $q$ twists the field lines helically so vertical drifts average out over a transit, producing closed passing orbits or D-shaped trapped **banana orbits**.
4. **Boris Pusher vs. RK4:**
   Standard RK4 is not volume-preserving in phase space and slowly drifts in kinetic energy at large timesteps ($\omega_c \Delta t$). The **Boris algorithm** splits electric acceleration from magnetic rotation, preserving kinetic energy to machine precision when $E_r = 0$.
5. **First-Wall Sputtering (Bohdansky Formula):**
   When an ion crosses the limiter polygon, the simulator records its impact energy and computes physical sputtering yield (atoms/ion) for Tungsten (W), Beryllium (Be), or Graphite (C) using empirical Bohdansky/Eckstein fits.

---

## Features & Presets

* **Built-In Machine Presets:**
  * **MIT SPARC:** High-field compact D-shaped equilibrium ($R_0 = 1.85\text{ m}, a = 0.57\text{ m}, B_0 = 12.2\text{ T}, \kappa = 1.97, \delta = 0.54$) with 3.5 MeV fusion alpha particles.
  * **ITER ($Q=10$):** Baseline reactor dimensions ($R_0 = 6.20\text{ m}, a = 2.00\text{ m}, B_0 = 5.3\text{ T}$).
  * **$\nabla B$ Wall Loss:** Turns off the poloidal field ($q \to \infty$) to visualize uncompensated vertical drift into the vacuum vessel.
  * **Magnetic Mirror Bottle:** Axisymmetric converging end coils demonstrating magnetic mirror trapping and loss-cone escape ($\theta_c = \arcsin(1/\sqrt{R_m})$).
* **Fortran `G-EQDSK` Parser:** Drag and drop any standard `5E16.9` EFIT `.geqdsk` / `.gfile` file onto the browser window to load its $\psi(R, Z)$ grid, LCFS boundary (`rbbbs`, `zbbbs`), and limiter wall (`rlim`, `zlim`), or export a sample `.geqdsk` file to test round-trip parsing.
* **Live 2D Poloidal $(R, Z)$ Inset:** Displays normalized flux contours $\psi_N$, the dashed LCFS separatrix, the limiter wall, and the particle's banana or passing projection in real time.
* **CSV Trajectory Export:** Downloads time-stamped $(R, Z, \phi)$ coordinates and kinetic energy telemetry for offline plotting.

---

## Model Simplifications & Limitations

* **Collisionless Single-Particle / Test-Particle Limit:** Particles do not interact with each other (no self-consistent Maxwell field solver or Coulomb pitch-angle scattering), so neoclassical bootstrap currents and collisional slowing-down are not modeled.
* **Static Equilibrium:** The magnetic equilibrium $\psi(R, Z)$ is held fixed in time rather than evolving magnetohydrodynamically (MHD).
* **Non-Relativistic Kinematics:** Uses classical $m\mathbf{v}$ momentum, which is accurate for 3.5 MeV fusion alphas ($v/c \approx 0.043$) and keV fuel ions, though relativistic corrections would be needed for runaway electrons.
