import json
import os
import time
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

E_CHARGE = 1.602176634e-19
AMU_KG = 1.6605390666e-27
ALPHA_Q = 2.0 * E_CHARGE
ALPHA_M = 4.0015 * AMU_KG
ALPHA_E_J = 3.5e6 * E_CHARGE

CONFIGS = {
    "MIT_SPARC": {
        "label": "MIT SPARC (+δ)",
        "R0": 1.85, "a": 0.57, "kappa": 1.97, "delta": 0.54,
        "B0": 12.2, "q0": 1.15, "shear": 2.2, "n_coils": 18,
    },
    "NEG_TRI": {
        "label": "Negative Triangularity (-δ)",
        "R0": 1.85, "a": 0.57, "kappa": 1.65, "delta": -0.45,
        "B0": 12.2, "q0": 1.15, "shear": 2.2, "n_coils": 18,
    },
    "ITER": {
        "label": "ITER Baseline",
        "R0": 6.20, "a": 2.00, "kappa": 1.70, "delta": 0.33,
        "B0": 5.3, "q0": 1.10, "shear": 2.1, "n_coils": 18,
    },
    "CIRCULAR": {
        "label": "Circular Tokamak",
        "R0": 3.00, "a": 1.00, "kappa": 1.00, "delta": 0.00,
        "B0": 5.0, "q0": 1.15, "shear": 2.2, "n_coils": 16,
    },
}


def rho_sq(R, Z, cfg):
    R0, a, k, d = cfg["R0"], cfg["a"], cfg["kappa"], cfg["delta"]
    shaping = 1.0 + 0.45 * d * ((R - R0) / a)
    shaping = np.maximum(0.35, shaping)
    return ((R * R - R0 * R0) / (2.0 * R0 * a)) ** 2 + (Z / (k * a)) ** 2 * shaping


def psi_scale(cfg):
    R0, a, k, B0, q0 = cfg["R0"], cfg["a"], cfg["kappa"], cfg["B0"], cfg["q0"]
    return (B0 * a * a / (2.0 * q0 * R0)) * np.sqrt((1.0 + k * k) / 2.0)


def psi_total(R, Z, phi, cfg, eps_rmp=0.0):
    gamma = cfg["shear"]
    ps = psi_scale(cfg)
    r2 = rho_sq(R, Z, cfg)
    psi0 = ps * np.log1p(gamma * r2) / np.log1p(gamma)
    if eps_rmp == 0.0:
        return psi0
    theta = np.arctan2(Z / cfg["kappa"], R - cfg["R0"])
    env = r2 / (1.0 + 0.5 * r2)
    rmp = eps_rmp * ps * env * (np.cos(2.0 * theta - phi) + 0.65 * np.cos(3.0 * theta - phi))
    return psi0 + rmp


def b_cyl(R, Z, phi, cfg, eps_rmp=0.0, delta_ripple=0.0):
    R_safe = np.maximum(0.15, R)
    h = 1e-5
    dpsi_dZ = (psi_total(R_safe, Z + h, phi, cfg, eps_rmp) - psi_total(R_safe, Z - h, phi, cfg, eps_rmp)) / (2.0 * h)
    dpsi_dR = (psi_total(R_safe + h, Z, phi, cfg, eps_rmp) - psi_total(R_safe - h, Z, phi, cfg, eps_rmp)) / (2.0 * h)

    BR = -dpsi_dZ / R_safe
    BZ = dpsi_dR / R_safe
    F0 = cfg["B0"] * cfg["R0"]
    Bphi = F0 / R_safe

    if delta_ripple > 0.0:
        N = cfg["n_coils"]
        p = 6.0
        R_out = cfg["R0"] + cfg["a"]
        rip = (F0 / R_safe) * delta_ripple * np.power(R_safe / R_out, p)
        Bphi = Bphi + rip * np.cos(N * phi)
        BR = BR + (N / p) * rip * np.sin(N * phi)

    return BR, Bphi, BZ


def b_xyz(x, y, z, cfg, eps_rmp=0.0, delta_ripple=0.0):
    R = np.maximum(0.15, np.hypot(x, y))
    phi = np.arctan2(y, x)
    BR, Bphi, BZ = b_cyl(R, z, phi, cfg, eps_rmp, delta_ripple)
    cosP = x / R
    sinP = y / R
    Bx = BR * cosP - Bphi * sinP
    By = BR * sinP + Bphi * cosP
    return Bx, By, BZ


def trace_poincare(cfg, eps_rmp=0.0, n_surfaces=13, n_turns=160, steps_per_turn=36):
    R_starts = np.linspace(cfg["R0"] + 0.08 * cfg["a"], cfg["R0"] + 0.96 * cfg["a"], n_surfaces)
    R = R_starts.copy()
    Z = np.zeros_like(R)
    dphi = 2.0 * np.pi / steps_per_turn

    punches_R, punches_Z = [R.copy()], [Z.copy()]
    phi = 0.0

    def rhs(r_val, z_val, p_val):
        br, bp, bz = b_cyl(r_val, z_val, p_val, cfg, eps_rmp=eps_rmp)
        return r_val * br / bp, r_val * bz / bp

    for _ in range(n_turns):
        for _ in range(steps_per_turn):
            k1R, k1Z = rhs(R, Z, phi)
            k2R, k2Z = rhs(R + 0.5 * dphi * k1R, Z + 0.5 * dphi * k1Z, phi + 0.5 * dphi)
            k3R, k3Z = rhs(R + 0.5 * dphi * k2R, Z + 0.5 * dphi * k2Z, phi + 0.5 * dphi)
            k4R, k4Z = rhs(R + dphi * k3R, Z + dphi * k3Z, phi + dphi)
            R = R + (dphi / 6.0) * (k1R + 2.0 * k2R + 2.0 * k3R + k4R)
            Z = Z + (dphi / 6.0) * (k1Z + 2.0 * k2Z + 2.0 * k3Z + k4Z)
            phi += dphi
        valid = rho_sq(R, Z, cfg) < 1.35
        punches_R.append(np.where(valid, R, np.nan))
        punches_Z.append(np.where(valid, Z, np.nan))

    return np.array(punches_R), np.array(punches_Z)


def boris_step_vec(x, y, z, vx, vy, vz, dt, cfg, eps_rmp=0.0, delta_ripple=0.0):
    qm = ALPHA_Q / ALPHA_M
    Bx, By, Bz = b_xyz(x, y, z, cfg, eps_rmp, delta_ripple)
    tx = 0.5 * qm * dt * Bx
    ty = 0.5 * qm * dt * By
    tz = 0.5 * qm * dt * Bz
    t2 = tx * tx + ty * ty + tz * tz
    sx = 2.0 * tx / (1.0 + t2)
    sy = 2.0 * ty / (1.0 + t2)
    sz = 2.0 * tz / (1.0 + t2)

    vpx = vx + (vy * tz - vz * ty)
    vpy = vy + (vz * tx - vx * tz)
    vpz = vz + (vx * ty - vy * tx)

    vx_n = vx + (vpy * sz - vpz * sy)
    vy_n = vy + (vpz * sx - vpx * sz)
    vz_n = vz + (vpx * sy - vpy * sx)

    return x + vx_n * dt, y + vy_n * dt, z + vz_n * dt, vx_n, vy_n, vz_n


def rk4_step_scalar(state, dt, cfg, eps_rmp=0.0, delta_ripple=0.0):
    qm = ALPHA_Q / ALPHA_M

    def deriv(s):
        Bx, By, Bz = b_xyz(s[0], s[1], s[2], cfg, eps_rmp, delta_ripple)
        ax = qm * (s[4] * Bz - s[5] * By)
        ay = qm * (s[5] * Bx - s[3] * Bz)
        az = qm * (s[3] * By - s[4] * Bx)
        return np.array([s[3], s[4], s[5], ax, ay, az])

    k1 = deriv(state)
    k2 = deriv(state + 0.5 * dt * k1)
    k3 = deriv(state + 0.5 * dt * k2)
    k4 = deriv(state + dt * k3)
    return state + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)


def run_guiding_center_vs_boris(cfg):
    v0 = np.sqrt(2.0 * ALPHA_E_J / ALPHA_M)
    pitch = np.radians(67.0)
    v_par0 = v0 * np.cos(pitch)
    v_perp0 = v0 * np.sin(pitch)

    R_init = cfg["R0"] + 0.45 * cfg["a"]
    pos0 = np.array([R_init, 0.0, 0.0])
    B0_vec = np.array(b_xyz(pos0[0], pos0[1], pos0[2], cfg))
    B0_mag = np.linalg.norm(B0_vec)
    bhat0 = B0_vec / B0_mag
    e1 = np.cross(bhat0, np.array([0.0, 0.0, 1.0]))
    e1 /= np.linalg.norm(e1)
    vel0 = v_par0 * bhat0 + v_perp0 * e1
    mu = 0.5 * ALPHA_M * v_perp0 ** 2 / B0_mag

    omega_c = ALPHA_Q * cfg["B0"] / ALPHA_M
    T_total = 1.6e-5

    t0 = time.perf_counter()
    dt_fo = 0.15 / omega_c
    n_fo = int(T_total / dt_fo)
    x, y, z = pos0
    vx, vy, vz = vel0
    fo_R, fo_Z, fo_Pphi, fo_E = [], [], [], []

    for i in range(n_fo):
        if i % 8 == 0:
            R = np.hypot(x, y)
            phi = np.arctan2(y, x)
            vphi = (-vx * y + vy * x) / R
            psi_val = psi_total(R, z, phi, cfg)
            fo_R.append(R)
            fo_Z.append(z)
            fo_Pphi.append(ALPHA_M * R * vphi + ALPHA_Q * psi_val)
            fo_E.append(0.5 * ALPHA_M * (vx * vx + vy * vy + vz * vz))
        x, y, z, vx, vy, vz = boris_step_vec(x, y, z, vx, vy, vz, dt_fo, cfg)
    t_boris = time.perf_counter() - t0

    def gc_rhs(_t, s):
        X, Y, Z, vpar = s
        h = 1e-4

        def B_vec(px, py, pz):
            return np.array(b_xyz(px, py, pz, cfg))

        B = B_vec(X, Y, Z)
        Bm = np.linalg.norm(B)
        bh = B / Bm

        Bx_p, Bx_m = B_vec(X + h, Y, Z), B_vec(X - h, Y, Z)
        By_p, By_m = B_vec(X, Y + h, Z), B_vec(X, Y - h, Z)
        Bz_p, Bz_m = B_vec(X, Y, Z + h), B_vec(X, Y, Z - h)

        grad_B = np.array([
            (np.linalg.norm(Bx_p) - np.linalg.norm(Bx_m)) / (2.0 * h),
            (np.linalg.norm(By_p) - np.linalg.norm(By_m)) / (2.0 * h),
            (np.linalg.norm(Bz_p) - np.linalg.norm(Bz_m)) / (2.0 * h),
        ])

        db_dx = (Bx_p / np.linalg.norm(Bx_p) - Bx_m / np.linalg.norm(Bx_m)) / (2.0 * h)
        db_dy = (By_p / np.linalg.norm(By_p) - By_m / np.linalg.norm(By_m)) / (2.0 * h)
        db_dz = (Bz_p / np.linalg.norm(Bz_p) - Bz_m / np.linalg.norm(Bz_m)) / (2.0 * h)
        curl_b = np.array([db_dy[2] - db_dz[1], db_dz[0] - db_dx[2], db_dx[1] - db_dy[0]])

        B_star = B + (ALPHA_M * vpar / ALPHA_Q) * curl_b
        B_par_star = np.dot(bh, B_star)
        dX = (vpar * B_star + (mu / ALPHA_Q) * np.cross(bh, grad_B)) / B_par_star
        dvpar = -(mu / (ALPHA_M * B_par_star)) * np.dot(B_star, grad_B)
        return np.array([dX[0], dX[1], dX[2], dvpar])

    t1 = time.perf_counter()
    # Initialize GC at actual guiding center X0 = x0 + (v0 x bhat0) / omega_c_local
    gc_pos0 = pos0 + np.cross(vel0, bhat0) / (ALPHA_Q * B0_mag / ALPHA_M)
    sol = solve_ivp(
        gc_rhs, (0.0, T_total),
        np.array([gc_pos0[0], gc_pos0[1], gc_pos0[2], v_par0]),
        method="DOP853", rtol=1e-8, atol=1e-10, max_step=2e-7,
    )
    t_gc = time.perf_counter() - t1

    gc_R = np.hypot(sol.y[0], sol.y[1])
    gc_Z = sol.y[2]
    fo_Pphi = np.array(fo_Pphi)
    fo_E = np.array(fo_E)

    return {
        "fo_R": np.array(fo_R), "fo_Z": np.array(fo_Z),
        "gc_R": gc_R, "gc_Z": gc_Z,
        "max_dE_rel": float(np.max(np.abs(fo_E - fo_E[0]) / fo_E[0])),
        "max_dPphi_rel": float(np.max(np.abs(fo_Pphi - fo_Pphi[0]) / np.abs(fo_Pphi[0]))),
        "runtime_boris_s": round(t_boris, 4),
        "runtime_gc_s": round(t_gc, 4),
        "speedup_factor": round(t_boris / max(t_gc, 1e-6), 2),
    }


def run_confinement_ensemble(cfg, eps_rmp=0.0, delta_ripple=0.0, n_particles=200, T_target=20e-6, seed=42):
    rng = np.random.default_rng(seed)
    v0 = np.sqrt(2.0 * ALPHA_E_J / ALPHA_M)
    omega_c = ALPHA_Q * cfg["B0"] / ALPHA_M
    dt = 0.35 / omega_c
    n_steps = int(round(T_target / dt))
    T_max = n_steps * dt

    r_frac = rng.uniform(0.30, 0.88, n_particles)
    pol = rng.uniform(0.0, 2.0 * np.pi, n_particles)
    phi = rng.uniform(0.0, 2.0 * np.pi, n_particles)
    R = cfg["R0"] + r_frac * cfg["a"] * np.cos(pol + cfg["delta"] * np.sin(pol))
    Z = r_frac * cfg["kappa"] * cfg["a"] * np.sin(pol)
    x = R * np.cos(phi)
    y = R * np.sin(phi)
    z = Z.copy()

    Bx, By, Bz = b_xyz(x, y, z, cfg, eps_rmp, delta_ripple)
    Bm = np.sqrt(Bx * Bx + By * By + Bz * Bz)
    bhx, bhy, bhz = Bx / Bm, By / Bm, Bz / Bm

    # Perpendicular basis vectors
    e1x, e1y, e1z = bhy, -bhx, np.zeros_like(bhx)
    e1m = np.maximum(1e-9, np.hypot(e1x, e1y))
    e1x, e1y = e1x / e1m, e1y / e1m
    e2x = bhy * e1z - bhz * e1y
    e2y = bhz * e1x - bhx * e1z
    e2z = bhx * e1y - bhy * e1x

    cos_pitch = rng.uniform(-0.98, 0.98, n_particles)
    sin_pitch = np.sqrt(1.0 - cos_pitch ** 2)
    gyro = rng.uniform(0.0, 2.0 * np.pi, n_particles)

    vx = v0 * (cos_pitch * bhx + sin_pitch * (np.cos(gyro) * e1x + np.sin(gyro) * e2x))
    vy = v0 * (cos_pitch * bhy + sin_pitch * (np.cos(gyro) * e1y + np.sin(gyro) * e2y))
    vz = v0 * (cos_pitch * bhz + sin_pitch * (np.cos(gyro) * e1z + np.sin(gyro) * e2z))

    alive = np.ones(n_particles, dtype=bool)
    loss_times = np.full(n_particles, np.nan)
    times_out, surv_out = [0.0], [1.0]

    for step in range(1, n_steps + 1):
        idx = np.where(alive)[0]
        if idx.size == 0:
            break
        xn, yn, zn, vxn, vyn, vzn = boris_step_vec(
            x[idx], y[idx], z[idx], vx[idx], vy[idx], vz[idx], dt, cfg, eps_rmp, delta_ripple
        )
        x[idx], y[idx], z[idx] = xn, yn, zn
        vx[idx], vy[idx], vz[idx] = vxn, vyn, vzn

        out = rho_sq(np.hypot(xn, yn), zn, cfg) > 1.32
        if np.any(out):
            lost_idx = idx[out]
            alive[lost_idx] = False
            loss_times[lost_idx] = step * dt

        if step % 200 == 0:
            times_out.append(step * dt * 1e6)
            surv_out.append(float(np.mean(alive)))

    final_surv = float(np.mean(alive))
    loss_frac = 1.0 - final_surv
    prompt_cutoff = 0.25 * T_max
    prompt_loss = float(np.mean(np.nan_to_num(loss_times, nan=1e9) <= prompt_cutoff))

    if final_surv >= 0.999:
        loss_rate_s = 0.0
        tau_eff_us = float("inf")
    else:
        loss_rate_s = -np.log(max(final_surv, 1.0 / (2.0 * n_particles))) / T_max
        tau_eff_us = (1.0 / loss_rate_s) * 1e6

    return {
        "times_us": times_out,
        "survival": surv_out,
        "T_max_us": round(T_max * 1e6, 2),
        "loss_fraction": round(loss_frac, 4),
        "prompt_loss_fraction": round(prompt_loss, 4),
        "loss_rate_per_s": round(float(loss_rate_s), 1),
        "tau_eff_us": None if np.isinf(tau_eff_us) else round(float(tau_eff_us), 2),
    }


def run_numerical_benchmark(cfg):
    v0 = np.sqrt(2.0 * ALPHA_E_J / ALPHA_M)
    pitch = np.radians(60.0)
    R_init = cfg["R0"] + 0.35 * cfg["a"]
    B0_vec = np.array(b_xyz(R_init, 0.0, 0.0, cfg))
    bhat0 = B0_vec / np.linalg.norm(B0_vec)
    e1 = np.cross(bhat0, np.array([0.0, 0.0, 1.0]))
    e1 /= np.linalg.norm(e1)
    vel0 = v0 * np.cos(pitch) * bhat0 + v0 * np.sin(pitch) * e1
    s0 = np.array([R_init, 0.0, 0.0, vel0[0], vel0[1], vel0[2]])

    omega_c = ALPHA_Q * cfg["B0"] / ALPHA_M
    T_bench = 2.0e-6
    qm = ALPHA_Q / ALPHA_M

    def exact_rhs(_t, s):
        Bx, By, Bz = b_xyz(s[0], s[1], s[2], cfg)
        return np.array([
            s[3], s[4], s[5],
            qm * (s[4] * Bz - s[5] * By),
            qm * (s[5] * Bx - s[3] * Bz),
            qm * (s[3] * By - s[4] * Bx),
        ])

    ref = solve_ivp(exact_rhs, (0.0, T_bench), s0, method="DOP853", rtol=1e-12, atol=1e-13)
    ref_pos = ref.y[:3, -1]
    E0 = 0.5 * ALPHA_M * np.dot(s0[3:], s0[3:])

    omega_dts = [0.05, 0.10, 0.20, 0.40, 0.65]
    boris_pos_err, rk4_pos_err = [], []
    boris_e_err, rk4_e_err = [], []

    for wdt in omega_dts:
        n_steps = max(20, int(round(T_bench * omega_c / wdt)))
        dt = T_bench / n_steps

        # Boris
        x, y, z, vx, vy, vz = s0
        for _ in range(n_steps):
            x, y, z, vx, vy, vz = boris_step_vec(x, y, z, vx, vy, vz, dt, cfg)
        b_pos = np.array([x, y, z])
        b_E = 0.5 * ALPHA_M * (vx * vx + vy * vy + vz * vz)
        boris_pos_err.append(float(np.linalg.norm(b_pos - ref_pos)))
        boris_e_err.append(float(max(1e-16, abs(b_E - E0) / E0)))

        # RK4
        s = s0.copy()
        for _ in range(n_steps):
            s = rk4_step_scalar(s, dt, cfg)
        r_E = 0.5 * ALPHA_M * np.dot(s[3:], s[3:])
        rk4_pos_err.append(float(np.linalg.norm(s[:3] - ref_pos)))
        rk4_e_err.append(float(max(1e-16, abs(r_E - E0) / E0)))

    return {
        "omega_dt": omega_dts,
        "boris_pos_err_m": boris_pos_err,
        "rk4_pos_err_m": rk4_pos_err,
        "boris_energy_err": boris_e_err,
        "rk4_energy_err": rk4_e_err,
    }


def make_figures(poincare_clean, poincare_rmp, gc_res, sweep_res, bench_res):
    os.makedirs("figures", exist_ok=True)
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.25})

    # Fig 1: Poincaré Field-Line Topology
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.8), sharey=True)
    cfg = CONFIGS["MIT_SPARC"]
    th = np.linspace(0, 2 * np.pi, 180)
    R_lcfs = cfg["R0"] + cfg["a"] * np.cos(th + cfg["delta"] * np.sin(th))
    Z_lcfs = cfg["kappa"] * cfg["a"] * np.sin(th)

    for ax, (pR, pZ), title in zip(
        axes, [poincare_clean, poincare_rmp],
        ["Axisymmetric Field (ε_RMP = 0)", "Perturbed Field (ε_RMP = 0.018: m/n = 2/1 & 3/1)"]
    ):
        for s_idx in range(pR.shape[1]):
            ax.scatter(pR[:, s_idx], pZ[:, s_idx], s=1.8, alpha=0.85)
        ax.plot(R_lcfs, Z_lcfs, "k--", lw=1.2, label="LCFS")
        ax.set_title(title)
        ax.set_xlabel("Major Radius R (m)")
        ax.set_aspect("equal")
    axes[0].set_ylabel("Vertical Coordinate Z (m)")
    fig.suptitle("Field-Line Poincaré Cross-Section (φ = 0) — MIT SPARC Geometry", fontweight="bold")
    fig.tight_layout()
    fig.savefig("figures/fig1_poincare_topology.png", dpi=220)
    plt.close(fig)

    # Fig 2: Full-Orbit Boris vs. Littlejohn Guiding-Center Banana Orbit
    fig, ax = plt.subplots(figsize=(6.2, 5.4))
    ax.plot(R_lcfs, Z_lcfs, "k--", lw=1.2, label="LCFS")
    ax.plot(gc_res["fo_R"], gc_res["fo_Z"], color="#0284c7", lw=0.9, alpha=0.75, label="Full-Orbit Boris (3.5 MeV α)")
    ax.plot(gc_res["gc_R"], gc_res["gc_Z"], color="#ea580c", lw=1.8, label="Guiding-Center (B* DOP853)")
    ax.set_aspect("equal")
    ax.set_xlabel("Major Radius R (m)")
    ax.set_ylabel("Vertical Coordinate Z (m)")
    ax.set_title(f"Full-Orbit vs. Guiding-Center Banana Orbit (Speedup: {gc_res['speedup_factor']}x)")
    ax.legend(loc="upper right", fontsize=9)
    fig.tight_layout()
    fig.savefig("figures/fig2_guiding_center_benchmark.png", dpi=220)
    plt.close(fig)

    # Fig 3: Confinement Survival Curves & Perturbation Loss Rates
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.6))
    for key, label_cfg in CONFIGS.items():
        r = sweep_res["configs_axisym"][key]
        axes[0].plot(r["times_us"], [100 * s for s in r["survival"]], lw=2.0, label=f"{label_cfg['label']} ({100*r['loss_fraction']:.1f}% loss)")
    axes[0].set_title("Axisymmetric Alpha Survival Across Configurations")
    axes[0].set_xlabel("Time (μs)")
    axes[0].set_ylabel("Confined Alpha Fraction (%)")
    axes[0].set_ylim(0, 105)
    axes[0].legend(fontsize=8.5)

    pert_labels = list(sweep_res["sparc_perturbations"].keys())
    losses = [100 * sweep_res["sparc_perturbations"][k]["loss_fraction"] for k in pert_labels]
    prompts = [100 * sweep_res["sparc_perturbations"][k]["prompt_loss_fraction"] for k in pert_labels]
    x_pos = np.arange(len(pert_labels))
    axes[1].bar(x_pos - 0.18, losses, width=0.35, color="#dc2626", label="Total Loss (%)")
    axes[1].bar(x_pos + 0.18, prompts, width=0.35, color="#f59e0b", label="Prompt First-Orbit Loss (%)")
    axes[1].set_xticks(x_pos)
    axes[1].set_xticklabels(pert_labels, rotation=18, ha="right", fontsize=8.5)
    axes[1].set_ylabel("Alpha Loss Fraction (%)")
    axes[1].set_title("Impact of RMP & TF Ripple on SPARC Confinement")
    axes[1].legend(fontsize=8.5)
    fig.tight_layout()
    fig.savefig("figures/fig3_config_perturbation_confinement.png", dpi=220)
    plt.close(fig)

    # Fig 4: Numerical Validation vs. SciPy DOP853 Reference
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.4))
    w = bench_res["omega_dt"]
    axes[0].loglog(w, bench_res["boris_pos_err_m"], "o-", lw=2, label="Boris Pusher (2nd Order)")
    axes[0].loglog(w, bench_res["rk4_pos_err_m"], "s-", lw=2, label="RK4 Integrator (4th Order)")
    axes[0].set_xlabel("Dimensionless Timestep ωc Δt (rad)")
    axes[0].set_ylabel("Final Position Error vs. DOP853 (m)")
    axes[0].set_title("Trajectory Convergence vs. Reference Solver")
    axes[0].legend()

    axes[1].loglog(w, bench_res["boris_energy_err"], "o-", lw=2, label="Boris |ΔE/E0| (Symplectic)")
    axes[1].loglog(w, bench_res["rk4_energy_err"], "s-", lw=2, label="RK4 |ΔE/E0| (Secular Drift)")
    axes[1].set_xlabel("Dimensionless Timestep ωc Δt (rad)")
    axes[1].set_ylabel("Relative Kinetic Energy Error |ΔE/E0|")
    axes[1].set_title("Energy Conservation Across Timesteps")
    axes[1].legend()
    for ax in axes:
    ax.set_xticks(w)
    ax.set_xticklabels([f"{val:.2f}" for val in w])
    ax.xaxis.set_minor_formatter(plt.NullFormatter())
    fig.tight_layout()
    fig.savefig("figures/fig4_numerical_validation.png", dpi=220)
    plt.close(fig)


def main():
    os.makedirs("data", exist_ok=True)
    sparc = CONFIGS["MIT_SPARC"]

    print("1/4 Tracing Poincaré field-line topology (axisymmetric vs. RMP islands)...")
    p_clean = trace_poincare(sparc, eps_rmp=0.0)
    p_rmp = trace_poincare(sparc, eps_rmp=0.018)

    print("2/4 Running Full-Orbit Boris vs. Littlejohn Guiding-Center benchmark...")
    gc_res = run_guiding_center_vs_boris(sparc)
    print(f"    Boris |dE/E0| = {gc_res['max_dE_rel']:.2e}, |dPphi/Pphi0| = {gc_res['max_dPphi_rel']:.2e}, GC speedup = {gc_res['speedup_factor']}x")

    print("3/4 Running configuration & perturbation confinement experiments (N=200 alphas/case)...")
    sweep = {"configs_axisym": {}, "sparc_perturbations": {}}
    for key, cfg in CONFIGS.items():
        res = run_confinement_ensemble(cfg, eps_rmp=0.0, delta_ripple=0.0)
        sweep["configs_axisym"][key] = res
        print(f"    {key:10s}: loss={100*res['loss_fraction']:5.1f}%, prompt={100*res['prompt_loss_fraction']:5.1f}%, tau_eff={res['tau_eff_us']} us")

    pert_cases = [
        ("Axisymmetric", 0.0, 0.0),
        ("RMP 1%", 0.010, 0.0),
        ("RMP 2.5%", 0.025, 0.0),
        ("TF Ripple 1.5%", 0.0, 0.015),
        ("RMP 2% + Ripple 1.5%", 0.020, 0.015),
    ]
    for name, e_rmp, d_rip in pert_cases:
        res = run_confinement_ensemble(sparc, eps_rmp=e_rmp, delta_ripple=d_rip)
        sweep["sparc_perturbations"][name] = res
        print(f"    SPARC [{name:20s}]: loss={100*res['loss_fraction']:5.1f}%, rate={res['loss_rate_per_s']:8.1f}/s, tau_eff={res['tau_eff_us']} us")

    print("4/4 Benchmarking Boris & RK4 against SciPy DOP853 reference...")
    bench = run_numerical_benchmark(sparc)

    make_figures(p_clean, p_rmp, gc_res, sweep, bench)

    export = {
        "research_question": "How do magnetic configuration changes and field perturbations affect particle confinement in simplified tokamak geometries?",
        "guiding_center_benchmark": {
            "max_dE_rel": gc_res["max_dE_rel"],
            "max_dPphi_rel": gc_res["max_dPphi_rel"],
            "runtime_boris_s": gc_res["runtime_boris_s"],
            "runtime_gc_s": gc_res["runtime_gc_s"],
            "speedup_factor": gc_res["speedup_factor"],
        },
        "confinement_experiments": sweep,
        "numerical_validation": bench,
    }
    with open("data/research_results.json", "w", encoding="utf-8") as f:
        json.dump(export, f, indent=2)

    print("\nDone! Generated 4 plots in figures/ and exported data/research_results.json.")


if __name__ == "__main__":
    main()
