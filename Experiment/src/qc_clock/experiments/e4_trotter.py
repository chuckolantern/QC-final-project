"""E4: Trotter error convergence, first-order Lie-Trotter vs second-order Strang splitting.

Reference: exact exp(-iHt) (or exp of the full Lindblad Liouvillian) at the final time.
The unitary errors are compared with the commutator bounds of Childs et al., PRX 11, 011020 (2021):
  order 1 (A then B):  ||U_r - U|| <= (T dt / 2) ||[A, B]||
  order 2 (A/2 B A/2): ||U_r - U|| <= T dt^2 (||[B,[B,A]]|| / 12 + ||[A,[A,B]]|| / 24)
with A = local Y rotations, B = XX + ZZ coupling. A state error obeys
||rho_r - rho||_F <= ||rho_r - rho||_1 <= 2 ||U_r - U||.
"""

import numpy as np
from qiskit.quantum_info import DensityMatrix
from scipy.linalg import expm
from ..config import Config, Dissipation, Model, Simulation
from ..dissipation import collapse_operators, liouvillian
from ..model import hamiltonian, preparation
from .common import COLORS, Experiment, plt

DURATION_H = 48.0
STEPS = [0.8, 0.4, 0.2, 0.1, 0.05, 0.025]
CASES = [  # name, model, dissipation, label
    ("unitary_J0p01", Model(), Dissipation(), "H0, J = 0.01 (original defaults)"),
    ("unitary_J0p05", Model(j_x_per_h=0.05, j_z_per_h=0.05), Dissipation(), "H0, J = 0.05"),
    ("local_dephasing_J0p01", Model(), Dissipation(gamma_phi_per_h=0.01), "H0 + local dephasing γ = 0.01, J = 0.01"),
]
FLOOR = 1e-11  # below this the error is round-off, not Trotter error


def parts(model: Model):
    w1, w2 = 2 * np.pi / model.period_scn_h, 2 * np.pi / model.period_liver_h
    eye, x, y, z = np.eye(2), np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1.0, -1.0])
    a = w1 / 2 * np.kron(eye, y) + w2 / 2 * np.kron(y, eye)
    b = model.j_x_per_h * np.kron(x, x) + model.j_z_per_h * np.kron(z, z)
    return a, b


def comm(p, q):
    return p @ q - q @ p


def exact_final_state(config: Config) -> np.ndarray:
    h = hamiltonian(config.model).to_matrix()
    rho0 = DensityMatrix(preparation(config.initial)).data
    generator = liouvillian(h, collapse_operators(config.dissipation))
    vec = expm(generator * config.simulation.duration_h) @ rho0.reshape(-1, order="F")
    return vec.reshape(4, 4, order="F")


def main(root):
    exp = Experiment(root, "E4", "trotter_convergence", "Trotter error: Lie-Trotter vs Strang",
                     "How does the integration error at 48 h scale with the step size for first-order "
                     "Lie-Trotter and second-order Strang splitting, how does it depend on the coupling "
                     "(the commutator [A, B]), and how close is it to the Childs et al. commutator bound?")
    rows, curves, fits = [], {}, []
    for name, model, diss, label in CASES:
        a, b = parts(model)
        norm = lambda m: float(np.linalg.norm(m, 2))
        c1 = norm(comm(a, b))
        c2 = norm(comm(b, comm(b, a))) / 12 + norm(comm(a, comm(a, b))) / 24
        exact = None
        for order in (1, 2):
            errs, dts = [], []
            for dt in STEPS:
                config = Config(model=model, dissipation=diss,
                                simulation=Simulation(duration_h=DURATION_H, output_step_h=DURATION_H,
                                                      max_step_h=dt, trotter_order=order))
                if exact is None:
                    exact = exact_final_state(config)
                run_name = f"{name}_order{order}_dt{dt:g}".replace(".", "p")
                r = exp.run(run_name, config, f"{label}; order {order}; dt {dt:g} h")
                actual_dt = DURATION_H / r.integration_steps
                diff = r.density_matrices[-1] - exact
                frob = float(np.linalg.norm(diff))
                trace_distance = float(0.5 * np.abs(np.linalg.eigvalsh(diff)).sum())
                if diss.active:
                    bound = ""
                else:
                    bound = 2 * DURATION_H * (actual_dt / 2 * c1 if order == 1 else actual_dt ** 2 * c2)
                rows.append([name, order, actual_dt, r.integration_steps, r.circuit_depth, frob, trace_distance,
                             bound, frob / bound if bound else ""])
                errs.append(frob)
                dts.append(actual_dt)
            curves[(name, order)] = (np.array(dts), np.array(errs))
            usable = np.array(errs) > FLOOR
            slope = float(np.polyfit(np.log(np.array(dts)[usable]), np.log(np.array(errs)[usable]), 1)[0]) \
                if usable.sum() >= 2 else float("nan")
            fits.append([name, order, slope, int(usable.sum()), c1 if order == 1 else c2])
    exp.write_csv("summary.csv", ["case", "trotter_order", "dt_h", "steps", "circuit_depth", "frobenius_error",
                                  "trace_distance", "childs_bound_on_state_error", "error_over_bound"], rows)
    exp.write_csv("metrics/fitted_slopes.csv", ["case", "trotter_order", "loglog_slope", "points_used",
                                                "commutator_norm_used_in_bound"], fits)

    fig, axes = plt.subplots(1, len(CASES), figsize=(12, 3.8), sharey=True, constrained_layout=True)
    for ax, (name, model, diss, label) in zip(axes, CASES):
        for k, order in enumerate((1, 2)):
            dts, errs = curves[(name, order)]
            ax.loglog(dts, errs, "o-", color=COLORS[k], markeredgecolor="white",
                      label=f"order {order} ({'Lie-Trotter' if order == 1 else 'Strang'})")
            bounds = [r[7] for r in rows if r[0] == name and r[1] == order]
            if bounds and bounds[0] != "":
                ax.loglog(dts, bounds, ":", color=COLORS[k], linewidth=1.2, label=f"Childs bound, order {order}")
        ax.set(title=label, xlabel="Step size dt (h)")
        ax.set_xticks(STEPS, [f"{d:g}" for d in STEPS])
        ax.xaxis.set_minor_formatter(plt.NullFormatter())
    axes[0].set_ylabel("‖ρ_Trotter − ρ_exact‖_F at 48 h")
    axes[0].legend(fontsize=7, loc="lower right")
    exp.save_figure(fig, "convergence.png")

    slope_table = "\n".join(f"| {f[0]} | {f[1]} | {f[2]:.3f} | {f[3]} |" for f in fits)
    ratio = [r[8] for r in rows if r[8] != ""]
    exp.finish(
        "## Numbers\n\n"
        f"Final time {DURATION_H:g} h (the original baseline length), one output interval so dt is exactly "
        f"{STEPS} h. Reference: exact expm of H (unitary) or of the Lindblad Liouvillian (dephasing case). "
        f"Errors below {FLOOR:g} are excluded from the slope fit as round-off.\n\n"
        "| case | order | log-log slope | points used |\n|---|---|---|---|\n" + slope_table + "\n\n"
        f"- Measured state error / Childs commutator bound (unitary cases): {min(ratio):.2e} to {max(ratio):.2e} "
        "(a value ≤ 1 means the bound holds).\n"
        "- Every run: `summary.csv` (error, trace distance, bound, circuit depth). Figure: `figures/convergence.png`.\n",
        {"duration_h": DURATION_H, "steps_h": STEPS, "slope_fit_floor": FLOOR,
         "reference": "scipy.linalg.expm of the column-stacked Liouvillian (H only when no dissipation)",
         "bound_reference": "Childs et al., PRX 11, 011020 (2021), first- and second-order commutator bounds",
         "lie_trotter_order": "e^{-iB dt} e^{-iA dt}: local rotations first, then coupling; dissipator dt after"})
    return exp.dir
