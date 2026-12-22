"""Post-processing of saved density matrices: entanglement, correlations, mean field.

All functions take arrays in the simulator's conventions: density matrices in
|q_liver q_scn> order, Bloch arrays shaped (time, [SCN, liver], [X, Y, Z]).
"""

import numpy as np
from scipy.integrate import solve_ivp
from .config import Config

_YY = np.kron(np.array([[0, -1j], [1j, 0]]), np.array([[0, -1j], [1j, 0]]))


def concurrence(rho: np.ndarray) -> float:
    """Wootters (1998) concurrence of a two-qubit density matrix."""
    tilde = _YY @ rho.conj() @ _YY
    eig = np.linalg.eigvals(rho @ tilde).real
    lam = np.sqrt(np.clip(np.sort(eig)[::-1], 0, None))
    return float(max(0.0, lam[0] - lam[1] - lam[2] - lam[3]))


def von_neumann_entropy(rho: np.ndarray) -> float:
    """Entropy in bits."""
    eig = np.clip(np.linalg.eigvalsh(rho), 0, None)
    eig = eig[eig > 1e-15]
    return float(-np.sum(eig * np.log2(eig)))


def reduced_states(rho: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(rho_scn, rho_liver). Index order rho[liver, scn, liver', scn']."""
    r = rho.reshape(2, 2, 2, 2)
    return np.einsum("aiaj->ij", r), np.einsum("iaja->ij", r)


def entanglement_series(matrices: np.ndarray) -> dict[str, np.ndarray]:
    """Concurrence, subsystem entropies, global entropy and mutual information vs time."""
    out = {k: np.empty(len(matrices)) for k in
           ("concurrence", "entropy_scn", "entropy_liver", "entropy_global", "mutual_information")}
    for t, rho in enumerate(matrices):
        scn, liver = reduced_states(rho)
        out["concurrence"][t] = concurrence(rho)
        out["entropy_scn"][t] = von_neumann_entropy(scn)
        out["entropy_liver"][t] = von_neumann_entropy(liver)
        out["entropy_global"][t] = von_neumann_entropy(rho)
    out["mutual_information"] = out["entropy_scn"] + out["entropy_liver"] - out["entropy_global"]
    return out


def sliding_pearson(times: np.ndarray, a: np.ndarray, b: np.ndarray, window_h: float) -> tuple[np.ndarray, np.ndarray]:
    """Pearson coefficient of a and b over [t, t + window), the synchronization
    measure used by Giorgi et al. (2013). Returns window start times and C(t)."""
    step = times[1] - times[0]
    n = int(round(window_h / step))
    starts, values = [], []
    for i in range(0, len(times) - n):
        x, y = a[i:i + n], b[i:i + n]
        sx, sy = x.std(), y.std()
        starts.append(times[i])
        values.append(np.nan if sx < 1e-12 or sy < 1e-12 else float(np.mean((x - x.mean()) * (y - y.mean())) / (sx * sy)))
    return np.array(starts), np.array(values)


def initial_bloch(theta: float, phi: float) -> np.ndarray:
    """Bloch vector of RZ(phi) RY(theta)|0>."""
    return np.array([np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi), np.cos(theta)])


def mean_field(config: Config, times: np.ndarray) -> np.ndarray:
    """Product-state (classical) approximation of H0: two Bloch vectors in effective fields.

    For H = B.sigma, dr/dt = 2 B x r. SCN feels B1 = (Jx x2, w1/2, Jz z2); liver symmetric.
    Returns array shaped like Result.bloch. Unitary only (dissipation ignored).
    """
    m = config.model
    w1, w2 = 2 * np.pi / m.period_scn_h, 2 * np.pi / m.period_liver_h

    def rhs(_, y):
        r1, r2 = y[:3], y[3:]
        b1 = np.array([m.j_x_per_h * r2[0], w1 / 2, m.j_z_per_h * r2[2]])
        b2 = np.array([m.j_x_per_h * r1[0], w2 / 2, m.j_z_per_h * r1[2]])
        return np.concatenate([2 * np.cross(b1, r1), 2 * np.cross(b2, r2)])

    i = config.initial
    y0 = np.concatenate([initial_bloch(i.scn_theta, i.scn_phi), initial_bloch(i.liver_theta, i.liver_phi)])
    sol = solve_ivp(rhs, (times[0], times[-1]), y0, t_eval=times, method="DOP853", rtol=1e-11, atol=1e-12)
    return sol.y.T.reshape(len(times), 2, 3)


def flip_flop_prediction(config: Config) -> dict[str, float]:
    """Exact single-excitation (Y-basis) exchange for Jx = Jz = J.

    J(XX+ZZ) = 2J(s1+ s2- + h.c.) with s+- = (Z +- iX)/2, so the subspace
    {|+y,-y>, |-y,+y>} is a two-level problem with coupling 2J and splitting Delta.
    """
    m = config.model
    delta = 2 * np.pi / m.period_scn_h - 2 * np.pi / m.period_liver_h
    j = m.j_x_per_h
    omega = np.sqrt(delta ** 2 + 16 * j ** 2)
    return {"delta_rad_per_h": float(delta), "max_transfer": float(16 * j ** 2 / omega ** 2) if omega else 0.0,
            "exchange_angular_frequency": float(omega),
            "first_max_transfer_h": float(np.pi / omega) if omega else float("inf")}


def peak_times(times: np.ndarray, signal: np.ndarray, period_h: float, prominence: float = 0.2):
    """Times and heights of the maxima of a rhythm signal (plan 5.2: period from successive peaks).

    Peaks closer than half a period, or less prominent than `prominence`, are ignored; the
    endpoints are never peaks. Returns (times, heights)."""
    from scipy.signal import find_peaks
    step = times[1] - times[0]
    idx, _ = find_peaks(signal, prominence=prominence, distance=max(1, int(0.5 * period_h / step)))
    return times[idx], signal[idx]


def internal_phase_difference(scn_peaks: np.ndarray, liver_peaks: np.ndarray, start_guess_h: float,
                              window_h: float) -> list[tuple[float, float | None, int | None]]:
    """Plan 5.2 d_n = t_liver,n - t_scn,n, unwrapped by tracking.

    Each SCN peak is paired with the liver peak nearest to t_scn + d_previous (first guess
    `start_guess_h`). Returns (t_scn, d_n, index of the paired liver peak); no liver peak within
    `window_h` of the prediction gives (t_scn, None, None): phase not reliably defined."""
    pairs, guess = [], start_guess_h
    for t1 in scn_peaks:
        if len(liver_peaks) == 0:
            pairs.append((float(t1), None, None))
            continue
        k = int(np.argmin(np.abs(liver_peaks - (t1 + guess))))
        d = float(liver_peaks[k] - t1)
        if abs(d - guess) <= window_h:
            pairs.append((float(t1), d, k))
            guess = d
        else:
            pairs.append((float(t1), None, None))
    return pairs
