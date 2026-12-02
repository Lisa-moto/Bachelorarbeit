import numpy as np


def is_laplace_resonant_old(phi_deg, threshold_deg=179.0, return_diagnostics=False):
    """
    Checks whether a Laplace angle time series (in degrees) is still resonant,
    i.e. librating rather than circulating.

    Parameters
    ----------
    phi_deg : array_like
        Time series of the Laplace angle in degrees (wrapped arbitrarily,
        e.g. [0, 360) or (-180, 180]).
    threshold_deg : float
        Amplitude threshold in degrees below which libration is assumed.
        The default is 179.0° rather than exactly 180° to avoid
        misinterpreting numerical noise at the separatrix as "barely resonant."
    return_diagnostics : bool
        If True, also return a dict with the amplitude, circular mean,
        and standard deviation.

    Returns
    -------
    bool (or (bool, dict) if return_diagnostics=True)
    """
    phi = np.deg2rad(np.asarray(phi_deg, dtype=float))

    # Circular mean (robust to 0/360 wrapping)
    mean_angle = np.arctan2(np.mean(np.sin(phi)), np.mean(np.cos(phi)))

    # Deviation from the mean, correctly wrapped to (-pi, pi]
    delta = (phi - mean_angle + np.pi) % (2 * np.pi) - np.pi

    amplitude_deg = np.degrees(np.max(np.abs(delta)))

    # Circular standard deviation as supplementary information (not a decision criterion)
    R = np.hypot(np.mean(np.sin(phi)), np.mean(np.cos(phi)))
    circ_std_deg = np.degrees(np.sqrt(-2 * np.log(R))) if R > 0 else np.inf

    is_resonant = amplitude_deg < threshold_deg

    if return_diagnostics:
        return is_resonant, {
            "amplitude_deg": amplitude_deg,
            "mean_angle_deg": np.degrees(mean_angle) % 360,
            "circular_std_deg": circ_std_deg,
        }
    return is_resonant

def is_laplace_resonant_new(phi_deg, return_diagnostics=False):
    phi = np.deg2rad(np.asarray(phi_deg, dtype=float))
    phi = phi[np.isfinite(phi)]
    if phi.size < 2:
        raise ValueError("Minumum 2 valid samples required.")

    # Criterion: Has the unwrapped phase ever completed a full revolution?
    span = np.ptp(np.unwrap(phi))
    is_resonant = bool(span < 2 * np.pi)

    # Diagnostics: Arc covered by φ on the circle (largest gap)
    s = np.sort(np.mod(phi, 2 * np.pi))
    gaps = np.diff(np.r_[s, s[0] + 2 * np.pi])
    arc = 2 * np.pi - gaps.max()
    i = gaps.argmax()
    center = (s[(i + 1) % s.size] + arc / 2) % (2 * np.pi)   # Center of the occupied arc

    if return_diagnostics:
        R = min(np.hypot(np.mean(np.sin(phi)), np.mean(np.cos(phi))), 1.0)
        return is_resonant, {
            "amplitude_deg": np.degrees(arc / 2),          # Half-width of the arc
            "center_angle_deg": np.degrees(center),
            "unwrapped_span_deg": np.degrees(span),
            "circular_std_deg": np.degrees(np.sqrt(-2 * np.log(R))) if R > 0 else np.inf,
        }
    return is_resonant