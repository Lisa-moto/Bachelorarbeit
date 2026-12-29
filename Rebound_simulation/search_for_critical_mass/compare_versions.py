"""
compare_versions.py

Vergleicht general_sim.py (neu) mit general_sim_old.py (alt).
Beide Dateien und functions.py muessen im selben Ordner liegen.

Drei Tests:
  A) Anfangsbedingungen (ohne Integration, sekundenschnell):
     Wie gut liegt der Schwerpunkt Host+Mond auf der Soll-Periode P?
  B) Mittlere Perioden aus kurzer, fein aufgeloester Integration
     (Mond-Periode wird NICHT ueber l bestimmt, siehe Hinweis unten).
  C) Laengen und Laplace-Winkel mit der echten Ausgabeaufloesung
     (1 Datenpunkt pro Jahr): wie stark laufen alt und neu auseinander?

Aufruf:  python compare_versions.py
"""
import io
import sys
import importlib
from contextlib import redirect_stdout
from types import SimpleNamespace

import numpy as np
import rebound

sys.path.insert(0, ".")
NEW = importlib.import_module("general_sim")
OLD = importlib.import_module("general_sim_old")
FUNCS = NEW.functions            # echte functions.py, fuer Test C

# ----------------------------- Einstellungen -----------------------------
CASES = [
    # (host_idx, a [Hill-Radien], m [Hostmassen], Beschreibung)
    (2, 0.2, 1e-2, "Host d, m = 1% Hostmasse"),
    (4, 0.2, 1e-9,  "Host f, kleiner Mond (Referenz)"),
    (4, 0.2, 1e-3,  "Host f, m = 0.1% Hostmasse"),
]

RUN_TEST_A = True
RUN_TEST_B = True
RUN_TEST_C = True

YEARS_B = 10        # Laenge Test B in Jahren
DT_DAYS_B = 0.25    # Abtastung Test B (muss < P_min/2 = 0.95 d sein)
YEARS_C = 50        # Laenge Test C in Jahren (Laufzeit waechst linear)
ANGLES_IN_DEGREES = True   # True, falls functions.laplace_angles Grad liefert
# --------------------------------------------------------------------------

PLANETS = "bcdefg"
DUMMY_FUNCS = SimpleNamespace(
    laplace_angles=lambda l: (None, None, None),
    is_laplace_resonant=lambda psi: True,
)


def wrap(x):
    """Differenz auf [-pi, pi] abbilden."""
    return np.angle(np.exp(1j * np.asarray(x)))


def barycenter(p1, p2):
    M = p1.m + p2.m
    c = {k: (p1.m * getattr(p1, k) + p2.m * getattr(p2, k)) / M
         for k in ("x", "y", "z", "vx", "vy", "vz")}
    return rebound.Particle(m=M, **c)


# ------------------------------- Test A ----------------------------------
def helio_periods(mod, sim, h):
    """Heliozentrische Periode jedes Planeten; Host zaehlt als Host+Mond."""
    ps = sim.particles
    star = ps[0]
    out = np.zeros(6)
    for j in range(1, 7):
        body = barycenter(ps[j], ps[7]) if j == h + 1 else ps[j]
        out[j - 1] = body.orbit(primary=star, G=sim.G).P
    return out


def test_a(h, a, m):
    print("  Test A: heliozentrische Periode direkt nach setupSimulation")
    print("  (Abweichung zur Soll-Periode P in ppm; Host = Schwerpunkt Host+Mond)")
    res = {}
    for name, mod in (("alt", OLD), ("neu", NEW)):
        sim = mod.setupSimulation(a, m, h)
        res[name] = (helio_periods(mod, sim, h) / mod.P - 1) * 1e6
    print(f"  {'Planet':<8}{'alt [ppm]':>12}{'neu [ppm]':>12}")
    for j in range(6):
        mark = "  <- Host" if j == h else ""
        print(f"  {PLANETS[j]:<8}{res['alt'][j]:>12.2f}{res['neu'][j]:>12.2f}{mark}")


# ---------------------------- Laeufe (B und C) ----------------------------
def configure(mod, years, dt_days):
    n = int(round(years * 365.25 / dt_days)) + 1
    mod.times = np.linspace(0.0, years * 365.25 * mod.day_in_second, n)
    mod.Nsteps = n
    mod.CHECKPOINT_YEARS = []      # keine Zwischenchecks
    # mod.functions = DUMMY_FUNCS    # Laplace-Check im Lauf ueberspringen


def run(mod, h, a, m, years, dt_days):
    """Gibt (ecc, sma, lon, times_s) zurueck oder None bei Instabilitaet."""
    configure(mod, years, dt_days)
    sim = mod.setupSimulation(a, m, h)
    try:
        with redirect_stdout(io.StringIO()):
            ecc, sma, lon, _ = mod.simulation(sim, h)
    except Exception as err:       # z.B. SimulationInstabilityError
        print(f"    Lauf abgebrochen ({mod.__name__}): {err}")
        return None
    return ecc, sma, lon, mod.times.copy()


# ------------------------------- Test B ----------------------------------
def mean_periods(lon, t):
    P = np.zeros(6)
    for j in range(6):
        phi = np.unwrap(lon[:, j])
        slope = np.polyfit(t, phi, 1)[0]
        P[j] = 2 * np.pi / slope
    return P


def test_b(h, a, m):
    print(f"  Test B: mittlere Perioden ueber {YEARS_B} Jahre "
          f"(Abtastung {DT_DAYS_B} d)")
    out = {}
    for name, mod in (("alt", OLD), ("neu", NEW)):
        r = run(mod, h, a, m, YEARS_B, DT_DAYS_B)
        if r is None:
            return
        out[name] = r
    ecc_o, sma_o, lon_o, t = out["alt"]
    ecc_n, sma_n, lon_n, _ = out["neu"]
    P_o = mean_periods(lon_o, t)
    P_n = mean_periods(lon_n, t)
    Pt = OLD.P
    print(f"  {'Planet':<8}{'P_soll [d]':>12}{'alt-soll [ppm]':>16}"
          f"{'neu-soll [ppm]':>16}{'neu-alt [ppm]':>15}")
    for j in range(6):
        mark = "  <- Host" if j == h else ""
        print(f"  {PLANETS[j]:<8}{Pt[j]/OLD.day_in_second:>12.6f}"
              f"{(P_o[j]/Pt[j]-1)*1e6:>16.1f}"
              f"{(P_n[j]/Pt[j]-1)*1e6:>16.1f}"
              f"{(P_n[j]/P_o[j]-1)*1e6:>15.1f}{mark}")
    # Mond: mittleres a (in Hill-Radien) und e
    rh = NEW.Rh[h]
    for name, (ecc, sma, lon, _) in (("alt", out["alt"]), ("neu", out["neu"])):
        a_rh = sma[:, 6].mean() * NEW.AU / rh
        print(f"  Mond ({name}): <a> = {a_rh:.4f} R_H, <e> = {ecc[:, 6].mean():.4f}, "
              f"max e = {ecc[:, 6].max():.4f}")
    print("  (Mond-Periode wird nicht aus l bestimmt: sie liegt bei Stunden und waere "
          "bei dieser Abtastung aliased.)")


# ------------------------------- Test C ----------------------------------
def laplace(lon):
    psis = FUNCS.laplace_angles(lon)
    out = []
    for p in psis:
        p = np.asarray(p, dtype=float)
        out.append(np.deg2rad(p) if ANGLES_IN_DEGREES else p)
    return out


def amplitude(psi):
    """Maximale Abweichung vom zirkulaeren Mittelwert (Grad)."""
    mean = np.angle(np.mean(np.exp(1j * psi)))
    return np.degrees(np.max(np.abs(wrap(psi - mean))))


def test_c(h, a, m):
    print(f"  Test C: Laengen und Laplace-Winkel, {YEARS_C} Jahre, 1 Punkt/Jahr")
    out = {}
    for name, mod in (("alt", OLD), ("neu", NEW)):
        r = run(mod, h, a, m, YEARS_C, 365.25)
        if r is None:
            return
        out[name] = r
    lon_o, lon_n = out["alt"][2], out["neu"][2]
    n = lon_o.shape[0]
    fracs = (0.25, 0.5, 1.0)
    idx = [min(int(f * (n - 1)), n - 1) for f in fracs]

    print("  max |Delta l| ueber alle 6 Planeten [Grad] (neu - alt):")
    for f, i in zip(fracs, idx):
        d = np.degrees(np.abs(wrap(lon_n[i, :6] - lon_o[i, :6])))
        print(f"    t = {i:>4d} a: {d.max():8.3f}   (Planet {PLANETS[int(d.argmax())]})")

    try:
        psi_o, psi_n = laplace(lon_o), laplace(lon_n)
    except Exception as err:
        print(f"  Laplace-Winkel nicht berechenbar: {err}")
        return
    print("  Laplace-Winkel:")
    for k in range(3):
        dpsi = np.degrees(np.abs(wrap(psi_n[k] - psi_o[k])))
        print(f"    psi{k+1}: max |Delta psi| = {dpsi.max():8.3f} Grad, "
              f"Amplitude alt = {amplitude(psi_o[k]):7.2f}, "
              f"neu = {amplitude(psi_n[k]):7.2f} Grad")


# -------------------------------- main -----------------------------------
def main():
    for h, a, m, label in CASES:
        print("=" * 72)
        print(f"{label}:  host_idx={h}, a={a} R_H, m={m:g} Hostmassen")
        print("=" * 72)
        if RUN_TEST_A:
            test_a(h, a, m)
            print()
        if RUN_TEST_B:
            test_b(h, a, m)
            print()
        if RUN_TEST_C:
            test_c(h, a, m)
            print()


if __name__ == "__main__":
    main()
    
    
"""
========================================================================
Host b, winziger Mond (Referenz):  host_idx=0, a=0.15 R_H, m=1e-10 Hostmassen
========================================================================
  Test A: heliozentrische Periode direkt nach setupSimulation
  (Abweichung zur Soll-Periode P in ppm; Host = Schwerpunkt Host+Mond)
  Planet     alt [ppm]   neu [ppm]
  b              -0.00       -0.00  <- Host
  c              -0.00       -0.00
  d              -0.00       -0.00
  e              -0.00       -0.00
  f              -0.00       -0.00
  g              -0.00       -0.00

  Test B: mittlere Perioden ueber 10 Jahre (Abtastung 0.25 d)
  Planet    P_soll [d]  alt-soll [ppm]  neu-soll [ppm]  neu-alt [ppm]
  b           1.914558            65.9            65.9           -0.0  <- Host
  c           3.238450           -43.1           -43.1           -0.0
  d           6.557700            65.2            65.2           -0.0
  e           9.961881          -164.5          -164.5            0.0
  f          15.231915          -189.6          -189.6            0.0
  g          20.709500          -389.3          -389.3           -0.0
  Mond (alt): <a> = 0.1502 R_H, <e> = 0.0043, max e = 0.0071
  Mond (neu): <a> = 0.1502 R_H, <e> = 0.0043, max e = 0.0071
  (Mond-Periode wird nicht aus l bestimmt: sie liegt bei Stunden und waere bei dieser Abtastung aliased.)

  Test C: Laengen und Laplace-Winkel, 50 Jahre, 1 Punkt/Jahr
  max |Delta l| ueber alle 6 Planeten [Grad] (neu - alt):
    t =   12 a:    0.004   (Planet g)
    t =   25 a:    0.004   (Planet g)
    t =   50 a:    0.004   (Planet f)
  Laplace-Winkel:
    psi1: max |Delta psi| =    0.020 Grad, Amplitude alt =   66.77, neu =   66.76 Grad
    psi2: max |Delta psi| =    0.041 Grad, Amplitude alt =   41.11, neu =   41.15 Grad
    psi3: max |Delta psi| =    0.033 Grad, Amplitude alt =   14.11, neu =   14.11 Grad

========================================================================
Host b, m = 1% Hostmasse:  host_idx=0, a=0.15 R_H, m=0.01 Hostmassen
========================================================================
  Test A: heliozentrische Periode direkt nach setupSimulation
  (Abweichung zur Soll-Periode P in ppm; Host = Schwerpunkt Host+Mond)
  Planet     alt [ppm]   neu [ppm]
  b            -365.04       -0.14  <- Host
  c              -0.00       -0.00
  d              -0.00       -0.00
  e              -0.00       -0.00
  f              -0.00       -0.00
  g              -0.00       -0.00

  Test B: mittlere Perioden ueber 10 Jahre (Abtastung 0.25 d)
  Planet    P_soll [d]  alt-soll [ppm]  neu-soll [ppm]  neu-alt [ppm]
  b           1.914558          -299.7            65.7          365.5  <- Host
  c           3.238450           -43.4           -43.5           -0.2
  d           6.557700            65.3            65.3           -0.0
  e           9.961881          -164.4          -164.4            0.0
  f          15.231915          -189.6          -189.5            0.0
  g          20.709500          -389.2          -389.2            0.0
  Mond (alt): <a> = 0.1502 R_H, <e> = 0.0042, max e = 0.0070
  Mond (neu): <a> = 0.1502 R_H, <e> = 0.0042, max e = 0.0070
  (Mond-Periode wird nicht aus l bestimmt: sie liegt bei Stunden und waere bei dieser Abtastung aliased.)

  Test C: Laengen und Laplace-Winkel, 50 Jahre, 1 Punkt/Jahr
  max |Delta l| ueber alle 6 Planeten [Grad] (neu - alt):
    t =   12 a:   59.057   (Planet b)
    t =   25 a:   92.367   (Planet b)
    t =   50 a:  175.144   (Planet b)
  Laplace-Winkel:
    psi1: max |Delta psi| =    0.087 Grad, Amplitude alt =   66.82, neu =   66.84 Grad
    psi2: max |Delta psi| =    0.050 Grad, Amplitude alt =   41.12, neu =   41.17 Grad
    psi3: max |Delta psi| =    0.036 Grad, Amplitude alt =   14.16, neu =   14.17 Grad

========================================================================
Host e, m = 0.1% Hostmasse:  host_idx=3, a=0.3 R_H, m=0.001 Hostmassen
========================================================================
  Test A: heliozentrische Periode direkt nach setupSimulation
  (Abweichung zur Soll-Periode P in ppm; Host = Schwerpunkt Host+Mond)
  Planet     alt [ppm]   neu [ppm]
  b              -0.00       -0.00
  c              -0.00       -0.00
  d              -0.00       -0.00
  e             111.77       -0.04  <- Host
  f              -0.00       -0.00
  g              -0.00       -0.00

  Test B: mittlere Perioden ueber 10 Jahre (Abtastung 0.25 d)
  Planet    P_soll [d]  alt-soll [ppm]  neu-soll [ppm]  neu-alt [ppm]
  b           1.914558            65.7            66.0            0.3
  c           3.238450           -43.3           -43.0            0.3
  d           6.557700           121.5            65.2          -56.3
  e           9.961881          -153.7          -164.5          -10.8  <- Host
  f          15.231915          -158.5          -189.6          -31.1
  g          20.709500          -397.0          -389.4            7.6
  Mond (alt): <a> = 0.3012 R_H, <e> = 0.0379, max e = 0.0630
  Mond (neu): <a> = 0.3012 R_H, <e> = 0.0379, max e = 0.0630
  (Mond-Periode wird nicht aus l bestimmt: sie liegt bei Stunden und waere bei dieser Abtastung aliased.)

  Test C: Laengen und Laplace-Winkel, 50 Jahre, 1 Punkt/Jahr
  max |Delta l| ueber alle 6 Planeten [Grad] (neu - alt):
    t =   12 a:    8.183   (Planet d)
    t =   25 a:   12.074   (Planet c)
    t =   50 a:   37.723   (Planet c)
  Laplace-Winkel:
    psi1: max |Delta psi| =   36.134 Grad, Amplitude alt =   89.95, neu =   66.79 Grad
    psi2: max |Delta psi| =   24.008 Grad, Amplitude alt =   58.26, neu =   41.19 Grad
    psi3: max |Delta psi| =    8.310 Grad, Amplitude alt =   18.50, neu =   14.09 Grad
"""


"""
========================================================================
Host d, m = 1% Hostmasse:  host_idx=2, a=0.2 R_H, m=0.01 Hostmassen
========================================================================
  Test A: heliozentrische Periode direkt nach setupSimulation
  (Abweichung zur Soll-Periode P in ppm; Host = Schwerpunkt Host+Mond)
  Planet     alt [ppm]   neu [ppm]
  b              -0.00       -0.00
  c              -0.00       -0.00
  d             604.67       -0.28  <- Host
  e              -0.00       -0.00
  f              -0.00       -0.00
  g              -0.00       -0.00

  Test B: mittlere Perioden ueber 10 Jahre (Abtastung 0.25 d)
  Planet    P_soll [d]  alt-soll [ppm]  neu-soll [ppm]  neu-alt [ppm]
  b           1.914558            65.9            65.9            0.0
  c           3.238450            -7.3           -43.1          -35.8
  d           6.557700           334.1            64.3         -269.8  <- Host
  e           9.961881           139.3          -165.3         -304.6
  f          15.231915          -184.3          -190.5           -6.3
  g          20.709500          -484.1          -389.7           94.4
  Mond (alt): <a> = 0.2007 R_H, <e> = 0.0105, max e = 0.0169
  Mond (neu): <a> = 0.2007 R_H, <e> = 0.0105, max e = 0.0169
  (Mond-Periode wird nicht aus l bestimmt: sie liegt bei Stunden und waere bei dieser Abtastung aliased.)

  Test C: Laengen und Laplace-Winkel, 50 Jahre, 1 Punkt/Jahr
  max |Delta l| ueber alle 6 Planeten [Grad] (neu - alt):
    t =   12 a:   78.259   (Planet d)
    t =   25 a:  164.901   (Planet d)
    t =   50 a:  178.475   (Planet e)
  Laplace-Winkel:
    psi1: max |Delta psi| =  178.945 Grad, Amplitude alt =  177.73, neu =   66.31 Grad
    psi2: max |Delta psi| =   58.155 Grad, Amplitude alt =   26.51, neu =   41.24 Grad
    psi3: max |Delta psi| =   25.590 Grad, Amplitude alt =   26.40, neu =   14.02 Grad

========================================================================
Host f, kleiner Mond (Referenz):  host_idx=4, a=0.2 R_H, m=1e-09 Hostmassen
========================================================================
  Test A: heliozentrische Periode direkt nach setupSimulation
  (Abweichung zur Soll-Periode P in ppm; Host = Schwerpunkt Host+Mond)
  Planet     alt [ppm]   neu [ppm]
  b              -0.00       -0.00
  c              -0.00       -0.00
  d              -0.00       -0.00
  e              -0.00       -0.00
  f               0.00       -0.00  <- Host
  g              -0.00       -0.00

  Test B: mittlere Perioden ueber 10 Jahre (Abtastung 0.25 d)
  Planet    P_soll [d]  alt-soll [ppm]  neu-soll [ppm]  neu-alt [ppm]
  b           1.914558            65.9            65.9           -0.0
  c           3.238450           -43.1           -43.1           -0.0
  d           6.557700            65.2            65.2           -0.0
  e           9.961881          -164.5          -164.5           -0.0
  f          15.231915          -189.6          -189.6           -0.0  <- Host
  g          20.709500          -389.3          -389.3           -0.0
  Mond (alt): <a> = 0.1992 R_H, <e> = 0.0081, max e = 0.0138
  Mond (neu): <a> = 0.1992 R_H, <e> = 0.0081, max e = 0.0138
  (Mond-Periode wird nicht aus l bestimmt: sie liegt bei Stunden und waere bei dieser Abtastung aliased.)

  Test C: Laengen und Laplace-Winkel, 50 Jahre, 1 Punkt/Jahr
  max |Delta l| ueber alle 6 Planeten [Grad] (neu - alt):
    t =   12 a:    0.004   (Planet g)
    t =   25 a:    0.003   (Planet g)
    t =   50 a:    0.005   (Planet f)
  Laplace-Winkel:
    psi1: max |Delta psi| =    0.020 Grad, Amplitude alt =   66.77, neu =   66.76 Grad
    psi2: max |Delta psi| =    0.041 Grad, Amplitude alt =   41.11, neu =   41.15 Grad
    psi3: max |Delta psi| =    0.033 Grad, Amplitude alt =   14.11, neu =   14.11 Grad

========================================================================
Host f, m = 0.1% Hostmasse:  host_idx=4, a=0.2 R_H, m=0.001 Hostmassen
========================================================================
  Test A: heliozentrische Periode direkt nach setupSimulation
  (Abweichung zur Soll-Periode P in ppm; Host = Schwerpunkt Host+Mond)
  Planet     alt [ppm]   neu [ppm]
  b              -0.00       -0.00
  c              -0.00       -0.00
  d              -0.00       -0.00
  e              -0.00       -0.00
  f             272.71       -0.07  <- Host
  g              -0.00       -0.00

  Test B: mittlere Perioden ueber 10 Jahre (Abtastung 0.25 d)
  Planet    P_soll [d]  alt-soll [ppm]  neu-soll [ppm]  neu-alt [ppm]
  b           1.914558            65.9            65.9            0.0
  c           3.238450           -48.9           -43.0            5.8
  d           6.557700            78.6            65.2          -13.3
  e           9.961881           -45.5          -164.5         -119.0
  f          15.231915           -62.7          -189.7         -127.0  <- Host
  g          20.709500          -226.8          -389.5         -162.7
  Mond (alt): <a> = 0.1992 R_H, <e> = 0.0081, max e = 0.0137
  Mond (neu): <a> = 0.1992 R_H, <e> = 0.0081, max e = 0.0138
  (Mond-Periode wird nicht aus l bestimmt: sie liegt bei Stunden und waere bei dieser Abtastung aliased.)

  Test C: Laengen und Laplace-Winkel, 50 Jahre, 1 Punkt/Jahr
  max |Delta l| ueber alle 6 Planeten [Grad] (neu - alt):
    t =   12 a:   14.466   (Planet d)
    t =   25 a:   30.427   (Planet f)
    t =   50 a:   58.259   (Planet f)
  Laplace-Winkel:
    psi1: max |Delta psi| =   54.913 Grad, Amplitude alt =   84.79, neu =   66.81 Grad
    psi2: max |Delta psi| =   23.457 Grad, Amplitude alt =   26.83, neu =   41.20 Grad
    psi3: max |Delta psi| =   20.785 Grad, Amplitude alt =   19.25, neu =   14.11 Grad
"""
