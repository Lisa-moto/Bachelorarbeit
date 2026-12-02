import numpy as np

import sys
from pathlib import Path
from resonance_video import resolve_a, list_available_masses, select_masses, load_psi
SCRIPT_DIR = Path(__file__).resolve().parents[1]
if str(SCRIPT_DIR) not in sys.path:
	sys.path.insert(0, str(SCRIPT_DIR))
from functions import is_laplace_resonant, is_laplace_resonant_new   # Dateiname ggf. anpassen



A_INDEX = 80          # ggf. anpassen, oder a=... verwenden
M_TARGET = 3.02e-3
WINDOW_YEARS = 300    # wie im Video; None = alle gespeicherten Daten

a = resolve_a(a_index=A_INDEX)
available = list_available_masses(a)
(m, path), = select_masses(available, masses=[M_TARGET])
print(f"Datei: {path.name}  (m={m:.4e})")

years, psis = load_psi(path, WINDOW_YEARS)
print(f"Zeitfenster: {years.min():.1f} bis {years.max():.1f} yr, {len(years)} Punkte\n")

"""
for i, psi in enumerate(psis, 1):
    ok, diag = is_laplace_resonant(psi, threshold_deg=179.0, return_diagnostics=True)
    print(f"psi{i}: resonant={ok}")
    print(f"   Amplitude (max |Abw.|): {diag['amplitude_deg']:.2f} deg")
    print(f"   zirk. Mittelwert:       {diag['mean_angle_deg']:.2f} deg")
    print(f"   zirk. Std:              {diag['circular_std_deg']:.2f} deg")

# Zusatz für psi3: wann tritt die maximale Abweichung auf?
psi = np.deg2rad(psis[2])
mean = np.arctan2(np.mean(np.sin(psi)), np.mean(np.cos(psi)))
delta = np.degrees(np.abs((psi - mean + np.pi) % (2 * np.pi) - np.pi))
k = np.argmax(delta)
print(f"\npsi3: maximale Abweichung {delta[k]:.1f} deg bei t = {years[k]:.1f} yr")
"""

diags = []
for i, psi in enumerate(psis, 1):
    ok, diag = is_laplace_resonant_new(psi, return_diagnostics=True)
    diags.append(diag)

    # Plausibilitätscheck für np.unwrap: größter Sprung zwischen zwei Samples
    step = np.abs(np.diff(np.unwrap(np.deg2rad(psi))))
    max_step_deg = np.degrees(step.max())

    print(f"psi{i}: resonant={ok}")
    print(f"   Amplitude (Halbbreite des Bogens): {diag['amplitude_deg']:.2f} deg")
    print(f"   Zentrum des Bogens:                {diag['center_angle_deg']:.2f} deg")
    print(f"   entrollte Spanne:                  {diag['unwrapped_span_deg']:.2f} deg"
          f"  (Grenze: 360 deg)")
    print(f"   zirk. Std:                         {diag['circular_std_deg']:.2f} deg")
    print(f"   max. Sprung pro Sample:            {max_step_deg:.2f} deg"
          f"{'  <-- Abtastung zu grob für unwrap!' if max_step_deg > 90 else ''}")

# Zusatz für psi3: wann tritt die maximale Abweichung vom Zentrum auf?
psi = np.deg2rad(psis[2])
center = np.deg2rad(diags[2]["center_angle_deg"])
delta = np.degrees(np.abs((psi - center + np.pi) % (2 * np.pi) - np.pi))
k = np.argmax(delta)
print(f"\npsi3: maximale Abweichung {delta[k]:.1f} deg bei t = {years[k]:.1f} yr")

"""
alt:
a_index=80, a=0.199095
Datei: a=0.199095_m=3.019952e-03.npz  (m=3.0200e-03)
Zeitfenster: 4700.0 bis 5000.0 yr, 15874 Punkte

psi1: resonant=False
   Amplitude (max |Abw.|): 179.99 deg
   zirk. Mittelwert:       179.75 deg
   zirk. Std:              97.45 deg
psi2: resonant=True
   Amplitude (max |Abw.|): 117.89 deg
   zirk. Mittelwert:       171.29 deg
   zirk. Std:              58.33 deg
psi3: resonant=False
   Amplitude (max |Abw.|): 179.07 deg
   zirk. Mittelwert:       60.30 deg
   zirk. Std:              56.85 deg

psi3: maximale Abweichung 179.1 deg bei t = 4739.2 yr
"""

"""
neu:
Datei: a=0.199095_m=3.019952e-03.npz  (m=3.0200e-03)
Zeitfenster: 4700.0 bis 5000.0 yr, 15874 Punkte

psi1: resonant=False
   Amplitude (Halbbreite des Bogens): 179.85 deg
   Zentrum des Bogens:                165.63 deg
   entrollte Spanne:                  642.24 deg  (Grenze: 360 deg)
   zirk. Std:                         97.45 deg
   max. Sprung pro Sample:            1.37 deg
psi2: resonant=True
   Amplitude (Halbbreite des Bogens): 109.33 deg
   Zentrum des Bogens:                162.74 deg
   entrollte Spanne:                  218.67 deg  (Grenze: 360 deg)
   zirk. Std:                         58.33 deg
   max. Sprung pro Sample:            1.75 deg
psi3: resonant=True
   Amplitude (Halbbreite des Bogens): 122.79 deg
   Zentrum des Bogens:                4.02 deg
   entrollte Spanne:                  245.58 deg  (Grenze: 360 deg)
   zirk. Std:                         56.85 deg
   max. Sprung pro Sample:            1.20 deg

psi3: maximale Abweichung 122.8 deg bei t = 4739.2 yr
"""
