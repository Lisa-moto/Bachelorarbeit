import numpy as np

import sys
from pathlib import Path
from resonance_video import resolve_a, list_available_masses, select_masses, load_psi
SCRIPT_DIR = Path(__file__).resolve().parents[1]
if str(SCRIPT_DIR) not in sys.path:
	sys.path.insert(0, str(SCRIPT_DIR))
from functions import is_laplace_resonant   # Dateiname ggf. anpassen



A_INDEX = 80          # ggf. anpassen, oder a=... verwenden
M_TARGET = 3.02e-3
WINDOW_YEARS = 300    # wie im Video; None = alle gespeicherten Daten

a = resolve_a(a_index=A_INDEX)
available = list_available_masses(a)
(m, path), = select_masses(available, masses=[M_TARGET])
print(f"Datei: {path.name}  (m={m:.4e})")

years, psis = load_psi(path, WINDOW_YEARS)
print(f"Zeitfenster: {years.min():.1f} bis {years.max():.1f} yr, {len(years)} Punkte\n")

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