from pathlib import Path
import sys
import numpy as np

parent_dir = Path(__file__).resolve().parents[1]
if str(parent_dir) not in sys.path:
    sys.path.insert(0, str(parent_dir))

import general_sim
import functions

HOST_PLANET_INDEX = 5  # index of host planet of moon (0=b,1=c,2=d,3=e,4=f,5=g)
planet_letters = {0: "b", 1: "c", 2: "d", 3: "e", 4: "f", 5: "g"}

# --- Test-Konfiguration ---------------------------------------------------
# Die 3 zu testenden Halbachsen (in Einheiten von R_Hill) hier eintragen:
TEST_SMA_VALUES = [0.1, 0.25, 0.4]   # <- anpassen

# Jede vierte Masse des vollen Arrays
MASS_STEP = 4
masses_to_test = functions.build_mass_array(points_per_decade=100)[::MASS_STEP]
# ---------------------------------------------------------------------------

# Index in TEST_SMA_VALUES wird von aussen übergeben (SLURM_ARRAY_TASK_ID, 0-2)
a_index = int(sys.argv[1])
i = round(float(TEST_SMA_VALUES[a_index]), 6)

# Ausgabe direkt neben das Skript, keine Simulationsdaten
BASE_DIR = Path(__file__).resolve().parent / f"test_planet_{planet_letters[HOST_PLANET_INDEX]}"
BASE_DIR.mkdir(parents=True, exist_ok=True)

resonance_dir = BASE_DIR / "resonance_breaking"
instability_dir = BASE_DIR / "instability_cases"
log_dir = BASE_DIR / "progress_logs"
for d in (resonance_dir, instability_dir, log_dir):
    d.mkdir(exist_ok=True)

resonance_path = resonance_dir / f"resonance_breaking_a={i:.6f}.csv"
instability_path = instability_dir / f"instability_cases_a={i:.6f}.csv"
log_path = log_dir / f"progress_a={i:.6f}.log"

entries = functions.load_log(log_path, masses_to_test)
if entries:
    print(f"a_index={a_index} (a={i}): {len(entries)} Massen bereits erledigt, mache weiter.")

for idx in range(len(entries), len(masses_to_test)):
    if all(b is not None for b in functions.first_breaks(entries)):
        print(f"a_index={a_index} (a={i}): alle Resonanzen gebrochen, fertig.")
        break

    j = masses_to_test[idx]
    sim = general_sim.setupSimulation(a=i, m=j, host_planet_idx=HOST_PLANET_INDEX)
    print(f'Simulation for a={i:.6f}, m={j:.6e} (index {idx+1}/{len(masses_to_test)})')

    try:
        # Rückgabewerte der Zeitreihen werden nicht gespeichert, nur break_year zählt
        *_, break_year, end_year, early_stop = \
            general_sim.simulation(sim, host_planet_idx=HOST_PLANET_INDEX)
    except general_sim.SimulationInstabilityError as e:
        fields = [str(idx), repr(float(j)), "unstable",
                  str(e.reason).replace(";", ":").replace("\n", " "), f"{float(e.year):.6f}", "-"]
        functions.append_log(log_path, fields)
        entries.append(fields)
        print(f"a={i}, m={j}: instabil ({e.reason}) bei t={e.year:.2f} Jahren")
        continue

    # KEIN safe_data(...) -> es werden keine Simulationsdaten geschrieben

    fields = [str(idx), repr(float(j)), "ok"] + [
        "None" if break_year[k] is None else f"{float(break_year[k]):.6f}"
        for k in ("psi1", "psi2", "psi3")
    ]
    functions.append_log(log_path, fields)
    entries.append(fields)

functions.write_outputs_from_log(entries, i, resonance_path, instability_path)