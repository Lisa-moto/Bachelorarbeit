import numpy as np
from all_planets_main import (ROOT, PLANET_LETTERS, PLANET_ORDER, masses,
                                   sma_values, N_a, n_below, planet_dir)
import functions

for p in PLANET_ORDER:
    pdir = planet_dir(p)
    (pdir / "resonance_breaking").mkdir(parents=True, exist_ok=True)
    (pdir / "instability_cases").mkdir(parents=True, exist_ok=True)
    k, n = n_below(p), len(masses)
    miss_single, open_chains = 0, 0

    for ai in range(N_a):
        d = pdir / "results" / f"a={ai:03d}"
        entries = []
        if d.exists():
            for f in d.glob("m=*.csv"):
                fields = f.read_text().strip().split(";")
                if len(fields) == 6:
                    entries.append(fields)
        entries.sort(key=lambda e: int(e[0]))
        present = {int(e[0]) for e in entries}

        miss_single += sum(1 for i in range(k) if i not in present)
        chain = [e for e in entries if int(e[0]) >= k]
        contiguous = {int(e[0]) for e in chain} == set(range(k, k + len(chain)))
        all_broken = all(b is not None for b in functions.first_breaks(chain))
        if k < n and not (contiguous and (all_broken or len(chain) == n - k)):
            open_chains += 1

        a = round(float(sma_values[ai]), 6)
        functions.write_outputs_from_log(
            entries, a,
            pdir / "resonance_breaking" / f"resonance_breaking_a={ai:03d}.csv",
            pdir / "instability_cases" / f"instability_cases_a={ai:03d}.csv")

    print(f"Planet {PLANET_LETTERS[p]}: fehlende Einzelläufe={miss_single}, unvollständige Ketten={open_chains}")