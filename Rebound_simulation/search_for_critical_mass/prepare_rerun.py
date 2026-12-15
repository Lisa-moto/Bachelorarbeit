from pathlib import Path
import sys
import shutil
import argparse

parent_dir = Path(__file__).resolve().parents[1]
if str(parent_dir) not in sys.path:
    sys.path.insert(0, str(parent_dir))

import functions

BASE_DIR = Path("/pfs/10/project/bw16g002/Lisa/Masterarbeit/critical_mass_search")
N_a = 200

log_dir = BASE_DIR / "progress_logs"
resonance_dir = BASE_DIR / "resonance_breaking"
instability_dir = BASE_DIR / "instability_cases"
backup_dir = BASE_DIR / "backup_before_psi3_fix"

masses_to_test = functions.build_mass_array(points_per_decade=100)


def first_psi3_break(entries):
    """Position (= Massen-Index) des ersten Eintrags, bei dem psi3 als gebrochen markiert wurde."""
    for pos, f in enumerate(entries):
        # Format ok-Eintrag: [idx, mass, "ok", psi1, psi2, psi3]
        if f[2] == "ok" and f[5] != "None":
            return pos
    return None


def main(apply):
    rerun = []
    print(f"{'a_idx':>5} {'restart':>8} {'bisher':>7} {'mass_restart':>14}")

    for a_index in range(N_a):
        log_path = log_dir / f"progress_a={a_index:03d}.log"
        if not log_path.exists():
            continue

        entries = functions.load_log(log_path, masses_to_test)
        pos = first_psi3_break(entries)
        if pos is None:
            continue  # psi3 war nie als gebrochen markiert -> nichts zu tun

        rerun.append(a_index)
        print(f"{a_index:5d} {pos:8d} {len(entries):7d} {masses_to_test[pos]:14.4e}")

        if not apply:
            continue

        # --- Backup (nur wenn noch keins existiert, damit ein 2. Aufruf nichts zerstört) ---
        backup_dir.mkdir(exist_ok=True)
        for src in (
            log_path,
            resonance_dir / f"resonance_breaking_a={a_index:03d}.csv",
            instability_dir / f"instability_cases_a={a_index:03d}.csv",
        ):
            dst = backup_dir / src.name
            if src.exists() and not dst.exists():
                shutil.copy2(src, dst)

        # --- Log kürzen: nur Einträge VOR dem ersten psi3-Bruch behalten ---
        keep = entries[:pos]
        functions.atomic_write_text(
            log_path, "".join(";".join(p) + "\n" for p in keep)
        )

    print(f"\n{len(rerun)} von {N_a} a-Werten müssen neu gerechnet werden.")

    if apply:
        out = BASE_DIR / "rerun_indices.txt"
        if out.exists():
            print(f"WARNUNG: {out} existiert schon, wird NICHT überschrieben "
                  f"(vermutlich schon ein --apply gelaufen).")
        else:
            out.write_text("\n".join(str(a) for a in rerun) + "\n")
            print(f"Indizes in {out} geschrieben. Array-Bereich: 0-{len(rerun)-1}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--apply", action="store_true")
    main(ap.parse_args().apply)