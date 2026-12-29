from pathlib import Path
import os, sys, traceback
import numpy as np

parent_dir = Path(__file__).resolve().parents[1]
if str(parent_dir) not in sys.path:
    sys.path.insert(0, str(parent_dir))

import general_sim
import functions

# ----------------------------------------------------------------------------
# Konfiguration
# ----------------------------------------------------------------------------
ROOT = Path("/pfs/10/project/bw16g002/Lisa/Masterarbeit/moon_around_all_planets")

PLANET_LETTERS = {0: "b", 1: "c", 2: "d", 3: "e", 4: "f", 5: "g"}
PLANET_ORDER = [0, 1, 2, 3, 5, 4]      # f (=4) zuletzt

# EIN m_crit pro Planet (für alle sma's). Massen >= m_crit -> Kette (aufsteigend,
# Abbruch wenn alle 3 Winkel gebrochen), Massen < m_crit -> Einzelläufe.
M_CRIT = {
    0: 5e-3,   # b   <- anpassen
    1: 5e-3,   # c
    2: 5e-3,   # d
    3: 3e-3,   # e
    4: 2e-3,   # f
    5: 5e-3,   # g
}

SINGLE_CHUNK = 20      # so viele Einzelmassen werden pro Lock/Task zusammengefasst

masses = functions.build_mass_array(points_per_decade=100)   # 404 Werte, aufsteigend
N_a = 200
sma_values = np.linspace(0.001, 0.5, N_a)

ARRAY_JOB_ID = os.environ.get("SLURM_ARRAY_JOB_ID", "local")
TASK_ID = os.environ.get("SLURM_ARRAY_TASK_ID", "0")
WORKER = f"{ARRAY_JOB_ID}_{TASK_ID}"


# ----------------------------------------------------------------------------
# Pfade
# ----------------------------------------------------------------------------
def planet_dir(p):
    return ROOT / f"planet_{PLANET_LETTERS[p]}"

def result_file(p, ai, idx):
    return planet_dir(p) / "results" / f"a={ai:03d}" / f"m={idx:03d}.csv"

def n_below(p):
    """Anzahl Massen < m_crit (= Index der ersten Kettenmasse)."""
    return int(np.searchsorted(masses, M_CRIT[p], side="left"))


# ----------------------------------------------------------------------------
# Aufgabenliste (deterministisch, bei allen Workern identisch)
# ----------------------------------------------------------------------------
def build_tasks():
    def chains(p):
        k = n_below(p)
        if k >= len(masses):
            return []
        return [("chain", p, ai, k, len(masses)) for ai in range(N_a)]

    def singles(p):
        k = n_below(p)
        return [("single", p, ai, s, min(s + SINGLE_CHUNK, k))
                for ai in range(N_a) for s in range(0, k, SINGLE_CHUNK)]

    main_planets, last_planets = PLANET_ORDER[:-1], PLANET_ORDER[-1:]
    tasks = []
    for group in (main_planets, last_planets):
        for p in group:
            tasks += chains(p)
        for p in group:
            tasks += singles(p)
    return tasks

def task_name(t):
    kind, p, ai, lo, hi = t
    return f"p{p}_a{ai:03d}_{kind}_{lo:03d}"


# ----------------------------------------------------------------------------
# Locking
# ----------------------------------------------------------------------------
def try_claim(lockdir, name):
    try:
        fd = os.open(lockdir / f"{name}.lock", os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    except FileExistsError:
        return False
    os.write(fd, (WORKER + "\n").encode())
    os.close(fd)
    return True

def release_own_locks(lockdir):
    """Nach --requeue: alte Locks dieses Workers (alter Lauf ist tot) entfernen."""
    for f in os.listdir(lockdir):
        try:
            with open(lockdir / f) as fh:
                if fh.read().strip() == WORKER:
                    os.unlink(lockdir / f)
        except OSError:
            pass


# ----------------------------------------------------------------------------
# Einzelner Lauf
# ----------------------------------------------------------------------------
def run_one(p, ai, idx):
    rf = result_file(p, ai, idx)
    if rf.exists():
        return rf.read_text().strip().split(";")

    a = round(float(sma_values[ai]), 6)
    m = masses[idx]
    print(f"[{WORKER}] planet {PLANET_LETTERS[p]} a={a:.6f} m={m:.6e} (a_idx={ai}, m_idx={idx})", flush=True)

    sim = general_sim.setupSimulation(a=a, m=m, host_planet_idx=p)
    try:
        ecc, sma, longitude, break_year = general_sim.simulation(sim, host_planet_idx=p)
    except general_sim.SimulationInstabilityError as e:
        fields = [str(idx), repr(float(m)), "unstable",
                  str(e.reason).replace(";", ":").replace("\n", " "), f"{float(e.year):.6f}", "-"]
        print(f"   -> instabil ({e.reason}) bei t={e.year:.2f} Jahren", flush=True)
    else:
        general_sim.safe_data(sim, ecc, sma, longitude, a, m, base_dir=planet_dir(p))
        fields = [str(idx), repr(float(m)), "ok"] + [
            "None" if break_year[k] is None else f"{float(break_year[k]):.6f}"
            for k in ("psi1", "psi2", "psi3")
        ]

    # Ergebnisdatei zuletzt schreiben: sie ist die "fertig"-Markierung
    rf.parent.mkdir(parents=True, exist_ok=True)
    functions.atomic_write_text(rf, ";".join(fields) + "\n")
    print(f"[{WORKER}] -> Lauf fertig: planet {PLANET_LETTERS[p]} "
          f"a={a:.6f} m={m:.6e} (status={fields[2]})", flush=True)
    return fields


def run_task(t):
    kind, p, ai, lo, hi = t
    if kind == "single":
        for idx in range(lo, hi):
            run_one(p, ai, idx)
    else:  # chain
        entries = []
        for idx in range(lo, hi):
            if all(b is not None for b in functions.first_breaks(entries)):
                break
            entries.append(run_one(p, ai, idx))

def task_done(t):
    kind, p, ai, lo, hi = t
    if kind == "single":
        return all(result_file(p, ai, i).exists() for i in range(lo, hi))
    return False   # Kette: run_task überspringt fertige Läufe selbst schnell


# ----------------------------------------------------------------------------
# Worker-Schleife
# ----------------------------------------------------------------------------
def main():
    ROOT.mkdir(parents=True, exist_ok=True)
    lockdir = ROOT / "locks" / ARRAY_JOB_ID
    lockdir.mkdir(parents=True, exist_ok=True)
    release_own_locks(lockdir)

    tasks = build_tasks()
    taken = set(os.listdir(lockdir))
    print(f"[{WORKER}] {len(tasks)} Tasks insgesamt", flush=True)

    for t in tasks:
        name = task_name(t)
        if f"{name}.lock" in taken or task_done(t):
            continue
        if not try_claim(lockdir, name):
            continue
        try:
            run_task(t)
        except Exception:
            err_dir = planet_dir(t[1]) / "errors"
            err_dir.mkdir(parents=True, exist_ok=True)
            with open(err_dir / f"{name}.err", "a") as f:
                f.write(traceback.format_exc())
            print(f"[{WORKER}] FEHLER in {name}, siehe errors/", flush=True)

    print(f"[{WORKER}] keine Tasks mehr, fertig.", flush=True)

if __name__ == "__main__":
    main()