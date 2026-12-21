from pathlib import Path
import functions

ROOT = Path("/pfs/10/project/bw16g002/Lisa/Masterarbeit/moon_around_all_planets")
PLANETS = ["b", "c", "d", "e", "f", "g"]
N_a = 200
N_MASSES = len(functions.build_mass_array(points_per_decade=100))


def read_csv_lines(path):
    lines = path.read_text().splitlines()
    return lines[0], lines[1:]


def merge(base, subdir, prefix, out_name, skip_a=frozenset()):
    header, rows, missing = None, [], []
    for a in range(N_a):
        if a in skip_a:
            continue
        p = base / subdir / f"{prefix}_a={a:03d}.csv"
        if not p.exists():
            missing.append(a)
            continue
        file_header, data = read_csv_lines(p)
        if header is None:
            header = file_header
        elif file_header != header:
            raise RuntimeError(f"{p}: Header weicht ab")
        rows += data
    if header is not None:
        functions.atomic_write_text(
            base / out_name,
            header + "\n" + "\n".join(rows) + ("\n" if rows else ""))
    return len(rows), missing


def find_fully_unstable(base):
    fully = set()
    for a in range(N_a):
        p = base / "instability_cases" / f"instability_cases_a={a:03d}.csv"
        if not p.exists():
            continue
        _, data = read_csv_lines(p)
        if len(data) == N_MASSES:
            fully.add(a)
    return fully


for letter in PLANETS:
    base = ROOT / f"planet_{letter}"
    if not base.exists():
        print(f"Planet {letter}: Ordner fehlt, übersprungen")
        continue
    fully_unstable = find_fully_unstable(base)
    n_res, miss_res = merge(base, "resonance_breaking", "resonance_breaking",
                            "resonance_breaking_ALL.csv", skip_a=fully_unstable)
    n_ins, miss_ins = merge(base, "instability_cases", "instability_cases",
                            "instability_cases_ALL.csv")
    print(f"Planet {letter}: Resonanz {n_res} Zeilen (fehlend: {miss_res}), "
          f"Instabilität {n_ins} Zeilen (fehlend: {miss_ins}), "
          f"komplett instabil: {sorted(fully_unstable)}")