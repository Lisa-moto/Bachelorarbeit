import csv
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize, LogNorm
from matplotlib.lines import Line2D
from matplotlib.ticker import LogLocator, LogFormatterSciNotation
from pathlib import Path


# -----------------------------------------------------------------------------
# Pfade und Konstanten
# -----------------------------------------------------------------------------

SCRIPT_DIR = Path(__file__).resolve().parent

# Beide Testläufe (Reihenfolge: spätere überschreiben bei doppelten Massen frühere)
RUN_DIRS = [
    SCRIPT_DIR / "test_planet_g",     # Lauf 1: Massen bis 0.01
    SCRIPT_DIR / "test_2_planet_g",   # Lauf 2: Massen 0.01 bis 0.07
]

LOG_SUBDIR = "progress_logs"
LOG_GLOB = "progress_a=*.log"
LOG_DELIM = ";"

OUT_PATH = SCRIPT_DIR / "Plots_mass_test" / "mass_temperature_test_planet_g.png"

ANGLES = ("psi1", "psi2", "psi3")


def num(x):
    try:
        return float(x)
    except ValueError:   # "None" oder "-"
        return np.nan


def load_all_logs():
    """Alle (a, m)-Kombinationen aus allen Testläufen: sma, mass, status, psi1-3."""
    rows = []
    for run_dir in RUN_DIRS:
        log_dir = run_dir / LOG_SUBDIR
        if not log_dir.exists():
            print(f"Warnung: {log_dir} existiert nicht, wird übersprungen.")
            continue
        for log_file in sorted(log_dir.glob(LOG_GLOB)):
            # sma steht im Dateinamen: progress_a=0.200000.log
            sma = float(log_file.stem.split("=")[1])
            with open(log_file, newline="") as f:
                for r in csv.reader(f, delimiter=LOG_DELIM):
                    if len(r) < 6 or not r[0].strip().isdigit():
                        continue
                    rows.append(dict(
                        sma=sma, mass=float(r[1]), status=r[2],
                        psi1=num(r[3]), psi2=num(r[4]), psi3=num(r[5]),
                    ))
    df = pd.DataFrame(rows)
    # Doppelte (sma, Masse), z.B. 0.01 in beiden Läufen: der spätere Lauf gewinnt
    df["mass_key"] = df["mass"].map(lambda m: f"{m:.6e}")
    df = df.drop_duplicates(subset=["sma", "mass_key"], keep="last")
    return df.drop(columns="mass_key").reset_index(drop=True)


def plot_break_years(df, save_path=None, log_color=False,
                     cmap="viridis", c_nobreak="orange", c_unstable="grey"):
    """
    Drei Panels (psi1, psi2, psi3): sma (x) gegen Masse (y, log).
    Farbe = Jahr des Bruchs; kein Bruch und instabil haben eigene Farben.
    """
    ok = df["status"] == "ok"
    unstable = df["status"] == "unstable"
    sma_vals = np.sort(df["sma"].unique())

    # gemeinsame Farbskala für alle drei Panels
    years = np.concatenate([df.loc[ok, a].dropna().values for a in ANGLES])
    vmin, vmax = years.min(), years.max()
    norm = LogNorm(vmin=max(vmin, 1e-3), vmax=vmax) if log_color \
        else Normalize(vmin=vmin, vmax=vmax)

    fig, axes = plt.subplots(3, 1, figsize=(8, 16), sharex=True, sharey=True,
                             constrained_layout=True)

    # Bei nur wenigen sma-Werten sind breite Marker besser lesbar
    S = 250

    for ax, angle, lab in zip(axes, ANGLES, (r"$\Psi_1$", r"$\Psi_2$", r"$\Psi_3$")):
        broke = ok & df[angle].notna()
        nobreak = ok & df[angle].isna()

        ax.scatter(df.loc[nobreak, "sma"], df.loc[nobreak, "mass"],
                   s=S, marker="_", color=c_nobreak, linewidths=1.5)
        ax.scatter(df.loc[unstable, "sma"], df.loc[unstable, "mass"],
                   s=20, marker="x", color=c_unstable, linewidths=0.8)
        sc = ax.scatter(df.loc[broke, "sma"], df.loc[broke, "mass"],
                        c=df.loc[broke, angle], cmap=cmap, norm=norm,
                        s=S, marker="_", linewidths=1.5)

        ax.set_yscale("log")
        ax.yaxis.set_major_locator(LogLocator(base=10, numticks=20))
        ax.yaxis.set_major_formatter(LogFormatterSciNotation(base=10))
        ax.set_ylabel(r"mass in $m_{\text{g}}$")
        ax.set_title(f"Resonance breaking {lab}")
        ax.set_xticks(sma_vals)
        ax.grid(True, alpha=0.3)

    pad = 0.15 * (sma_vals.max() - sma_vals.min()) if len(sma_vals) > 1 else 0.05
    axes[0].set_xlim(sma_vals.min() - pad, sma_vals.max() + pad)
    axes[-1].set_xlabel(r"semi major axis in $R_{\text{Hill,g}}$")

    cbar = fig.colorbar(sc, ax=axes, pad=0.02)
    cbar.set_label("year of resonance break")

    handles = [
        Line2D([], [], marker="s", ls="", color=c_nobreak, label="no break"),
        Line2D([], [], marker="x", ls="", color=c_unstable, label="unstable"),
    ]
    axes[0].legend(handles=handles, loc="upper left", fontsize=8, framealpha=0.9)

    if save_path is not None:
        Path(save_path).parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(save_path, dpi=200, bbox_inches="tight")
    return fig, axes


df_all = load_all_logs()
print(df_all.groupby("sma")["mass"].agg(["count", "min", "max"]))
fig, axes = plot_break_years(df_all, save_path=OUT_PATH)