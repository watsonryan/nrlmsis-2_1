#!/usr/bin/env python3
## @file plot_msis_profile.py
# @brief Plot total mass density and the atomic and anomalous oxygen profiles.
# @author Watson

## @namespace plot_msis_profile
# @brief Read vertical profiles from the model CLI and plot missing species as gaps.
"""Generate density and anomalous oxygen profile plots from msis21_profile_cli output."""

from __future__ import annotations

import argparse
import math
import subprocess
from pathlib import Path

import matplotlib.pyplot as plt


## @brief Read a vertical profile from the CLI, preserving gaps for missing species.
# @param cli_path Path to msis21_profile_cli.
# @param start_km First geodetic height in km.
# @param end_km Limit of the height sweep in km.
# @param step_km Positive distance between samples in km.
# @param parm_path Path to the model coefficient file.
# @return Heights in km and total, atomic O and anomalous O mass densities in g/cm³.
# @throws ValueError If a sample carries a failure status.
def run_profile(
    cli_path: Path, start_km: float, end_km: float, step_km: float,
    parm_path: Path = Path("data/msis21.parm"),
) -> tuple[list[float], list[float], list[float], list[float]]:
    cmd = [str(cli_path.resolve()), "--parm", str(parm_path), str(start_km), str(end_km), str(step_km)]
    out = subprocess.check_output(cmd, text=True)

    alt_km: list[float] = []
    rho_g_cm3: list[float] = []
    o_g_cm3: list[float] = []
    ao_g_cm3: list[float] = []

    for line in out.splitlines():
        if not line or line.startswith("#"):
            continue
        z_s, rho_s, o_s, ao_s, status_s = line.split()
        if status_s != "0":
            raise ValueError(f"Profile evaluation failed at {z_s} km with status {status_s}")
        alt_km.append(float(z_s))
        rho_g_cm3.append(float(rho_s))
        # NaN creates a gap in the Matplotlib curve for an unavailable species.
        o_g_cm3.append(math.nan if o_s == "NA" else float(o_s))
        ao_g_cm3.append(math.nan if ao_s == "NA" else float(ao_s))

    return alt_km, rho_g_cm3, o_g_cm3, ao_g_cm3


## @brief Write two plots with a shared height axis to the requested file.
# @return Zero after saving the figure.
def main() -> int:
    parser = argparse.ArgumentParser(description="Plot MSIS total density and anomalous oxygen profiles.")
    parser.add_argument("--cli", default="build/macos-debug/msis21_profile_cli", help="Path to msis21_profile_cli binary")
    parser.add_argument("--parm", type=Path, default=Path("data/msis21.parm"))
    parser.add_argument("--start-km", type=float, default=2000.0)
    parser.add_argument("--end-km", type=float, default=250.0)
    parser.add_argument("--step-km", type=float, default=25.0)
    parser.add_argument("--output", default="docs/figures/msis_profile_2000_250.png")
    args = parser.parse_args()

    cli_path = Path(args.cli)
    if not cli_path.exists():
        raise FileNotFoundError(f"CLI not found: {cli_path}")

    alt_km, rho_g_cm3, o_g_cm3, ao_g_cm3 = run_profile(
        cli_path, args.start_km, args.end_km, args.step_km, args.parm
    )
    if not alt_km:
        raise RuntimeError("No valid profile samples returned by CLI")

    fig, axes = plt.subplots(1, 2, figsize=(11, 7), sharey=True)

    axes[0].semilogx(rho_g_cm3, alt_km, color="#0f766e", lw=2.2)
    axes[0].set_xlabel("Total Density [g/cm^3]")
    axes[0].set_ylabel("Altitude [km]")
    axes[0].set_title("NRLMSIS Total Mass Density")
    axes[0].grid(True, which="both", ls="--", alpha=0.35)

    axes[1].semilogx(o_g_cm3, alt_km, color="#0369a1", lw=2.2, label="Atomic O")
    axes[1].semilogx(ao_g_cm3, alt_km, color="#b45309", lw=1.4, ls="--", label="Anomalous O")
    axes[1].set_xlabel("Oxygen Mass Density [g/cm^3]")
    axes[1].set_title("NRLMSIS Atomic vs Anomalous O")
    axes[1].grid(True, which="both", ls="--", alpha=0.35)
    axes[1].legend(loc="lower left")

    ymin = min(args.start_km, args.end_km)
    ymax = max(args.start_km, args.end_km)
    if ymin != ymax:
        axes[0].set_ylim(ymin, ymax)

    fig.suptitle(f"NRLMSIS 2.1 Profile ({ymax:g} km to {ymin:g} km)", fontsize=13)
    fig.tight_layout()

    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=200)
    print(out_path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
