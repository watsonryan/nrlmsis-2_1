## @file check_year.py
# @brief Validate the Astroforces drag pipeline at every three-hour boundary in 2024.
# @author Watson

## @namespace check_year
# @brief End-to-end checks for SI atmospheric results and the zero-wind drag formula.
"""Compare Astroforces drag_batch_cli against NRL MSISCALC at every 2024 UT bin."""
import argparse
import csv
import datetime as dt
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

## @brief Repository root containing the standalone Fortran driver and comparison utilities.
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "validation"))
from compare import PARM_HASH, RTOL, digest, parse, weather_sweep


## @brief Compare CLI density, temperature, dynamic pressure and along-track acceleration.
# @param work Directory containing states.csv and the compiled Fortran reference.
# @param cli Path to the Astroforces drag_batch_cli executable.
# @param weather CelesTrak CSV supplied to Astroforces.
# @param parm Coefficient file supplied to Astroforces.
# @param rows Independent reference inputs in three-hour order from 1 January 2024.
# @param mode Daily or storm geomagnetic forcing.
# @return Row count and worst relative error with its epoch and drivers for each field.
# @throws ValueError On model, row, epoch, status or numerical disagreement.
def check(work, cli, weather, parm, rows, mode):
    model = "nrlmsis-storm" if mode == "storm" else "nrlmsis"
    output = work / "batch.csv"
    subprocess.run([cli, work / "states.csv", output, "csv", model, parm, "zero", "", weather],
                   check=True, cwd=work)
    inputs = "".join(" ".join(map(str, row)) + "\n" for row in rows)
    reference = subprocess.check_output([work / "reference", mode], input=inputs, text=True, cwd=work)
    expected = parse(reference, len(rows))
    with output.open(newline="") as stream:
        metadata = next(stream)
        if f",model={model}," not in metadata:
            raise ValueError(f"Unexpected batch model for {mode}")
        actual = list(csv.DictReader(stream))
    if len(actual) != len(rows):
        raise ValueError(f"{mode} returned {len(actual)} rows for {len(rows)} states")

    # Fortran driver uses CGS mass. The drag pipeline exposes SI mass and pressure.
    worst = {}
    for index, (row, ref) in enumerate(zip(actual, expected)):
        epoch = 1704067200 + index * 10800
        if row["status"] != "ok" or float(row["epoch_utc_s"]) != epoch:
            raise ValueError(f"Unexpected {mode} row at {epoch}: {row}")
        rho = ref[5] * 1000
        pressure = 0.5 * rho * 7670**2
        fields = {"rho_kg_m3": rho, "temp_k": ref[10], "q_pa": pressure,
                  "ay_mps2": -pressure * 12 * 2.2 / 1200}
        for name, value in fields.items():
            observed = float(row[name])
            error = abs(observed - value) / max(abs(value), 1e-30)
            if not math.isfinite(error) or error > RTOL:
                raise ValueError(f"{mode} {epoch} {name}: {observed} vs {value}")
            if name not in worst or error > worst[name]["max_relative"]:
                worst[name] = dict(max_relative=error, unix_seconds=epoch, reference=value,
                                   observed=observed, drivers=rows[index])
    return {"rows": len(rows), "fields": worst}


## @brief Compile the independent NRL driver and save daily and storm results to JSON.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cli", type=Path, help="Astroforces drag_batch_cli")
    parser.add_argument("nrl", type=Path, help="Original NRLMSIS 2.1 Fortran source directory")
    parser.add_argument("weather", type=Path, help="CelesTrak CSV covering 2023-12-29 through 2024")
    parser.add_argument("report", type=Path)
    args = parser.parse_args()
    cli, nrl, weather = (p.resolve() for p in (args.cli, args.nrl, args.weather))
    parm = nrl / "msis21.parm"
    if digest(parm) != PARM_HASH:
        raise ValueError("Unexpected NRLMSIS coefficient file")
    rows = weather_sweep(weather)
    sources = [nrl / f"msis_{part}.F90" for part in "constants utils init gfn tfn dfn calc".split()]
    sources.append(ROOT / "validation/reference.F90")
    report = {"weather_sha256": digest(weather), "cli_sha256": digest(cli),
              "coefficients_sha256": PARM_HASH, "rtol": RTOL,
              "fortran_sha256": {p.name: digest(p) for p in sources}}
    with tempfile.TemporaryDirectory() as folder:
        work = Path(folder)
        (work / "msis21.parm").write_bytes(parm.read_bytes())
        subprocess.run(["gfortran", "-cpp", "-DDBLE", "-O0", "-o", "reference", *sources],
                       cwd=work, check=True)
        with (work / "states.csv").open("w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            start = dt.datetime(2024, 1, 1, tzinfo=dt.timezone.utc)
            for i in range(len(rows)):
                writer.writerow([int(start.timestamp()) + i * 10800, 6778137, 0, 0, 0, 7670, 0])
        for mode in ("daily", "storm"):
            result = check(work, cli, weather, parm, rows, mode)
            report[mode] = result
            print(mode, result["rows"], "cases passed, max relative density error",
                  result["fields"]["rho_kg_m3"]["max_relative"])
    args.report.parent.mkdir(parents=True, exist_ok=True)
    args.report.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
