## @file compare.py
# @brief Compare the C++ and Fortran drivers and record reproducible error statistics.
# @author Watson

## @namespace compare
# @brief Shared weather records, reference inputs and numerical acceptance criteria.
"""Compare paired NRL and C++ runs, including absent species, without external packages."""
import csv
import datetime as dt
import hashlib
import json
import math
import platform
import random
import statistics
import subprocess
import sys
import tempfile
from pathlib import Path

## @brief Repository root used to locate the shipped inputs and record source digests.
ROOT = Path(__file__).resolve().parents[1]
## @brief Legacy output order for species in cm⁻³, total mass in g/cm³ and temperature in K.
FIELDS = "he o n2 o2 ar rho h n o_anom no t".split()
## @brief Legacy sentinel for an unavailable species.
MISSING = 9.999e-38
## @brief Maximum relative error with the reference magnitude floored at 1e-30.
RTOL = 1e-8
## @brief Seed for identical daily and storm input sweeps.
SEED = 2026
## @brief Expected SHA-256 digest of the NRLMSIS 2.1 coefficient file.
PARM_HASH = "a322a749f368e73117dd20f3fdcf7389dabc5509f4c27073cc5580999381b508"


## @brief Reconstruct the flux pair and seven Ap entries for a UT bin.
# @param rows CelesTrak records indexed by calendar date.
# @param day Date of the evaluation.
# @param slot Zero-based three-hour bin within the day.
# @return Centered 81-day flux, previous-day flux, daily Ap, four bins and two eight-bin means.
# @throws ValueError If an index is invalid or a flux is nonpositive.
def weather_drivers(rows, day, slot):
    """Read Ap bins at and before a three-hour boundary, including previous dates."""
    ## @brief Read a finite weather index, allowing zero only for Ap.
    # @param date Date of the observation.
    # @param field CelesTrak column name.
    # @return Numeric value of the selected field.
    def value(date, field):
        v = float(rows[date][field])
        if not math.isfinite(v) or v < 0 or (field.startswith("F10") and v == 0):
            raise ValueError(f"Invalid {field} on {date}")
        return v

    ap = []
    for lag in range(20):
        offset, bin_index = divmod(slot - lag, 8)
        ap.append(value(day + dt.timedelta(days=offset), f"AP{bin_index + 1}"))
    return [value(day, "F10.7_OBS_CENTER81"),
            value(day - dt.timedelta(days=1), "F10.7_OBS"),
            value(day, "AP_AVG"), *ap[:4], sum(ap[4:12]) / 8, sum(ap[12:20]) / 8]


## @brief Construct all 2,928 inputs at the equator and Greenwich at 400 km.
# @param path CelesTrak CSV covering 29 December 2023 through 31 December 2024.
# @return Chronological driver records, one for each three-hour UT bin in 2024.
# @throws ValueError On missing or duplicate dates or unsupported flux types.
def weather_sweep(path):
    """Use a complete leap year and all of its UT bins at a fixed geodetic point."""
    rows = {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            if "2023-12-29" <= row["DATE"] < "2025-01-01":
                date = dt.date.fromisoformat(row["DATE"])
                if date in rows or row["F10.7_DATA_TYPE"] not in ("OBS", "INT"):
                    raise ValueError(f"Duplicate date or unsupported flux type on {date}")
                rows[date] = row
    start = dt.date(2024, 1, 1)
    for offset in range(-3, 366):
        date = start + dt.timedelta(days=offset)
        if date not in rows:
            raise ValueError(f"Missing weather on {date}")
    sweep = []
    for offset in range(366):
        day = start + dt.timedelta(days=offset)
        for slot in range(8):
            sweep.append([24001 + offset, 10800 * slot, 400, 0, 0, 3 * slot,
                          *weather_drivers(rows, day, slot)])
    return sweep


## @brief Build sea-level boundary cases, shipped fixtures and paired random sweeps.
# @return Input rows keyed by suite name, with seven Ap entries per row.
def suites():
    sea = [[70178, 64800, z, 0, 0, 18, 150, 150] + [4]*7 for z in (-1, -.001, 0, .001)]
    lines = (ROOT / "data/msis2.1_test_in.txt").read_text().splitlines()
    if lines[0].split() != "iyd sec alt glat glong stl f107a f107 Ap".split():
        raise ValueError("Unexpected input header")
    shipped = [s.split() for s in lines[1:]]
    if len(shipped) != 200 or any(len(r) != 9 or not all(map(math.isfinite, map(float, r)))
                                  for r in shipped):
        raise ValueError("Unexpected NRL input fixture")
    rng = random.Random(SEED)
    sweep = [[70000+rng.randint(1,365), rng.randint(0,86399), rng.uniform(.001,2000),
              rng.uniform(-90,90), rng.uniform(-180,180), 12, rng.randint(80,200),
              rng.randint(80,200)] + [rng.randint(1,100) for _ in range(7)]
             for _ in range(2500)]
    return {"sea": sea, "shipped": [r + [r[-1]]*6 for r in shipped],
            "daily": sweep, "storm": sweep}


## @brief Validate both the row count and all eleven fields of the driver output.
# @param text Whitespace-separated output from either driver.
# @param expected Number of input records sent to the driver.
# @return Parsed rows in legacy field order.
# @throws ValueError On malformed, incomplete, empty or nonfinite output.
def parse(text, expected):
    rows = [list(map(float, line.split())) for line in text.splitlines()]
    if len(rows) != expected or not rows or any(
            len(r) != len(FIELDS) or not all(map(math.isfinite, r)) for r in rows):
        raise ValueError(f"Expected {expected} rows of 11 finite numbers")
    return rows


## @brief Check species availability and guarded relative errors for paired outputs.
# @param inputs Original driver records used to identify the worst case.
# @param ref Fortran results in legacy order and units.
# @param actual Corresponding C++ results in the same order and units.
# @return Available count, error statistics and worst case per field when present.
# @throws ValueError On invalid data, mismatched availability or an error above tolerance.
def compare(inputs, ref, actual):
    if not inputs or len(inputs) != len(ref) or len(ref) != len(actual):
        raise ValueError("Comparison requires one result per input from each implementation")
    errors = {field: [] for field in FIELDS}
    for index, (expected, observed) in enumerate(zip(ref, actual)):
        for row in (expected, observed):
            if len(row) != len(FIELDS) or not all(map(math.isfinite, row)):
                raise ValueError(f"Invalid output for {inputs[index]}")
        for field, x, y in zip(FIELDS, expected, observed):
            if x == MISSING or y == MISSING:
                if x != y or field in ("rho", "t"):
                    raise ValueError(f"{field} availability mismatch {x} vs {y} at {inputs[index]}")
                continue
            error = abs(y-x) / max(abs(x), 1e-30)
            errors[field].append((error, index))
    report = {}
    for col, field in enumerate(FIELDS):
        values = sorted(errors[field])
        if not values:
            report[field] = {"available": 0}
            continue
        maximum, worst = values[-1]
        report[field] = {
            "available": len(values), "max": maximum,
            "median": statistics.median(e for e, _ in values),
            "p95": values[math.ceil(.95*len(values))-1][0],
            "worst_input": inputs[worst], "reference": ref[worst][col],
            "actual": actual[worst][col],
        }
        if maximum > RTOL:
            raise ValueError(f"{field} exceeds tolerance {RTOL} at {report[field]}")
    return report


## @brief Identify the bytes of an input file or executable.
# @param path File to read.
# @return Hexadecimal SHA-256 digest.
def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


## @brief Publish a complete JSON file, preserving the last success on a failed write.
# @param destination Output JSON path.
# @param report Successful suite results and provenance.
def write_report(destination, report):
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists() and not destination.is_file():
        raise ValueError(f"Expected a regular report file at {destination}")
    # Stage on the same filesystem so concurrent readers see one whole run.
    with tempfile.TemporaryDirectory(dir=destination.parent) as folder:
        staged = Path(folder) / "report.json"
        staged.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
        staged.replace(destination)


## @brief Run the selected suites and write their provenance and errors to JSON.
# @param work Directory containing both drivers, the build tree and coefficients.
# @param nrl Original Fortran source directory.
# @param destination Output report path.
# @param weather Optional CelesTrak CSV for the full 2024 comparison.
def main(work, nrl, destination, weather=None):
    parm = work / "msis21.parm"
    if digest(parm) != PARM_HASH:
        raise ValueError("Unexpected coefficient digest")
    compile_db = json.loads((work / "build/compile_commands.json").read_text())
    command = next(row["command"] for row in compile_db if row["file"].endswith("/calc.cpp"))
    compiler = next(line.split("=", 1)[1] for line in
                    (work / "build/CMakeCache.txt").read_text().splitlines()
                    if line.startswith("CMAKE_CXX_COMPILER:"))
    sources = [nrl / f"msis_{s}.F90" for s in "constants utils init gfn tfn dfn calc".split()]
    report = {
        "platform": platform.platform(), "machine": platform.machine(),
        "seed": SEED, "coefficients_sha256": PARM_HASH, "guarded_rtol": RTOL,
        "cxx_command": command.replace(str(ROOT), "<source>").replace(str(work), "<work>"),
        "fixture_sha256": digest(ROOT / "data/msis2.1_test_in.txt"),
        "cxx_version": subprocess.check_output([compiler, "--version"], text=True).splitlines()[0],
        "fortran_compiler": subprocess.check_output(["gfortran", "--version"], text=True).splitlines()[0],
        "fortran_flags": "-cpp -DDBLE -O0",
        "fortran_sha256": {p.name: digest(p) for p in sources},
        "cpp_sha256": {str(p.relative_to(ROOT)): digest(p) for pattern in
                       ("src/**/*.cpp", "src/**/*.hpp", "include/msis21/**/*.hpp", "validation/*.*")
                       for p in sorted(ROOT.glob(pattern))},
        "suites": {},
    }
    runs = suites()
    if weather is not None:
        report["weather_sha256"] = digest(weather)
        runs["weather_daily"] = runs["weather_storm"] = weather_sweep(weather)
    for name, rows in runs.items():
        mode = "storm" if name.endswith("storm") else "daily"
        data = "".join(" ".join(map(str, r)) + "\n" for r in rows)

        ## @brief Execute one driver on the current suite in the selected Ap mode.
        # @param cmd Executable and any arguments preceding the mode.
        # @return Checked rows in legacy field order.
        def run(*cmd):
            text = subprocess.check_output([*cmd, mode], cwd=work, input=data, text=True)
            return parse(text, len(rows))

        stats = compare(rows, run(work / "reference"), run(work / "build/msis21_compare", parm))
        altitudes = [float(r[2]) for r in rows]
        latitudes = [float(r[3]) for r in rows]
        report["suites"][name] = {
            "mode": mode, "rows": len(rows), "fields": stats,
            "altitude_km": [min(altitudes), max(altitudes)],
            "latitude_deg": [min(latitudes), max(latitudes)],
            "inputs_sha256": hashlib.sha256(data.encode()).hexdigest(),
        }
        print(f"{name:<8} n={len(rows):4}  max rho={stats['rho']['max']:.4g}  "
              f"max T={stats['t']['max']:.4g}  max all={max(s.get('max', 0) for s in stats.values()):.4g}")
    write_report(destination, report)
    count = sum(map(len, runs.values()))
    print(f"Passed all {count:,} cases. Report saved to {destination}")


if __name__ == "__main__":
    main(*(Path(p).resolve() for p in sys.argv[1:]))
