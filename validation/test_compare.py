## @file test_compare.py
# @brief Test weather reconstruction and the numerical comparison criteria.
# @author Watson

## @namespace test_compare
# @brief Regression checks for the independent comparison harness.
import argparse
import csv
import datetime as dt
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from compare import MISSING, ROOT, compare, parse, weather_drivers, write_report

## @brief Optional driver commands for CTest and the full parity run.
DRIVERS = {}
## @brief One complete point, with all seven Ap entries.
POINT = "70178 64800 400 45 120 18 150 142 72 77 75 73 71 62 46"


## @brief Check that the parity harness detects invalid inputs and numerical drift.
class ComparisonTests(unittest.TestCase):
    ## @brief Replacing a report must leave a concurrent reader on its original version.
    @unittest.skipUnless(os.name == "posix", "Requires replacing an open file")
    def test_report_retry(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "reports" / "parity.json"
            write_report(path, {"suite": "daily"})
            with path.open("rb", buffering=0) as previous:
                prefix = previous.read(2)
                write_report(path, {"suite": "storm"})
                self.assertEqual(json.loads(prefix + previous.read()), {"suite": "daily"})
            self.assertEqual(json.loads(path.read_text()), {"suite": "storm"})

    ## @brief A short write during a retry must leave the previous report intact.
    @unittest.skipUnless(os.name == "posix", "Requires a per-process file size limit")
    def test_report_write_failure(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "parity.json"
            write_report(path, {"suite": "daily"})
            original = path.read_bytes()
            # Confine the file limit and signal handling to a child process.
            program = """
import errno, resource, signal, sys
from pathlib import Path
from compare import write_report
signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
resource.setrlimit(resource.RLIMIT_FSIZE, (128, 128))
try:
    write_report(Path(sys.argv[1]), {"payload": "x" * 4096})
except OSError as error:
    if error.errno != errno.EFBIG:
        raise
else:
    sys.exit("Expected report write to fail")
"""
            subprocess.run([sys.executable, "-B", "-c", program, str(path)],
                           cwd=Path(__file__).parent, check=True)
            self.assertEqual(path.read_bytes(), original)

    ## @brief Neither driver may join, discard or inherit fields from adjacent records.
    def test_driver_records(self):
        if not DRIVERS:
            self.skipTest("Supply --cpp or --fortran to test compiled drivers")
        for name, command in DRIVERS.items():
            padded = POINT.ljust(4096)
            valid = subprocess.check_output(command, cwd=command[0].parent, text=True,
                                            input=POINT + "\n" + padded)
            first, second = parse(valid, 2)
            self.assertEqual(first, second)
            for bad in ["", "70178 64800", "/", POINT + " 0", POINT.replace(" 400 ", ",, "),
                        POINT.replace(" 400 ", "\n400 "), POINT.replace(" 400 ", "+400 "),
                        POINT.replace(" 400 ", " 4+02 "), POINT.replace(" 400 ", " nan ")]:
                with self.subTest(driver=name, bad=bad):
                    result = subprocess.run(command, cwd=command[0].parent, text=True,
                                            input=POINT + "\n" + bad + "\n", capture_output=True)
                    self.assertNotEqual(result.returncode, 0)

    ## @brief A failed final write must surface even without a newline to prompt another read.
    @unittest.skipUnless(os.name == "posix", "Requires read-only stdout")
    def test_driver_output_failure(self):
        if "cpp" not in DRIVERS:
            self.skipTest("Supply --cpp to test the C++ driver")
        with open(os.devnull, "rb") as output:
            result = subprocess.run(DRIVERS["cpp"], input=POINT, text=True, stdout=output)
        self.assertEqual(result.returncode, 5)

    ## @brief Verify the Ap history across dates and reject an invalid bin.
    def test_weather_bins_across_midnight(self):
        with (ROOT / "tests/astroforces/synthetic.csv").open(newline="") as stream:
            rows = {dt.date.fromisoformat(r["DATE"]): r for r in csv.DictReader(stream)}
        day = dt.date(2026, 6, 27)
        self.assertEqual(weather_drivers(rows, day, 0), [150, 142, 72, 65, 63, 61, 59, 50, 34])
        self.assertEqual(weather_drivers(rows, day, 6), [150, 142, 72, 77, 75, 73, 71, 62, 46])
        rows[day]["AP1"] = "-1"
        with self.assertRaises(ValueError):
            weather_drivers(rows, day, 0)

    ## @brief Reject an incomplete pairing, nonfinite values and absent mass or temperature.
    def test_incomplete_or_invalid_comparisons(self):
        row = [1.] * 11
        for rows in [[], [row, row], [row[:-1]], [[float("nan")] + row[1:]]]:
            with self.subTest(rows=rows), self.assertRaises(ValueError):
                compare(["control"], [row], rows)
        for index in [5, 10]:
            observed = row.copy()
            observed[index] = MISSING
            with self.subTest(index=index), self.assertRaises(ValueError):
                compare(["control"], [observed], [observed])

    ## @brief Require exactly eleven finite fields for every input.
    def test_bad_rows(self):
        for text in ["", "1 " * 10, "1 " * 12, "1 " * 10 + "nan", "1 " * 10 + "inf"]:
            with self.subTest(text=text), self.assertRaises(ValueError):
                parse(text, 1)

    ## @brief Detect a shifted density or a species missing from only one result.
    def test_changed_value_and_missing_species(self):
        ref = [[1.] * 11]
        compare(["control"], ref, ref)
        for got, expected in [(2., 1.), (0., MISSING), (MISSING, 0.)]:
            with self.subTest(got=got), self.assertRaises(ValueError):
                compare(["control"], [[expected] + [1.]*10], [[got] + [1.]*10])


## @brief Select optional compiled drivers, then pass remaining arguments to unittest.
def main():
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument("--cpp", type=Path)
    parser.add_argument("--fortran", type=Path)
    args, remaining = parser.parse_known_args()
    if args.cpp:
        DRIVERS["cpp"] = [args.cpp.resolve(), ROOT / "data/msis21.parm", "daily"]
    if args.fortran:
        DRIVERS["fortran"] = [args.fortran.resolve(), "daily"]
    unittest.main(argv=[sys.argv[0], *remaining])


if __name__ == "__main__":
    main()
