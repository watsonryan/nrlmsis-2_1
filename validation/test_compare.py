## @file test_compare.py
# @brief Test weather reconstruction and the numerical comparison criteria.
# @author Watson

## @namespace test_compare
# @brief Regression checks for the independent comparison harness.
import csv
import datetime as dt
import unittest

from compare import MISSING, ROOT, compare, parse, weather_drivers


## @brief Check that the parity harness detects invalid inputs and numerical drift.
class ComparisonTests(unittest.TestCase):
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


if __name__ == "__main__":
    unittest.main()
