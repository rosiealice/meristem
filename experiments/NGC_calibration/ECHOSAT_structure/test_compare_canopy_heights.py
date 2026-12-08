import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import netCDF4

import compare_canopy_heights as comparison


class CanopyComparisonTests(unittest.TestCase):
    def test_layer_one_and_uncovered_area(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "restart.nc"
            with netCDF4.Dataset(path, "w") as ds:
                ds.createDimension("column", 1)
                ds.createDimension("cohort", 3)
                ds.createVariable("fates_PatchesPerSite", "i4", ("column",))[:] = [1]
                ds.createVariable("fates_CohortsPerPatch", "i4", ("cohort",), fill_value=-9999)[:] = [3, -9999, -9999]
                for name, values, dtype in (
                    ("fates_area", [100, 0, 0], "f8"),
                    ("fates_cohort_area", [30, 40, 70], "f8"),
                    ("fates_height", [10.5, 1.5, 22.5], "f8"),
                    ("fates_canopy_layer", [1, 1, 2], "i4"),
                    ("fates_pft", [1, 12, 1], "i4"),
                ):
                    ds.createVariable(name, dtype, ("cohort",))[:] = values
            hist, uncovered, total = comparison.model(path)
            self.assertEqual(hist, {10: 0.3, 1: 0.4})
            self.assertAlmostEqual(uncovered, 0.3)
            self.assertEqual(total, 100)

    def test_latest_date_is_common_to_all_members(self):
        with tempfile.TemporaryDirectory() as directory, patch.object(comparison, "BASE", Path(directory)):
            case = "Hurdal_ngc_lh_ninst"
            run = Path(directory) / "noresm" / case / "run"
            run.mkdir(parents=True)
            for member in range(1, 11):
                (run / f"{case}.clm2_{member:04d}.r.2200-01-01-00000.nc").touch()
            (run / f"{case}.clm2_0001.r.2250-01-01-00000.nc").touch()
            date, paths = comparison.restarts("Hurdal", "ngc_lh_ninst", "latest")
            self.assertEqual(date, "2200-01-01-00000")
            self.assertEqual(len(paths), 10)
            with self.assertRaises(FileNotFoundError):
                comparison.restarts("Hurdal", "ngc_lh_ninst", "2250-01-01-00000")


if __name__ == "__main__":
    unittest.main()
