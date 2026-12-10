"""Focused tests for the 3D wood-product depiction."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import netCDF4
import numpy as np

from plot_restart_canopy_3d import log_pile_geometry, read_pft_names, read_wood_product


class WoodProductTests(unittest.TestCase):
    def test_pft_names_use_default_parameters(self):
        names = read_pft_names()
        self.assertEqual(names[2], "needleleaf evergr. extratrop. tree")
        self.assertEqual(names[15], "generic crop")

    def test_reads_grid_cell_pool_and_rejects_missing(self):
        with TemporaryDirectory() as directory:
            path = Path(directory) / "restart.nc"
            with netCDF4.Dataset(path, "w") as dataset:
                dataset.createDimension("gridcell", 1)
                variable = dataset.createVariable("prod100c_g", "f8", ("gridcell",))
                variable[:] = [48.5]
            self.assertEqual(read_wood_product(path), 48.5)
            empty = Path(directory) / "empty.nc"
            with netCDF4.Dataset(empty, "w"):
                pass
            with self.assertRaisesRegex(ValueError, "missing prod100c_g"):
                read_wood_product(empty)

    def test_log_volume_scales_with_pool_and_fits_secondary_strip(self):
        full = log_pile_geometry(8, 8, 100, 4)
        half = log_pile_geometry(4, 8, 100, 4)
        self.assertEqual(len(full), 6)
        volume = lambda logs: sum(np.pi * radius ** 2 * length
                                  for _, _, radius, length in logs)
        self.assertAlmostEqual(volume(half) / volume(full), 0.5)
        self.assertLessEqual(max(x + radius for x, _, radius, _ in full), 4)
        self.assertEqual(log_pile_geometry(0, 8, 100, 4), [])


if __name__ == "__main__":
    unittest.main()
