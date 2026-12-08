"""Focused tests for latest-restart canopy plots."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import matplotlib.pyplot as plt
import netCDF4

from plot_latest_mortality_crowns import latest_member_restart, read_site_locations
from plot_niwot_cohort_crowns import patch_positions, plot_area_proportional, read_nocomp_pft
from restart_crown_data import read_cohorts


class LatestCanopyTests(unittest.TestCase):
    def test_patch_order_is_pft_then_age_within_land_use(self):
        patches = [(1, 4, 10), (2, 1, 20), (3, 2, 30), (4, 1, 40), (5, 0, 5)]
        groups = patch_positions(patches, {1: 1, 2: 1, 3: 1, 4: 1, 5: 2},
                                 {1: "Primary", 2: "Secondary"},
                                 {1: 2, 2: 13, 3: 2, 4: 2, 5: 13})
        self.assertEqual(groups["Primary"], [(patches[3], 0), (patches[2], 40),
                                              (patches[0], 70), (patches[1], 80)])
        self.assertEqual(groups["Secondary"], [(patches[4], 0)])

    def test_latest_member_restart_considers_both_cases(self):
        found = {"ngc_lh_ninst": {1: {"2200-01-01-00000": Path("baseline")}},
                 "ngc_lh_ninst_appf": {1: {"2100-02-01-00000": Path("appf")}}}
        with patch("plot_latest_mortality_crowns.available_restarts",
                   side_effect=lambda site, suffix: found[suffix]):
            self.assertEqual(latest_member_restart("Site"),
                             ("2200-01-01-00000", "ngc_lh_ninst", Path("baseline")))
            found["ngc_lh_ninst_appf"][1]["2200-01-01-00000"] = Path("appf_latest")
            self.assertEqual(latest_member_restart("Site"),
                             ("2200-01-01-00000", "ngc_lh_ninst_appf", Path("appf_latest")))

    def test_restart_reader_handles_non_trees_and_empty_patch_labels(self):
        with TemporaryDirectory() as directory:
            path = Path(directory) / "restart.nc"
            with netCDF4.Dataset(path, "w") as ds:
                ds.createDimension("slots", 3)
                ds.createDimension("site", 1)
                ds.createVariable("fates_PatchesPerSite", "i4", ("site",))[:] = [2]
                for name, dtype, values in (
                    ("fates_CohortsPerPatch", "i4", [2, -1, 0]),
                    ("fates_age", "f8", [5, 0, 10]),
                    ("fates_pft", "i4", [2, 13, -1]),
                    ("fates_height", "f8", [10, 1, 0]),
                    ("fates_nplant", "f8", [5, 5, 0]),
                    ("fates_area", "f8", [10, 0, 5]),
                    ("fates_cohort_area", "f8", [4, 6, 0]),
                    ("fates_canopy_layer", "i4", [1, 1, -1]),
                    ("fates_nocomp_pft_label", "i4", [2, -1, 14]),
                ):
                    ds.createVariable(name, dtype, ("slots",))[:] = values
            trees, _ = read_cohorts(path, include_crown=True)
            all_cohorts, _ = read_cohorts(path, include_crown=True, include_non_trees=True)
            self.assertEqual([point[3] for point in trees], [2])
            self.assertEqual([point[3] for point in all_cohorts], [2, 13])
            self.assertEqual(read_nocomp_pft(path, 2), {1: 2, 2: 14})

    def test_site_locations_reject_duplicate_and_invalid_coordinates(self):
        with TemporaryDirectory() as directory:
            path = Path(directory) / "locations.csv"
            path.write_text("site,lat,lon,country\nA,40.0329,-105.5464,USA\n")
            self.assertEqual(read_site_locations(path), {"A": ("USA", 40.0329, -105.5464)})
            path.write_text("site,lat,lon,country\nA,40,1,USA\nA,41,2,USA\n")
            with self.assertRaisesRegex(ValueError, "duplicate"):
                read_site_locations(path)
            path.write_text("site,lat,lon,country\nA,91,1,USA\n")
            with self.assertRaisesRegex(ValueError, "invalid"):
                read_site_locations(path)

    def test_top_layer_only_and_grid_fraction(self):
        patches = [(1, 0, 1)] + [(index, index, 2) for index in range(2, 7)]
        labels = {index: index - 1 for index in range(1, 7)}
        nocomp = {index: 2 for index in range(1, 7)}
        points = []
        for index in range(2, 7):
            height = 1 if index >= 5 else 10
            points.extend([(index, 1, index, 2, height, 1, 0.5, 1),
                           (index, 2, index, 2, 4, 1, 0.5, 2)])
        with TemporaryDirectory() as directory:
            args = ("Test", "2100-01-01-00000", "Test_case", "", patches, labels,
                    points, Path(directory), nocomp, True, True, False, True, True)
            with patch.object(plt, "close"), patch("matplotlib.figure.Figure.savefig"):
                plot_area_proportional(*args, group_pft=True)
            fig = plt.gcf()
            try:
                self.assertEqual(len(fig.axes), 5)
                self.assertEqual(fig.axes[-1].get_xlabel(), "Cumulative patch area / grid-cell area")
                self.assertEqual([text.get_text() for text in fig.texts],
                                 ["Primary", "Secondary", "Rangeland", "Pasture", "Cropland", "Test"])
                self.assertAlmostEqual(fig.subplotpars.top, 0.92)
                for ax in fig.axes:
                    self.assertEqual(len(ax.patches), 2)
                    self.assertAlmostEqual(ax.patches[0].get_width(), 2 / 11)
                    self.assertAlmostEqual(ax.patches[1].get_width(), 0.5 / 11)
                    self.assertEqual(len(ax.texts), 0)
                self.assertEqual(fig.axes[3].get_ylim(), (0, 2))
                self.assertEqual(fig.axes[4].get_ylim(), (0, 2))
                self.assertGreater(fig.axes[0].get_ylim()[1], 10)
            finally:
                plt.close(fig)
            points.append((5, 3, 5, 2, 2.01, 1, 0.1, 1))
            with self.assertRaisesRegex(ValueError, "Pasture.*taller than 2 m"):
                plot_area_proportional(*args, group_pft=True)

    def test_location_is_next_to_title_without_changing_plot_height(self):
        patches = [(1, 0, 10)]
        points = [(1, 1, 0, 2, 10, 1, 5, 1)]
        with TemporaryDirectory() as directory:
            with patch.object(plt, "close"), patch("matplotlib.figure.Figure.savefig"):
                plot_area_proportional("Test_Site", "2100-01-01", "case", "", patches,
                                       {1: 1}, points, Path(directory), {1: 2},
                                       True, True, False, True, True,
                                       location=("USA", 40.0329, -105.5464))
            fig = plt.gcf()
            try:
                title, location = fig.texts[-2:]
                self.assertEqual(title.get_text(), "Test Site")
                self.assertEqual(location.get_text(), "USA · 40.0329°N, 105.5464°W")
                self.assertEqual(title.get_position()[1], location.get_position()[1])
                self.assertAlmostEqual(fig.subplotpars.top, 0.92)
            finally:
                plt.close(fig)


if __name__ == "__main__":
    unittest.main()
