"""Focused tests for patch tree-height percentiles."""

import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import netCDF4
import matplotlib.pyplot as plt

from plot_mortality_restart_cohort_height import patch_crown_p95, read_cohorts, weighted_height_p95
from plot_niwot_cohort_crowns import (
    OTHER_LAND_USE, land_use_panels, patch_positions, plot_area_proportional, read_nocomp_pft,
    slide_age_positions, top_layer_mean,
)


class WeightedHeightTests(unittest.TestCase):
    def test_weight_changes_percentile(self):
        self.assertEqual(weighted_height_p95([20, 1, 10], [4, 95, 1]), 1)
        self.assertEqual(weighted_height_p95([20, 1, 10], [6, 93, 1]), 20)

    def test_zero_weight_does_not_contribute(self):
        self.assertEqual(weighted_height_p95([2, 100], [3, 0]), 2)
        self.assertIsNone(weighted_height_p95([2, 100], [0, 0]))
        self.assertIsNone(weighted_height_p95([], []))

    def test_invalid_input_rejected(self):
        with self.assertRaises(ValueError):
            weighted_height_p95([1, 2], [1, -1])
        with self.assertRaises(ValueError):
            weighted_height_p95([1], [1, 2])

    def test_patch_area_changes_percentile(self):
        self.assertEqual(patch_crown_p95([10, 20], [3, 1], 100), (20, 0))
        self.assertEqual(patch_crown_p95([10, 20], [3, 1], 10), (20, 20))
        self.assertEqual(patch_crown_p95([10], [5], 100), (10, 0))
        self.assertEqual(patch_crown_p95([10], [6], 100), (10, 10))
        self.assertEqual(patch_crown_p95([], [], 10), (None, 0))

    def test_invalid_crown_coverage_rejected(self):
        with self.assertRaises(ValueError):
            patch_crown_p95([10], [11], 10)

    def test_top_layer_mean_uses_crown_area(self):
        cohorts = [(1, 1, 2, 2, 10, 100, 1, 1),
                   (1, 2, 2, 2, 20, 1, 3, 1),
                   (1, 3, 2, 2, 40, 100, 20, 2)]
        self.assertEqual(top_layer_mean(cohorts), 17.5)
        self.assertIsNone(top_layer_mean([]))
        self.assertIsNone(top_layer_mean([(1, 1, 2, 2, 10, 1, 0, 1)]))

    def test_land_use_panels_start_each_group_on_a_new_row(self):
        patches = [(1, 1, 10), (2, 2, 20), (3, 3, 30), (4, 4, 40)]
        panels = land_use_panels(patches, {1: 2, 2: 1, 3: 3, 4: 1}, 3)
        self.assertEqual(panels, [(patches[1], "Primary"), (patches[3], "Primary"),
                                  None, (patches[0], "Secondary"), None, None])

    def test_patch_positions_are_consecutive_and_restart_for_each_land_use(self):
        patches = [(1, 1, 10), (2, 2, 20), (3, 3, 30), (4, 4, 40)]
        groups = patch_positions(patches, {1: 2, 2: 1, 3: 3, 4: 1})
        self.assertEqual(groups["Primary"], [(patches[1], 0), (patches[3], 20)])
        self.assertEqual(groups["Secondary"], [(patches[0], 0)])

    def test_other_land_use_patches_are_grouped_without_gaps(self):
        patches = [(1, 1, 10), (2, 2, 20), (3, 3, 30), (4, 4, 40)]
        groups = patch_positions(patches, {1: 3, 2: 5, 3: 3, 4: 0}, OTHER_LAND_USE)
        self.assertEqual(groups["Rangeland"], [(patches[0], 0), (patches[2], 10)])
        self.assertEqual(groups["Pasture"], [])
        self.assertEqual(groups["Cropland"], [(patches[1], 0)])

    def test_nocomp_pft_uses_patch_starts_including_empty_patches(self):
        with TemporaryDirectory() as directory:
            path = Path(directory) / "restart.nc"
            with netCDF4.Dataset(path, "w") as ds:
                ds.createDimension("slots", 4)
                counts = ds.createVariable("fates_CohortsPerPatch", "i4", ("slots",),
                                           fill_value=-1)
                labels = ds.createVariable("fates_nocomp_pft_label", "i4", ("slots",),
                                           fill_value=-1)
                counts[:] = [2, -1, 0, 1]
                labels[:] = [2, -1, 12, 6]
            self.assertEqual(read_nocomp_pft(path, 3), {1: 2, 2: 12, 3: 6})
            with self.assertRaises(ValueError):
                read_nocomp_pft(path, 4)

    def test_read_cohorts_can_include_non_trees(self):
        with TemporaryDirectory() as directory:
            path = Path(directory) / "restart.nc"
            with netCDF4.Dataset(path, "w") as ds:
                ds.createDimension("slots", 2)
                ds.createDimension("site", 1)
                ds.createVariable("fates_PatchesPerSite", "i4", ("site",))[:] = [1]
                for name, dtype, values in (
                    ("fates_CohortsPerPatch", "i4", [2, -1]),
                    ("fates_age", "f8", [5, 0]),
                    ("fates_pft", "i4", [2, 12]),
                    ("fates_height", "f8", [10, 1]),
                    ("fates_nplant", "f8", [5, 5]),
                    ("fates_area", "f8", [10, 0]),
                    ("fates_cohort_area", "f8", [4, 6]),
                    ("fates_canopy_layer", "i4", [1, 1]),
                ):
                    ds.createVariable(name, dtype, ("slots",))[:] = values
            trees, _ = read_cohorts(path, include_crown=True)
            all_cohorts, _ = read_cohorts(path, include_crown=True, include_non_trees=True)
            self.assertEqual([point[3] for point in trees], [2])
            self.assertEqual([point[3] for point in all_cohorts], [2, 12])

    def test_slide_age_labels_separate_crowded_patches(self):
        fig, ax = plt.subplots(figsize=(24, 13.5))
        try:
            ax.set_xlim(0, 1000)
            group = [((i, float(i), 10), (i - 1) * 10) for i in range(1, 7)]
            positions = slide_age_positions(ax, group, 1000, 28)
            texts = [ax.text(x, 1, f"{patch[1]:.1f}", ha="center", fontsize=28)
                     for ((patch, _), x) in zip(group, positions)]
            fig.canvas.draw()
            boxes = [text.get_window_extent(fig.canvas.get_renderer()) for text in texts]
            self.assertTrue(all(not left.overlaps(right) for left, right in zip(boxes, boxes[1:])))
            self.assertTrue(all(0 <= x <= 1000 for x in positions))
        finally:
            plt.close(fig)

    def test_all_land_use_plot_uses_total_grid_area_and_no_age_labels(self):
        patches = [(1, 0, 1), (2, 1, 2), (3, 2, 1),
                   (4, 3, 3), (5, 4, 1), (6, 5, 2)]
        labels = {index: index - 1 for index in range(1, 7)}
        nocomp = {index: 2 for index in range(1, 7)}
        points = [(index, 1, age, 2, 10, 1, 0.5, 1)
                  for index, age, _ in patches if index > 1]
        with TemporaryDirectory() as directory:
            with patch.object(plt, "close"), patch("matplotlib.figure.Figure.savefig"):
                plot_area_proportional("Test", "2100-01-01-00000", "Test_case", "", patches,
                                       labels, points, Path(directory), nocomp, True, True,
                                       False, True)
            fig = plt.gcf()
            try:
                self.assertEqual(len(fig.axes), 5)
                for ax, (_, _, area) in zip(fig.axes, patches[1:]):
                    self.assertAlmostEqual(ax.patches[0].get_width(), area / 10)
                    self.assertAlmostEqual(ax.patches[1].get_width(), 0.5 / 10)
                    self.assertEqual(len(ax.texts), 0)
                    self.assertAlmostEqual(ax.get_xlim()[1], 0.3)
            finally:
                plt.close(fig)

    def test_top_layer_plot_excludes_understory_and_uses_grass_scale(self):
        patches = [(index, index, 2) for index in range(1, 6)]
        labels = {index: index for index in range(1, 6)}
        nocomp = {index: 2 for index in range(1, 6)}
        points = []
        for index in range(1, 6):
            height = 1 if index >= 4 else 10
            points.extend([(index, 1, index, 2, height, 1, 0.5, 1),
                           (index, 2, index, 2, 4, 1, 0.5, 2)])
        with TemporaryDirectory() as directory:
            args = ("Test", "2100-01-01-00000", "Test_case", "", patches, labels,
                    points, Path(directory), nocomp, True, True, False, True, True)
            with patch.object(plt, "close"), patch("matplotlib.figure.Figure.savefig"):
                plot_area_proportional(*args)
            fig = plt.gcf()
            try:
                self.assertEqual([len(ax.patches) for ax in fig.axes], [2] * 5)
                self.assertEqual(fig.axes[3].get_ylim(), (0, 2))
                self.assertEqual(fig.axes[4].get_ylim(), (0, 2))
                self.assertGreater(fig.axes[0].get_ylim()[1], 10)
            finally:
                plt.close(fig)
            points.append((4, 3, 4, 2, 2.01, 1, 0.1, 1))
            with self.assertRaisesRegex(ValueError, "Pasture.*taller than 2 m"):
                plot_area_proportional(*args)


if __name__ == "__main__":
    unittest.main()
