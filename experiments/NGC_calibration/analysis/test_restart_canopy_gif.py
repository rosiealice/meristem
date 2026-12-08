"""Tests for restart discovery across run and archive directories."""

import os
from pathlib import Path
from tempfile import TemporaryDirectory
import time
import unittest
from unittest.mock import patch

from plot_restart_canopy_gif import find_restarts


class RestartDiscoveryTests(unittest.TestCase):
    def test_merge_archive_and_run_with_settled_run_precedence(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            noresm, archive = root / "noresm", root / "archive"
            run = noresm / "site_retry1" / "run"
            rest = archive / "site_retry1" / "rest"
            run.mkdir(parents=True)

            def restart(folder, date, old=True):
                folder.mkdir(parents=True, exist_ok=True)
                path = folder / f"case.clm2_0001.r.{date}.nc"
                path.touch()
                if old:
                    os.utime(path, (time.time() - 300, time.time() - 300))
                return path

            first = restart(rest / "1851", "1851-01-01-00000")
            archived = restart(rest / "1852", "1852-01-01-00000")
            run_duplicate = restart(run, "1852-01-01-00000")
            fallback = restart(rest / "1853", "1853-01-01-00000")
            restart(run, "1853-01-01-00000", old=False)
            with patch("plot_restart_canopy_gif.NORESM", noresm), \
                 patch("plot_restart_canopy_gif.ARCHIVE", archive):
                case, found = find_restarts(run, 1)
            self.assertEqual(case, "case")
            self.assertEqual(found, [("1851-01-01-00000", first),
                                     ("1852-01-01-00000", run_duplicate),
                                     ("1853-01-01-00000", fallback)])
            self.assertNotEqual(run_duplicate, archived)

    def test_custom_run_does_not_read_unrelated_archive(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            run = root / "custom" / "site" / "run"
            archived = root / "archive" / "site" / "rest" / "1851"
            run.mkdir(parents=True)
            archived.mkdir(parents=True)
            path = archived / "case.clm2_0001.r.1851-01-01-00000.nc"
            path.touch()
            os.utime(path, (time.time() - 300, time.time() - 300))
            with patch("plot_restart_canopy_gif.NORESM", root / "noresm"), \
                 patch("plot_restart_canopy_gif.ARCHIVE", root / "archive"):
                self.assertEqual(find_restarts(run, 1), (None, []))


if __name__ == "__main__":
    unittest.main()
