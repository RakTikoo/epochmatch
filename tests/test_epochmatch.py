"""Tests for epochmatch.

Run with:  python3 run_tests.py
"""

import io
import os
import sys
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

import numpy as np
from astropy.coordinates import SkyCoord
from astropy import units as u
from astropy.table import MaskedColumn, Table

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from epochmatch.cli import main as cli_main
from epochmatch.core import EpochMatchError, match_tables, propagate_positions


def make_table(ids, ra, dec, pmra=None, pmdec=None):
    t = Table()
    t["id"] = ids
    t["ra"] = ra
    t["dec"] = dec
    if pmra is not None:
        t["pmra"] = pmra
    if pmdec is not None:
        t["pmdec"] = pmdec
    return t


class TestLargeAmbiguousOutput(unittest.TestCase):
    def _coincident_catalogues(self, size):
        a = make_table(
            [f"a{i}" for i in range(size)],
            [10.0] * size,
            [30.0] * size,
        )
        b = make_table(
            [f"b{i}" for i in range(size)],
            [10.0] * size,
            [30.0] * size,
        )
        return a, b

    def test_warns_when_ambiguous_output_exceeds_limit(self):
        a, b = self._coincident_catalogues(400)

        result = match_tables(
            a, b,
            epoch_a=2000.0,
            epoch_b=2000.0,
            to_epoch=2000.0,
            radius_arcsec=2.0,
        )

        self.assertEqual(len(result.ambiguous), 160_000)
        warnings = [
            warning for warning in result.warnings
            if "large ambiguous output" in warning
        ]
        self.assertEqual(len(warnings), 1)
        self.assertIn("160000", warnings[0])

    def test_does_not_warn_below_limit(self):
        a, b = self._coincident_catalogues(300)

        result = match_tables(
            a, b,
            epoch_a=2000.0,
            epoch_b=2000.0,
            to_epoch=2000.0,
            radius_arcsec=2.0,
        )

        self.assertEqual(len(result.ambiguous), 90_000)
        self.assertFalse(
            any("large ambiguous output" in warning
                for warning in result.warnings)
        )
class TestDuplicateIDs(unittest.TestCase):
    def test_warns_once_per_side_without_changing_matches(self):
        ra = [10., 20., 30., 40.]
        dec = [0.] * 4
        a = make_table(["x", "x", "x", "y"], ra, dec)
        b = make_table(["1", "2", "3", "1"], ra, dec)
        result = match_tables(a, b, epoch_a=2000., epoch_b=2000.,
                              to_epoch=2000., radius_arcsec=1.,
                              id_a="id", id_b="id")
        warnings = [w for w in result.warnings if "duplicate" in w]
        self.assertEqual(len(warnings), 2)
        self.assertIn("catalogue A id column 'id' has 2 duplicate values", warnings[0])
        self.assertIn("catalogue B id column 'id' has 1 duplicate value", warnings[1])
        self.assertEqual(len(result.matched), 4)
        self.assertEqual(list(result.matched["id_a"]).count("x"), 3)

    def test_unique_and_implicit_ids_are_quiet(self):
        a = make_table(["a", "b"], [10., 20.], [0., 0.])
        b = make_table(["c", "c"], [10., 20.], [0., 0.])
        result = match_tables(a, b, epoch_a=2000., epoch_b=2000.,
                              to_epoch=2000., radius_arcsec=1., id_a="id")
        self.assertFalse(any("duplicate" in w for w in result.warnings))


class TestEpochPropagationRecoversMatches(unittest.TestCase):
    """(1) Stars that moved far between epochs: a naive position match
    fails, epochmatch recovers the true pairs."""

    def setUp(self):
        # Epoch A = 2000.0.  Motions ~600 mas/yr over 15.5 yr move the
        # stars ~9 arcsec -- far outside a 2 arcsec match radius.
        self.a = make_table(
            ["a1", "a2", "a3"],
            [10.0, 10.05, 10.10],
            [30.0, 30.05, 30.10],
            pmra=[500.0, -450.0, 100.0],
            pmdec=[300.0, 200.0, -550.0],
        )
        prop = propagate_positions(self.a["ra"], self.a["dec"],
                                   self.a["pmra"], self.a["pmdec"],
                                   2000.0, 2015.5)
        self.b = make_table(
            ["b1", "b2", "b3"],
            list(prop.ra.deg), list(prop.dec.deg),
            pmra=[500.0, -450.0, 100.0],
            pmdec=[300.0, 200.0, -550.0],
        )

    def test_naive_static_match_would_fail(self):
        ca = SkyCoord(ra=self.a["ra"] * u.deg, dec=self.a["dec"] * u.deg)
        cb = SkyCoord(ra=self.b["ra"] * u.deg, dec=self.b["dec"] * u.deg)
        _, sep, _ = ca.match_to_catalog_sky(cb)
        self.assertTrue(np.all(sep.arcsec > 2.0),
                        "fixture broken: stars did not move enough")

    def test_epochmatch_recovers_true_pairs(self):
        result = match_tables(self.a, self.b, epoch_a=2000.0,
                              epoch_b=2015.5, to_epoch=2016.0,
                              radius_arcsec=2.0, id_a="id", id_b="id")
        pairs = {(r["id_a"], r["id_b"]) for r in result.matched}
        self.assertEqual(pairs, {("a1", "b1"), ("a2", "b2"), ("a3", "b3")})
        self.assertTrue(np.all(result.matched["sep_arcsec"] < 0.01))
        self.assertEqual(len(result.unmatched_a), 0)
        self.assertEqual(len(result.unmatched_b), 0)
        self.assertEqual(len(result.ambiguous), 0)


class TestZeroMotionEqualsStaticMatch(unittest.TestCase):
    """(2) With zero proper motion everywhere, epochmatch must agree
    with a plain static SkyCoord match."""

    def test_zero_motion(self):
        a = make_table(["a1", "a2", "a3"], [10.0, 10.05, 10.10],
                       [30.0, 30.05, 30.10], pmra=[0.0] * 3,
                       pmdec=[0.0] * 3)
        # B rows offset by 0.5 arcsec in dec from A rows 1 and 3 only.
        b = make_table(["b1", "b3"], [10.0, 10.10],
                       [30.0 + 0.5 / 3600.0, 30.10 + 0.5 / 3600.0],
                       pmra=[0.0] * 2, pmdec=[0.0] * 2)
        result = match_tables(a, b, epoch_a=2000.0, epoch_b=2015.5,
                              to_epoch=2016.0, radius_arcsec=2.0,
                              id_a="id", id_b="id")
        ca = SkyCoord(ra=a["ra"] * u.deg, dec=a["dec"] * u.deg)
        cb = SkyCoord(ra=b["ra"] * u.deg, dec=b["dec"] * u.deg)
        idx, sep, _ = ca.match_to_catalog_sky(cb)
        expected = {(a["id"][i], b["id"][idx[i]])
                    for i in range(len(a)) if sep[i].arcsec <= 2.0}
        got = {(r["id_a"], r["id_b"]) for r in result.matched}
        self.assertEqual(got, expected)
        self.assertEqual(got, {("a1", "b1"), ("a3", "b3")})
        self.assertEqual([r["id_a"] for r in result.unmatched_a], ["a2"])


class TestAmbiguous(unittest.TestCase):
    """(3) Two B candidates inside the radius -> ambiguous, not matched."""

    def test_ambiguous_pair(self):
        a = make_table(["a1"], [10.0], [30.0], pmra=[0.0], pmdec=[0.0])
        b = make_table(["b1", "b2"],
                       [10.0, 10.0 + 1.0 / 3600.0],
                       [30.0 + 1.0 / 3600.0, 30.0],
                       pmra=[0.0, 0.0], pmdec=[0.0, 0.0])
        result = match_tables(a, b, epoch_a=2000.0, epoch_b=2000.0,
                              to_epoch=2000.0, radius_arcsec=2.0,
                              id_a="id", id_b="id")
        self.assertEqual(len(result.matched), 0)
        self.assertEqual(len(result.ambiguous), 2)
        self.assertEqual({r["id_b"] for r in result.ambiguous},
                         {"b1", "b2"})
        self.assertEqual(len(result.unmatched_a), 0)
        self.assertEqual(len(result.unmatched_b), 0)


class TestMagnitudeAmbiguity(unittest.TestCase):
    def setUp(self):
        # Two disjoint ambiguous groups; the nearest candidate is not
        # the closest in magnitude. Include matched and unmatched rows.
        self.a = make_table(["a1", "a2", "a3", "a4"],
                            [10., 20., 30., 40.], [0.] * 4)
        self.a["g_mag"] = [12., 20., 15., 10.]
        self.b = make_table(
            ["b1", "b2", "b3", "b4", "b5", "b6"],
            [10., 10. + 1./3600, 20., 20. + 1./3600, 30., 50.],
            [0.] * 6)
        self.b["G"] = [16., 12.5, 25., 19., 15., 20.]
        self.kw = dict(epoch_a=2000., epoch_b=2000., to_epoch=2000.,
                       radius_arcsec=2., id_a="id", id_b="id")

    def rank(self):
        return match_tables(self.a, self.b, **self.kw,
                            mag_col_a="g_mag", mag_col_b="G")

    def test_sort_each_group_without_resolving_matches(self):
        baseline = match_tables(self.a, self.b, **self.kw)
        result = self.rank()
        self.assertEqual(list(baseline.ambiguous["id_b"]),
                         ["b1", "b2", "b3", "b4"])
        self.assertEqual(list(result.ambiguous["id_a"]),
                         ["a1", "a1", "a2", "a2"])
        self.assertEqual(list(result.ambiguous["id_b"]),
                         ["b2", "b1", "b4", "b3"])
        np.testing.assert_array_equal(result.ambiguous["mag_diff"],
                                      [0.5, 4., 1., 5.])
        self.assertEqual(set(map(tuple, baseline.ambiguous)),
                         set(map(tuple, result.ambiguous[
                             baseline.ambiguous.colnames])))
        for name in ("matched", "unmatched_a", "unmatched_b"):
            expected, actual = io.StringIO(), io.StringIO()
            getattr(baseline, name).write(expected, format="ascii.csv")
            getattr(result, name).write(actual, format="ascii.csv")
            self.assertEqual(expected.getvalue(), actual.getvalue())
        self.assertEqual(result.warnings, baseline.warnings)
        self.assertNotIn("mag_diff", baseline.ambiguous.colnames)

    def test_shared_candidate_stays_ambiguous_even_with_exact_magnitude(self):
        # a2 has only b1 in range; a1 sees b1 and b2. Even a perfect
        # magnitude match a2-b1 must not resolve their positional conflict.
        self.a = make_table(["a1", "a2"], [10., 10. - 1.5/3600], [0., 0.])
        self.a["g_mag"] = [10., 12.]
        self.b = make_table(["b1", "b2"], [10., 10. + 1./3600], [0., 0.])
        self.b["G"] = [12., 10.]
        result = self.rank()
        self.assertEqual(len(result.matched), 0)
        self.assertEqual(list(result.ambiguous["id_a"]), ["a1", "a1", "a2"])
        self.assertEqual(list(result.ambiguous["id_b"]), ["b2", "b1", "b1"])
        self.assertEqual(list(result.ambiguous["reason"]), [
            "multiple_candidates_within_radius",
            "multiple_candidates_within_radius",
            "b_row_claimed_by_multiple_a_rows"])
        np.testing.assert_array_equal(result.ambiguous["mag_diff"], [0., 2., 0.])

    def test_duplicate_ids_do_not_mix_groups(self):
        self.a["id"] = ["repeat", "repeat", "a3", "a4"]
        self.assertEqual(list(self.rank().ambiguous["id_b"]),
                         ["b2", "b1", "b4", "b3"])

    def test_missing_magnitudes_sort_last_and_ties_keep_position_order(self):
        self.b.replace_column("G", MaskedColumn(
            [12., 12., 19., 21., 15., 20.],
            mask=[True, False, False, False, False, False]))
        result = self.rank().ambiguous
        self.assertEqual(list(result["id_b"]), ["b2", "b1", "b3", "b4"])
        self.assertEqual(result["mag_diff"][0], 0.)
        self.assertTrue(np.isnan(result["mag_diff"][1]))
        np.testing.assert_array_equal(result["mag_diff"][2:], [1., 1.])
        self.a["g_mag"][1] = np.inf
        result = self.rank().ambiguous
        self.assertEqual(list(result["id_b"]), ["b2", "b1", "b3", "b4"])
        self.assertTrue(np.isnan(result["mag_diff"][2:]).all())

    def test_empty_ambiguous_output_has_column(self):
        self.b = self.b[[4, 5]]
        result = self.rank()
        self.assertEqual(len(result.ambiguous), 0)
        self.assertIn("mag_diff", result.ambiguous.colnames)
        self.assertEqual(len(result.matched), 1)

    def test_invalid_magnitude_columns(self):
        for left, right, msg in (
            ("absent", "G", "catalogue A: missing magnitude column 'absent'"),
            ("g_mag", "absent", "catalogue B: missing magnitude column 'absent'"),
            ("g_mag", None, "both magnitude columns"),
        ):
            with self.subTest(left=left, right=right):
                with self.assertRaisesRegex(EpochMatchError, msg):
                    match_tables(self.a, self.b, **self.kw,
                                 mag_col_a=left, mag_col_b=right)
        self.b["G"] = ["bad"] * len(self.b)
        with self.assertRaisesRegex(EpochMatchError, "magnitude column 'G'.*numeric"):
            self.rank()

    def test_cli_writes_sorted_candidates_and_reports_missing_column(self):
        with tempfile.TemporaryDirectory() as folder:
            a_path, b_path = (Path(folder) / f"{side}.csv" for side in "ab")
            self.a.write(a_path, format="ascii.csv")
            self.b.write(b_path, format="ascii.csv")
            prefix = str(Path(folder) / "result")
            args = [str(a_path), str(b_path), "--epoch-a", "2000",
                    "--epoch-b", "2000", "--id-a", "id", "--id-b", "id",
                    "--out", prefix]
            with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
                code = cli_main(args + ["--mag-col-a", "g_mag", "--mag-col-b", "G"])
            self.assertEqual(code, 0)
            table = Table.read(prefix + "_ambiguous.csv", format="ascii.csv")
            self.assertEqual(list(table["id_b"]), ["b2", "b1", "b4", "b3"])
            np.testing.assert_array_equal(table["mag_diff"], [0.5, 4., 1., 5.])
            stderr = io.StringIO()
            with redirect_stdout(io.StringIO()), redirect_stderr(stderr):
                code = cli_main(args + ["--mag-col-a", "g_mag",
                                        "--mag-col-b", "invalid"])
            self.assertEqual(code, 2)
            self.assertIn("catalogue B: missing magnitude column 'invalid'",
                          stderr.getvalue())
            self.assertNotIn("Traceback", stderr.getvalue())


class TestMissingProperMotion(unittest.TestCase):
    """(4) A catalogue without PM columns warns and still matches
    statically."""

    def test_missing_pm_warns_and_works(self):
        a = make_table(["a1"], [10.0], [30.0], pmra=[0.0], pmdec=[0.0])
        b = make_table(["b1"], [10.0], [30.0])  # no pm columns at all
        result = match_tables(a, b, epoch_a=2000.0, epoch_b=2015.5,
                              to_epoch=2016.0, radius_arcsec=2.0,
                              id_a="id", id_b="id")
        self.assertTrue(any("no proper-motion" in w
                            for w in result.warnings))
        self.assertEqual(len(result.matched), 1)


class TestEdgeCases(unittest.TestCase):
    """Adversarial cases: empty input, NaN coordinates, duplicates,
    radius 0."""

    def test_empty_catalogue(self):
        a = make_table([], [], [], pmra=[], pmdec=[])
        b = make_table(["b1"], [10.0], [30.0], pmra=[0.0], pmdec=[0.0])
        result = match_tables(a, b, epoch_a=2000.0, epoch_b=2015.5,
                              to_epoch=2016.0, radius_arcsec=2.0,
                              id_a="id", id_b="id")
        self.assertEqual(len(result.matched), 0)
        self.assertEqual(len(result.unmatched_b), 1)

    def test_nan_coordinates_go_to_unmatched_with_warning(self):
        a = make_table(["a1", "a2"], [10.0, np.nan], [30.0, 30.0],
                       pmra=[0.0, 0.0], pmdec=[0.0, 0.0])
        b = make_table(["b1"], [10.0], [30.0], pmra=[0.0], pmdec=[0.0])
        result = match_tables(a, b, epoch_a=2000.0, epoch_b=2015.5,
                              to_epoch=2016.0, radius_arcsec=2.0,
                              id_a="id", id_b="id")
        self.assertEqual(len(result.matched), 1)
        self.assertEqual([r["id_a"] for r in result.unmatched_a], ["a2"])
        self.assertTrue(any("non-finite" in w for w in result.warnings))

    def test_duplicate_positions_are_ambiguous(self):
        a = make_table(["a1"], [10.0], [30.0], pmra=[0.0], pmdec=[0.0])
        b = make_table(["b1", "b2"], [10.0, 10.0], [30.0, 30.0],
                       pmra=[0.0, 0.0], pmdec=[0.0, 0.0])
        result = match_tables(a, b, epoch_a=2000.0, epoch_b=2000.0,
                              to_epoch=2000.0, radius_arcsec=2.0,
                              id_a="id", id_b="id")
        self.assertEqual(len(result.matched), 0)
        self.assertEqual(len(result.ambiguous), 2)

    def test_radius_zero_matches_only_exact_coincidence(self):
        a = make_table(["a1", "a2"], [10.0, 10.01], [30.0, 30.0],
                       pmra=[0.0, 0.0], pmdec=[0.0, 0.0])
        b = make_table(["b1", "b2"], [10.0, 10.01],
                       [30.0, 30.0 + 0.1 / 3600.0],
                       pmra=[0.0, 0.0], pmdec=[0.0, 0.0])
        result = match_tables(a, b, epoch_a=2000.0, epoch_b=2000.0,
                              to_epoch=2000.0, radius_arcsec=0.0,
                              id_a="id", id_b="id")
        self.assertEqual({(r["id_a"], r["id_b"]) for r in result.matched},
                         {("a1", "b1")})


class TestCliErrors(unittest.TestCase):
    """User errors must be one clean line, never a traceback."""

    def _run_cli(self, argv):
        out, err = io.StringIO(), io.StringIO()
        with redirect_stdout(out), redirect_stderr(err):
            code = cli_main(argv)
        return code, out.getvalue(), err.getvalue()

    def test_missing_file(self):
        code, _, err = self._run_cli(
            ["nope.csv", "alsono.fits", "--epoch-a", "2000",
             "--epoch-b", "2015.5"])
        self.assertEqual(code, 2)
        self.assertIn("file not found", err)
        self.assertNotIn("Traceback", err)

    def test_missing_column(self):
        with tempfile.TemporaryDirectory() as d:
            bad = os.path.join(d, "bad.csv")
            with open(bad, "w") as f:
                f.write("id,ra\nx,10.0\n")  # no dec column
            good = os.path.join(d, "good.csv")
            with open(good, "w") as f:
                f.write("ra,dec,pmra,pmdec\n10.0,30.0,0.0,0.0\n")
            code, _, err = self._run_cli(
                [bad, good, "--epoch-a", "2000", "--epoch-b", "2015.5"])
        self.assertEqual(code, 2)
        self.assertIn("missing Dec column", err)
        self.assertNotIn("Traceback", err)

    def test_cli_end_to_end_csv(self):
        with tempfile.TemporaryDirectory() as d:
            pa = os.path.join(d, "a.csv")
            pb = os.path.join(d, "b.csv")
            with open(pa, "w") as f:
                f.write("ra,dec,pmra,pmdec\n10.0,30.0,0.0,0.0\n")
            with open(pb, "w") as f:
                f.write("ra,dec,pmra,pmdec\n10.0,30.0,0.0,0.0\n")
            out_prefix = os.path.join(d, "res")
            code, out, _ = self._run_cli(
                [pa, pb, "--epoch-a", "2000", "--epoch-b", "2015.5",
                 "--out", out_prefix])
            self.assertEqual(code, 0)
            self.assertIn("Matched: 1", out)
            for kind in ("matched", "unmatched_a", "unmatched_b",
                         "ambiguous"):
                self.assertTrue(
                    os.path.isfile(f"{out_prefix}_{kind}.csv"), kind)


class TestSexagesimalCoordinates(unittest.TestCase):
    """Catalogue coordinates written as sexagesimal text."""

    def _numeric_catalogue(self):
        return make_table(["n"], [150.0], [-20.0])

    def _text_catalogue(self):
        table = Table()
        table["id"] = ["s"]
        table["ra"] = ["10:00:00"]
        table["dec"] = ["-20:00:00"]
        return table

    def test_sexagesimal_demo_has_the_same_rows_and_matches(self):
        examples = Path(__file__).resolve().parents[1] / "examples"
        degrees = Table.read(examples / "cat_a.csv")
        sexagesimal = Table.read(examples / "cat_sex.csv")
        other = Table.read(examples / "cat_b.fits")

        # S3 is ambiguous and S6 unmatched, so check their coordinates too.
        for key in ("id", "pmra", "pmdec"):
            np.testing.assert_array_equal(sexagesimal[key], degrees[key])
        coords = SkyCoord(sexagesimal["ra"], sexagesimal["dec"],
                          unit=(u.hourangle, u.deg))
        np.testing.assert_allclose(coords.ra.deg, degrees["ra"], rtol=0, atol=1e-10)
        np.testing.assert_allclose(coords.dec.deg, degrees["dec"], rtol=0, atol=1e-10)

        def pairs(table):
            result = match_tables(
                table, other, epoch_a=2000.0, epoch_b=2015.5, to_epoch=2016.0,
                radius_arcsec=2.0, id_a="id", id_b="id")
            return sorted(zip(result.matched["id_a"], result.matched["id_b"]))

        expected = pairs(degrees)
        self.assertEqual(len(expected), 4)
        self.assertEqual(pairs(sexagesimal), expected)

    def test_string_side_a_matches_numeric_row(self):
        result = match_tables(
            self._text_catalogue(), self._numeric_catalogue(),
            epoch_a=2000.0, epoch_b=2000.0, to_epoch=2000.0,
            radius_arcsec=2.0, id_a="id", id_b="id")
        self.assertEqual(len(result.matched), 1)
        self.assertEqual(result.matched["sep_arcsec"][0], 0.0)
        self.assertAlmostEqual(result.matched["a_ra"][0], 150.0, places=10)
        self.assertAlmostEqual(result.matched["a_dec"][0], -20.0, places=10)

    def test_string_side_b_matches_numeric_row(self):
        result = match_tables(
            self._numeric_catalogue(), self._text_catalogue(),
            epoch_a=2000.0, epoch_b=2000.0, to_epoch=2000.0,
            radius_arcsec=2.0, id_a="id", id_b="id")
        self.assertEqual(len(result.matched), 1)
        self.assertEqual(result.matched["sep_arcsec"][0], 0.0)
        self.assertAlmostEqual(result.matched["b_ra"][0], 150.0, places=10)
        self.assertAlmostEqual(result.matched["b_dec"][0], -20.0, places=10)

    def test_decimal_text_column_follows_numeric_path(self):
        table = Table()
        table["id"] = ["s"]
        table["ra"] = ["150.0"]
        table["dec"] = ["-20.0"]
        result = match_tables(
            table, self._numeric_catalogue(),
            epoch_a=2000.0, epoch_b=2000.0, to_epoch=2000.0,
            radius_arcsec=2.0, id_a="id", id_b="id")
        self.assertEqual(len(result.matched), 1)
        self.assertEqual(result.matched["a_ra"][0], 150.0)
        self.assertEqual(result.matched["a_dec"][0], -20.0)

    def test_masked_string_coordinate_is_missing_not_phantom(self):
        from astropy.table import MaskedColumn
        table = self._text_catalogue()
        table["ra"] = MaskedColumn(["10:00:00"], mask=[True])
        result = match_tables(
            table, self._numeric_catalogue(),
            epoch_a=2000.0, epoch_b=2000.0, to_epoch=2000.0,
            radius_arcsec=2.0, id_a="id", id_b="id")
        self.assertEqual(len(result.matched), 0)
        self.assertEqual(len(result.unmatched_a), 1)

    def test_out_of_range_sexagesimal_dec_is_a_clean_error(self):
        from epochmatch.core import EpochMatchError
        table = self._text_catalogue()
        table["dec"] = ["-91:00:00"]
        with self.assertRaises(EpochMatchError):
            match_tables(table, self._numeric_catalogue(),
                         epoch_a=2000.0, epoch_b=2000.0, to_epoch=2000.0,
                         radius_arcsec=2.0, id_a="id", id_b="id")

    def test_unparseable_string_is_one_clean_error(self):
        def run_cli(argv):
            out, err = io.StringIO(), io.StringIO()
            with redirect_stdout(out), redirect_stderr(err):
                code = cli_main(argv)
            return code, err.getvalue()

        with tempfile.TemporaryDirectory() as d:
            pa = os.path.join(d, "a.csv")
            pb = os.path.join(d, "b.csv")
            with open(pa, "w") as f:
                f.write("ra,dec\n10:00:00,-20:00:00\nnot-a-coord,-20:00:00\n")
            with open(pb, "w") as f:
                f.write("ra,dec\n150.0,-20.0\n")
            code, err = run_cli(
                [pa, pb, "--epoch-a", "2000", "--epoch-b", "2000"])
        self.assertEqual(code, 2)
        self.assertEqual(len(err.strip().splitlines()), 1)
        self.assertIn("could not parse RA column 'ra' at row 2", err)
        self.assertNotIn("Traceback", err)


class TestWorkedExample(unittest.TestCase):
    def test_votable_example_matches_fits(self):
        examples = Path(__file__).resolve().parents[1] / "examples"
        fits = Table.read(examples / "cat_b.fits")
        votable = Table.read(examples / "cat_b.vot")
        self.assertEqual(votable.colnames, fits.colnames)
        for column in fits.colnames:
            self.assertEqual(list(votable[column]), list(fits[column]), column)

        with tempfile.TemporaryDirectory() as d:
            for extension in ("fits", "vot"):
                prefix = Path(d) / extension
                out, err = io.StringIO(), io.StringIO()
                with redirect_stdout(out), redirect_stderr(err):
                    code = cli_main([
                        str(examples / "cat_a.csv"),
                        str(examples / f"cat_b.{extension}"),
                        "--epoch-a", "2000.0", "--epoch-b", "2015.5",
                        "--to-epoch", "2016.0", "--radius", "2.0",
                        "--id-a", "id", "--id-b", "id", "--out", str(prefix),
                    ])
                self.assertEqual(code, 0, err.getvalue())
                self.assertEqual(out.getvalue().splitlines()[:4], [
                    "Matched: 4", "Ambiguous: 3",
                    "Unmatched in A: 1", "Unmatched in B: 1",
                ])

            for kind in ("matched", "unmatched_a", "unmatched_b", "ambiguous"):
                fits_output = Path(d) / f"fits_{kind}.csv"
                vot_output = Path(d) / f"vot_{kind}.csv"
                self.assertEqual(vot_output.read_bytes(),
                                 fits_output.read_bytes(), kind)
                if kind.startswith("unmatched"):
                    self.assertIn("reason", Table.read(vot_output).colnames)

    def test_no_proper_motion_example(self):
        examples = Path(__file__).resolve().parents[1] / "examples"
        cat_a = Table.read(examples / "cat_a.csv")
        cat_nopm = Table.read(examples / "cat_nopm.csv")
        self.assertEqual(cat_nopm.colnames, ["id", "ra", "dec"])
        for column in cat_nopm.colnames:
            self.assertEqual(list(cat_nopm[column]), list(cat_a[column]), column)

        with tempfile.TemporaryDirectory() as d:
            prefix = Path(d) / "nopm"
            out, err = io.StringIO(), io.StringIO()
            with redirect_stdout(out), redirect_stderr(err):
                code = cli_main([
                    str(examples / "cat_nopm.csv"),
                    str(examples / "cat_b.fits"),
                    "--epoch-a", "2000.0", "--epoch-b", "2015.5",
                    "--to-epoch", "2016.0", "--radius", "2.0",
                    "--id-a", "id", "--id-b", "id", "--out", str(prefix),
                ])
            self.assertEqual(code, 0, err.getvalue())
            self.assertEqual(out.getvalue().splitlines()[:4], [
                "Matched: 2", "Ambiguous: 0",
                "Unmatched in A: 4", "Unmatched in B: 6",
            ])
            self.assertIn("catalogue A has no proper-motion columns",
                          err.getvalue())
            matched = Table.read(str(prefix) + "_matched.csv",
                                 format="ascii.csv")
            self.assertEqual(list(matched["id_a"]), ["S2", "S4"])
            self.assertEqual(list(matched["id_b"]), ["S2", "S4"])
            for column in ("a_pmra", "a_pmdec"):
                values = np.asarray(matched[column], dtype=float)
                self.assertTrue(np.isnan(values).all(), column)
                self.assertFalse(np.any(values == 0.0), column)


class TestAdversarialRegressions(unittest.TestCase):
    """Regressions from the independent adversarial review (REVIEW.md):
    non-finite/masked proper motions, non-finite radius/epochs, masked
    coordinates, radius-boundary and >180-degree radii, a B row claimed
    by both an ambiguous and a single-candidate A row, and Dec range."""

    def _one(self, **kw):
        return make_table(["x"], [10.0], [30.0],
                          pmra=[0.0], pmdec=[0.0], **kw)

    def test_nan_pm_in_a_goes_to_unmatched_with_warning(self):
        a = make_table(["a"], [10.0], [30.0], pmra=[np.nan], pmdec=[0.0])
        result = match_tables(a, self._one(), epoch_a=2000.0,
                              epoch_b=2015.5, to_epoch=2016.0,
                              radius_arcsec=2.0, id_a="id", id_b="id")
        self.assertEqual(len(result.matched), 0)
        self.assertEqual([r["id_a"] for r in result.unmatched_a], ["a"])
        self.assertTrue(any("proper motion" in w and "non-finite" in w
                            for w in result.warnings))

    def test_nan_pm_in_b_goes_to_unmatched_with_warning(self):
        b = make_table(["b"], [10.0], [30.0], pmra=[0.0], pmdec=[np.nan])
        result = match_tables(self._one(), b, epoch_a=2000.0,
                              epoch_b=2015.5, to_epoch=2016.0,
                              radius_arcsec=2.0, id_a="id", id_b="id")
        self.assertEqual(len(result.matched), 0)
        self.assertEqual([r["id_b"] for r in result.unmatched_b], ["b"])
        self.assertTrue(any("proper motion" in w
                            for w in result.warnings))

    def test_masked_coordinate_is_missing_not_phantom(self):
        from astropy.table import MaskedColumn
        a = Table()
        a["id"] = ["a"]
        # Underlying value sits exactly on the B row; the mask says the
        # measurement does not exist, so it must not match.
        a["ra"] = MaskedColumn([10.0], mask=[True])
        a["dec"] = [30.0]
        a["pmra"] = [0.0]
        a["pmdec"] = [0.0]
        result = match_tables(a, self._one(), epoch_a=2000.0,
                              epoch_b=2015.5, to_epoch=2016.0,
                              radius_arcsec=2.0, id_a="id", id_b="id")
        self.assertEqual(len(result.matched), 0)
        self.assertEqual(len(result.unmatched_a), 1)
        self.assertTrue(any("non-finite" in w for w in result.warnings))

    def test_masked_pm_is_missing(self):
        from astropy.table import MaskedColumn
        b = Table()
        b["id"] = ["b"]
        b["ra"] = [10.0]
        b["dec"] = [30.0]
        b["pmra"] = MaskedColumn([50000.0], mask=[True])
        b["pmdec"] = [0.0]
        result = match_tables(self._one(), b, epoch_a=2000.0,
                              epoch_b=2015.5, to_epoch=2016.0,
                              radius_arcsec=2.0, id_a="id", id_b="id")
        self.assertEqual(len(result.matched), 0)
        self.assertEqual(len(result.unmatched_b), 1)

    def test_nonfinite_radius_and_epochs_raise_clean_errors(self):
        from epochmatch.core import EpochMatchError
        for bad in (float("nan"), float("inf"), -1.0):
            with self.assertRaises(EpochMatchError):
                match_tables(self._one(), self._one(), epoch_a=2000.0,
                             epoch_b=2015.5, to_epoch=2016.0,
                             radius_arcsec=bad, id_a="id", id_b="id")
        with self.assertRaises(EpochMatchError):
            match_tables(self._one(), self._one(), epoch_a=float("nan"),
                         epoch_b=2015.5, to_epoch=2016.0,
                         radius_arcsec=2.0, id_a="id", id_b="id")

    def test_radius_above_180_degrees_still_matches(self):
        a = self._one()
        b = make_table(["y"], [160.0], [30.0], pmra=[0.0], pmdec=[0.0])
        # True separation is ~113.6 degrees; a 270-degree radius must
        # include it (the KD-tree chord must not wrap around).
        result = match_tables(a, b, epoch_a=2000.0, epoch_b=2000.0,
                              to_epoch=2000.0, radius_arcsec=270 * 3600.0,
                              id_a="id", id_b="id")
        self.assertEqual(len(result.matched), 1)

    def test_pair_exactly_at_radius_matches(self):
        a = self._one()
        b = make_table(["y"], [10.0], [30.0 + 2.0 / 3600.0],
                       pmra=[0.0], pmdec=[0.0])
        result = match_tables(a, b, epoch_a=2000.0, epoch_b=2000.0,
                              to_epoch=2000.0, radius_arcsec=2.0,
                              id_a="id", id_b="id")
        self.assertEqual(len(result.matched), 1)

    def test_b_row_cannot_be_matched_and_ambiguous_at_once(self):
        a = make_table(["a1", "a2"], [10.0, 10.0 + 1.5 / 3600.0],
                       [30.0, 30.0], pmra=[0.0, 0.0], pmdec=[0.0, 0.0])
        b = make_table(["b1", "b2"], [10.0, 10.0 - 1.0 / 3600.0],
                       [30.0, 30.0], pmra=[0.0, 0.0], pmdec=[0.0, 0.0])
        result = match_tables(a, b, epoch_a=2000.0, epoch_b=2000.0,
                              to_epoch=2000.0, radius_arcsec=2.0,
                              id_a="id", id_b="id")
        matched_b = {r["id_b"] for r in result.matched}
        amb_b = {r["id_b"] for r in result.ambiguous}
        self.assertFalse(matched_b & amb_b)
        self.assertEqual(len(result.matched), 0)
        self.assertIn("b1", amb_b)

    def test_dec_out_of_range_is_a_clean_error(self):
        from epochmatch.core import EpochMatchError
        a = make_table(["a"], [10.0], [95.0], pmra=[0.0], pmdec=[0.0])
        with self.assertRaises(EpochMatchError):
            match_tables(a, self._one(), epoch_a=2000.0, epoch_b=2015.5,
                         to_epoch=2016.0, radius_arcsec=2.0,
                         id_a="id", id_b="id")

    def test_partial_pm_columns_warn_which_was_found(self):
        b = make_table(["b"], [10.0], [30.0], pmra=[0.0])  # no pmdec
        result = match_tables(self._one(), b, epoch_a=2000.0,
                              epoch_b=2015.5, to_epoch=2016.0,
                              radius_arcsec=2.0, id_a="id", id_b="id")
        self.assertEqual(len(result.matched), 1)
        self.assertTrue(any("only 'pmra'" in w
                            for w in result.warnings))


class TestUnmatchedReason(unittest.TestCase):
    """The unmatched outputs carry a reason column: a row that could
    never match is not the same as one that had no counterpart."""

    def test_worked_example_reasons(self):
        a = make_table(["Good1", "Bad1", "Lonely1"],
                       [10.0, np.nan, 30.0],
                       [20.0, 20.0, 40.0],
                       pmra=[0.0, 0.0, 0.0], pmdec=[0.0, 0.0, 0.0])
        b = make_table(["Good1"], [10.0], [20.0],
                       pmra=[0.0], pmdec=[0.0])
        result = match_tables(a, b, epoch_a=2000.0, epoch_b=2000.0,
                              to_epoch=2000.0, radius_arcsec=2.0,
                              id_a="id", id_b="id")
        self.assertEqual(len(result.matched), 1)
        self.assertIn("reason", result.unmatched_a.colnames)
        reasons = {r["id_a"]: r["reason"] for r in result.unmatched_a}
        self.assertEqual(reasons, {"Bad1": "missing_or_nonfinite_values",
                                   "Lonely1": "no_candidate_within_radius"})

    def test_missing_proper_motion_is_missing_values(self):
        a = make_table(["a"], [10.0], [30.0], pmra=[np.nan], pmdec=[0.0])
        b = make_table(["b"], [50.0], [30.0], pmra=[0.0], pmdec=[0.0])
        result = match_tables(a, b, epoch_a=2000.0, epoch_b=2000.0,
                              to_epoch=2000.0, radius_arcsec=2.0,
                              id_a="id", id_b="id")
        self.assertEqual([r["reason"] for r in result.unmatched_a],
                         ["missing_or_nonfinite_values"])
        self.assertEqual([r["reason"] for r in result.unmatched_b],
                         ["no_candidate_within_radius"])

    def test_reasons_on_b_side(self):
        a = make_table(["a"], [10.0], [30.0], pmra=[0.0], pmdec=[0.0])
        b = make_table(["BadB", "LonelyB"], [np.nan, 60.0],
                       [30.0, 30.0], pmra=[0.0, 0.0], pmdec=[0.0, 0.0])
        result = match_tables(a, b, epoch_a=2000.0, epoch_b=2000.0,
                              to_epoch=2000.0, radius_arcsec=2.0,
                              id_a="id", id_b="id")
        self.assertIn("reason", result.unmatched_b.colnames)
        reasons = {r["id_b"]: r["reason"] for r in result.unmatched_b}
        self.assertEqual(reasons, {"BadB": "missing_or_nonfinite_values",
                                   "LonelyB": "no_candidate_within_radius"})

    def test_empty_unmatched_output_still_has_reason_column(self):
        a = make_table(["a"], [10.0], [30.0], pmra=[0.0], pmdec=[0.0])
        b = make_table(["b"], [10.0], [30.0], pmra=[0.0], pmdec=[0.0])
        result = match_tables(a, b, epoch_a=2000.0, epoch_b=2000.0,
                              to_epoch=2000.0, radius_arcsec=2.0,
                              id_a="id", id_b="id")
        self.assertEqual(len(result.unmatched_a), 0)
        self.assertEqual(len(result.unmatched_b), 0)
        self.assertIn("reason", result.unmatched_a.colnames)
        self.assertIn("reason", result.unmatched_b.colnames)

    def test_cli_writes_reason_column(self):
        with tempfile.TemporaryDirectory() as d:
            pa = os.path.join(d, "a.csv")
            pb = os.path.join(d, "b.csv")
            with open(pa, "w") as f:
                f.write("id,ra,dec,pmra,pmdec\n"
                        "Good1,10.0,20.0,0.0,0.0\n"
                        "Bad1,,20.0,0.0,0.0\n"
                        "Lonely1,30.0,40.0,0.0,0.0\n")
            with open(pb, "w") as f:
                f.write("id,ra,dec,pmra,pmdec\nGood1,10.0,20.0,0.0,0.0\n")
            out_prefix = os.path.join(d, "res")
            code, _, _ = self._run_cli(
                [pa, pb, "--epoch-a", "2000", "--epoch-b", "2000",
                 "--id-a", "id", "--id-b", "id", "--out", out_prefix])
            self.assertEqual(code, 0)
            unmatched_a = Table.read(f"{out_prefix}_unmatched_a.csv")
            unmatched_b = Table.read(f"{out_prefix}_unmatched_b.csv")
        self.assertIn("reason", unmatched_a.colnames)
        self.assertIn("reason", unmatched_b.colnames)
        self.assertEqual(sorted(unmatched_a["reason"]),
                         ["missing_or_nonfinite_values",
                          "no_candidate_within_radius"])

    def test_matched_columns_unchanged(self):
        a = make_table(["a"], [10.0], [30.0], pmra=[0.0], pmdec=[0.0])
        b = make_table(["b"], [10.0], [30.0], pmra=[0.0], pmdec=[0.0])
        result = match_tables(a, b, epoch_a=2000.0, epoch_b=2000.0,
                              to_epoch=2000.0, radius_arcsec=2.0,
                              id_a="id", id_b="id")
        self.assertEqual(
            result.matched.colnames,
            ["id_a", "id_b", "sep_arcsec",
             "a_ra", "a_dec", "a_pmra", "a_pmdec",
             "b_ra", "b_dec", "b_pmra", "b_pmdec"])

    def _run_cli(self, argv):
        out, err = io.StringIO(), io.StringIO()
        with redirect_stdout(out), redirect_stderr(err):
            code = cli_main(argv)
        return code, out.getvalue(), err.getvalue()


if __name__ == "__main__":
    unittest.main()


class TestPropagatedColumns(unittest.TestCase):
    """Optional --propagated-columns / include_propagated adds the
    positions at the common epoch to the matched output."""

    def test_propagated_matches_hand_computed(self):
        # One star, known proper motion.  Hand-computed propagation:
        # from epoch 2000.0 to 2010.0 (dt = 10 yr).
        # pmra = 100 mas/yr, pmdec = 50 mas/yr.
        # 100 mas/yr * 10 yr = 1000 mas = 1.0 arcsec = 1/3600 deg
        # in RA (cosdec correction is already in the pm_ra_cosdec convention
        # used by the code, but for Dec=0 the factor is 1).
        # At Dec=0, RA change = (pmra * dt) / 3600 / cos(dec) degrees,
        # but since pmra is already cosdec, RA_deg change = pmra_mas * dt / 3_600_000.
        # 100 * 10 / 3_600_000 = 0.000277777... degrees.
        # Dec change = 50 * 10 / 3_600_000 = 0.000138888... degrees.
        ra0, dec0 = 150.0, 0.0
        pmra, pmdec = 100.0, 50.0
        dt = 10.0
        expected_ra = ra0 + (pmra * dt) / 3_600_000.0
        expected_dec = dec0 + (pmdec * dt) / 3_600_000.0

        a = make_table(["S1"], [ra0], [dec0], [pmra], [pmdec])
        # B is already at the target epoch with the same motion
        b = make_table(["S1"], [expected_ra], [expected_dec], [pmra], [pmdec])

        result = match_tables(
            a, b,
            epoch_a=2000.0, epoch_b=2010.0, to_epoch=2010.0,
            radius_arcsec=1.0,
            id_a="id", id_b="id",
            include_propagated=True,
        )
        self.assertEqual(len(result.matched), 1)
        row = result.matched[0]
        # A is propagated from 2000 to 2010; B is already at 2010 so its
        # propagated position is its catalogue position.
        self.assertAlmostEqual(row["ra_a_prop_deg"], expected_ra, places=10)
        self.assertAlmostEqual(row["dec_a_prop_deg"], expected_dec, places=10)
        self.assertAlmostEqual(row["ra_b_prop_deg"], expected_ra, places=10)
        self.assertAlmostEqual(row["dec_b_prop_deg"], expected_dec, places=10)

    def test_without_flag_columns_absent(self):
        a = make_table(["S1"], [150.0], [20.0], [100.0], [50.0])
        b = make_table(["S1"], [150.0], [20.0], [100.0], [50.0])
        result = match_tables(
            a, b,
            epoch_a=2000.0, epoch_b=2000.0, to_epoch=2000.0,
            radius_arcsec=1.0,
            id_a="id", id_b="id",
            include_propagated=False,
        )
        self.assertEqual(len(result.matched), 1)
        self.assertNotIn("ra_a_prop_deg", result.matched.colnames)
        self.assertNotIn("dec_a_prop_deg", result.matched.colnames)
        self.assertNotIn("ra_b_prop_deg", result.matched.colnames)
        self.assertNotIn("dec_b_prop_deg", result.matched.colnames)

class TestParallaxPropagation(unittest.TestCase):
    def test_measured_distance_and_position_match_astropy(self):
        from astropy.time import Time
        from epochmatch.core import Catalogue
        a = make_table(["near"], [120.0], [-25.0], [10000.0], [-5000.0])
        a["plx"] = [500.0]  # 2 pc
        expected = SkyCoord(
            ra=120.0 * u.deg, dec=-25.0 * u.deg,
            pm_ra_cosdec=10000.0 * u.mas/u.yr,
            pm_dec=-5000.0 * u.mas/u.yr, distance=2.0 * u.pc,
            radial_velocity=0.0 * u.km/u.s,
            obstime=Time(2000.0, format="jyear"),
        ).apply_space_motion(new_obstime=Time(2020.0, format="jyear"))
        cat = Catalogue(a, "A", "ra", "dec", "pmra", "pmdec", "id",
                        parallax_col="plx")
        prop = cat.propagated(2000.0, 2020.0)
        self.assertAlmostEqual(prop[0].distance.to_value(u.pc),
                               expected.distance.to_value(u.pc), places=10)
        self.assertLess(prop[0].separation(expected).arcsec, 1e-8)
        b = make_table(["near"], [expected.ra.deg], [expected.dec.deg], [10000.0], [-5000.0])
        b["px_b"] = [500.0]
        result = match_tables(a, b, epoch_a=2000.0, epoch_b=2020.0,
                              to_epoch=2020.0, radius_arcsec=0.001,
                              parallax_a="plx", parallax_b="px_b",
                              include_propagated=True, id_a="id", id_b="id")
        self.assertEqual(len(result.matched), 1)
        self.assertAlmostEqual(result.matched[0]["ra_a_prop_deg"], expected.ra.deg, places=10)
        self.assertAlmostEqual(result.matched[0]["dec_a_prop_deg"], expected.dec.deg, places=10)

    def test_invalid_parallax_falls_back_in_original_row_order(self):
        from astropy.table import MaskedColumn
        from epochmatch.core import Catalogue
        a = make_table(list("abcdefg"), np.arange(10., 80., 10.), [0.] * 7,
                       [100.] * 7, [50.] * 7)
        a["plx"] = MaskedColumn([100., 0., -1., np.nan, np.inf, 200., 50.],
                                mask=[False, False, False, False, False, True, False])
        cat = Catalogue(a, "A", "ra", "dec", "pmra", "pmdec", "id",
                        parallax_col="plx")
        prop = cat.propagated(2000.0, 2000.0)
        self.assertEqual(len(prop), 7)
        np.testing.assert_allclose(prop.distance.to_value(u.pc),
                                   [10., 1000., 1000., 1000., 1000., 1000., 20.])
        np.testing.assert_array_equal(prop.ra.deg, a["ra"])
        self.assertEqual(len(cat.warnings), 1)
        self.assertIn("5 row(s)", cat.warnings[0])
        self.assertIn("parallax", cat.warnings[0])
        base = Catalogue(a, "A", "ra", "dec", "pmra", "pmdec", "id")
        self.assertEqual(base.warnings, [])
        np.testing.assert_allclose(base.propagated(2000., 2000.).distance.to_value(u.kpc), 1.)

    def test_unusable_text_parallax_falls_back_per_row(self):
        from epochmatch.core import Catalogue
        a = make_table(["a", "b"], [10., 20.], [0., 0.], [100., 100.], [0., 0.])
        a["plx"] = ["5", "not available"]
        cat = Catalogue(a, "A", "ra", "dec", "pmra", "pmdec", "id",
                        parallax_col="plx")
        np.testing.assert_allclose(cat.propagated(2000., 2000.).distance.to_value(u.pc),
                                   [200., 1000.])
        self.assertIn("1 row(s)", cat.warnings[0])

    def test_missing_parallax_column_cli_is_clean_error(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = Path(tmpdir)
            file = path / "a.csv"
            file.write_text("ra,dec,pmra,pmdec\n10,20,0,0\n")
            for flag in ("--parallax-a", "--parallax-b"):
                out, err = io.StringIO(), io.StringIO()
                with redirect_stdout(out), redirect_stderr(err):
                    code = cli_main([str(file), str(file), "--epoch-a", "2000",
                                     "--epoch-b", "2001", flag, "missing",
                                     "--out", str(path / "result")])
                self.assertEqual(code, 2)
                self.assertEqual(len(err.getvalue().strip().splitlines()), 1)
                self.assertIn("missing parallax column 'missing'", err.getvalue())
                self.assertFalse(list(path.glob("result_*.csv")))

    def test_mixed_rows_keep_finite_index_mapping_and_fallback(self):
        from epochmatch.core import Catalogue
        a = make_table(["bad", "near", "unknown"], [np.nan, 10., 20.],
                       [0., 0., 0.], [100., 100., 100.], [50., 50., 50.])
        a["plx"] = [20., 100., -1.]
        plain = Catalogue(a, "A", "ra", "dec", "pmra", "pmdec", "id")
        measured = Catalogue(a, "A", "ra", "dec", "pmra", "pmdec", "id",
                             parallax_col="plx")
        plain_prop = plain.propagated(2000., 2020.)
        measured_prop = measured.propagated(2000., 2020.)
        self.assertEqual(len(measured_prop), 2)
        self.assertAlmostEqual(measured_prop[0].distance.to_value(u.pc), 10., places=5)
        self.assertEqual(measured_prop[1].distance, plain_prop[1].distance)
        self.assertEqual(measured_prop[1].ra, plain_prop[1].ra)
        self.assertEqual(measured_prop[1].dec, plain_prop[1].dec)
        b = make_table(["near", "unknown"], measured_prop.ra.deg, measured_prop.dec.deg,
                       [100., 100.], [50., 50.])
        result = match_tables(a, b, epoch_a=2000., epoch_b=2020., to_epoch=2020.,
                              radius_arcsec=0.001, parallax_a="plx",
                              id_a="id", id_b="id")
        self.assertEqual(list(result.matched["id_a"]), ["near", "unknown"])
        self.assertEqual(list(result.unmatched_a["id_a"]), ["bad"])
        self.assertTrue(any("1 row(s)" in w and "parallax" in w for w in result.warnings))


class TestAmbiguousPropagatedColumns(unittest.TestCase):
    columns = ["ra_a_prop_deg", "dec_a_prop_deg",
               "ra_b_prop_deg", "dec_b_prop_deg"]
    base_columns = ["id_a", "id_b", "sep_arcsec", "reason"]

    @staticmethod
    def reference_position(table, row, epoch, to_epoch):
        # Independent of epochmatch's propagation and finite-row indexing.
        from astropy.time import Time
        distance = 1.0
        if "plx" in table.colnames:
            parallax = table["plx"][row]
            if np.isfinite(parallax) and parallax > 0:
                distance = 1.0 / parallax
        coord = SkyCoord(
            ra=table["ra"][row] * u.deg, dec=table["dec"][row] * u.deg,
            pm_ra_cosdec=table["pmra"][row] * u.mas/u.yr,
            pm_dec=table["pmdec"][row] * u.mas/u.yr,
            distance=distance * u.kpc, radial_velocity=0.0 * u.km/u.s,
            obstime=Time(epoch, format="jyear"),
        )
        return coord.apply_space_motion(
            new_obstime=Time(to_epoch, format="jyear"))

    def setUp(self):
        # Synthetic catalogues with one multi-candidate A row, one A row
        # claiming a shared B row, a distinct match, and unusable rows
        # interspersed in both catalogues' original row indices.
        self.a = make_table(
            ["bad-a", "a1", "a2", "match-a", "alone-a"],
            [np.nan, 10., 10., 40., 80.],
            [0., 30., 30. - 1.5/3600, -10., 0.],
            [0., 500., 500., 100., 0.], [0., 300., 300., -200., 0.])
        self.a["plx"] = [1., 100., -1., 20., 1.]
        a1_at_b = self.reference_position(self.a, 1, 2000., 2015.5)
        match_at_b = self.reference_position(self.a, 3, 2000., 2015.5)
        self.b = make_table(
            ["b1", "bad-b", "b2", "match-b", "alone-b"],
            [a1_at_b.ra.deg, a1_at_b.ra.deg, a1_at_b.ra.deg,
             match_at_b.ra.deg, 120.],
            [a1_at_b.dec.deg, a1_at_b.dec.deg, a1_at_b.dec.deg + 1./3600,
             match_at_b.dec.deg, 0.],
            [500., np.nan, 450., 100., 0.], [300., 0., 250., -200., 0.])
        self.b["plx"] = [50., 1., 25., 20., 1.]
        self.kw = dict(epoch_a=2000., epoch_b=2015.5, to_epoch=2016.,
                       radius_arcsec=2., parallax_a="plx", parallax_b="plx")

    def test_candidate_positions_match_independent_astropy(self):
        result = match_tables(self.a, self.b, **self.kw, id_a="id", id_b="id",
                              include_propagated=True)
        self.assertEqual(result.ambiguous.colnames,
                         self.base_columns + self.columns)
        self.assertEqual({(r["id_a"], r["id_b"], r["reason"])
                          for r in result.ambiguous}, {
            ("a1", "b1", "multiple_candidates_within_radius"),
            ("a1", "b2", "multiple_candidates_within_radius"),
            ("a2", "b1", "b_row_claimed_by_multiple_a_rows"),
        })
        self.assertEqual(len(result.ambiguous), 3)
        self.assertEqual(list(result.matched["id_a"]), ["match-a"])
        self.assertEqual(list(result.unmatched_a["id_a"]), ["bad-a", "alone-a"])
        self.assertEqual(list(result.unmatched_b["id_b"]), ["bad-b", "alone-b"])
        for row in result.ambiguous:
            ai = list(self.a["id"]).index(row["id_a"])
            bi = list(self.b["id"]).index(row["id_b"])
            expected_a = self.reference_position(self.a, ai, 2000., 2016.)
            expected_b = self.reference_position(self.b, bi, 2015.5, 2016.)
            np.testing.assert_allclose(
                [row[name] for name in self.columns],
                [expected_a.ra.deg, expected_a.dec.deg,
                 expected_b.ra.deg, expected_b.dec.deg],
                rtol=0, atol=1e-10)

    def test_magnitude_order_keeps_propagated_positions_on_each_candidate(self):
        self.a["mag"] = [1., 10., 15., 20., 30.]
        self.b["mag"] = [14., 1., 10.5, 20., 30.]
        kw = dict(self.kw, id_a="id", id_b="id",
                  mag_col_a="mag", mag_col_b="mag")
        plain = match_tables(self.a, self.b, **kw)
        result = match_tables(self.a, self.b, **kw, include_propagated=True)
        self.assertEqual(list(result.ambiguous["id_b"]), ["b2", "b1", "b1"])
        self.assertEqual(list(result.ambiguous["mag_diff"]), [0.5, 4., 1.])
        self.assertEqual(result.ambiguous.colnames,
                         self.base_columns + self.columns + ["mag_diff"])
        self.assertEqual(list(map(tuple, result.ambiguous[plain.ambiguous.colnames])),
                         list(map(tuple, plain.ambiguous)))
        for row in result.ambiguous:
            ai = list(self.a["id"]).index(row["id_a"])
            bi = list(self.b["id"]).index(row["id_b"])
            expected_a = self.reference_position(self.a, ai, 2000., 2016.)
            expected_b = self.reference_position(self.b, bi, 2015.5, 2016.)
            np.testing.assert_allclose(
                [row[name] for name in self.columns],
                [expected_a.ra.deg, expected_a.dec.deg,
                 expected_b.ra.deg, expected_b.dec.deg],
                rtol=0, atol=1e-10)
        empty = match_tables(self.a[[3]], self.b[[3]], **kw,
                             include_propagated=True).ambiguous
        self.assertEqual(empty.colnames, result.ambiguous.colnames)
        self.assertEqual(len(empty), 0)

    def test_duplicate_display_ids_keep_candidate_row_positions(self):
        expected = match_tables(self.a, self.b, **self.kw,
                                include_propagated=True).ambiguous
        self.a["id"][2] = "a1"
        self.b["id"][2] = "b1"
        actual = match_tables(self.a, self.b, **self.kw, id_a="id", id_b="id",
                              include_propagated=True).ambiguous
        self.assertEqual(len(actual), len(expected))
        for name in self.columns + ["sep_arcsec", "reason"]:
            np.testing.assert_array_equal(actual[name], expected[name])

    def test_flag_only_adds_positions_without_changing_existing_outputs(self):
        plain = match_tables(self.a, self.b, **self.kw, id_a="id", id_b="id")
        flagged = match_tables(self.a, self.b, **self.kw, id_a="id", id_b="id",
                               include_propagated=True)
        self.assertEqual(plain.ambiguous.colnames, self.base_columns)
        self.assertEqual(flagged.ambiguous.colnames,
                         self.base_columns + self.columns)
        self.assertEqual(plain.warnings, flagged.warnings)
        for name in ("matched", "unmatched_a", "unmatched_b", "ambiguous"):
            expected = getattr(plain, name)
            actual = getattr(flagged, name)
            a, b = io.StringIO(), io.StringIO()
            expected.write(a, format="ascii.csv")
            actual[expected.colnames].write(b, format="ascii.csv")
            self.assertEqual(a.getvalue(), b.getvalue(), name)

    def test_empty_ambiguous_csv_has_optional_headers(self):
        a, b = self.a[[3]], self.b[[3]]
        for include in (False, True):
            with self.subTest(include=include):
                result = match_tables(a, b, **self.kw, id_a="id", id_b="id",
                                      include_propagated=include)
                self.assertEqual(len(result.matched), 1)
                self.assertEqual(len(result.ambiguous), 0)
                names = self.base_columns + (self.columns if include else [])
                self.assertEqual(result.ambiguous.colnames, names)
                # Astropy writes the platform line ending, including CRLF on Windows.
                output = io.StringIO(newline=None)
                result.ambiguous.write(output, format="ascii.csv")
                self.assertEqual(output.getvalue(), ",".join(names) + "\n")

    def test_parallax_demo_matches_plain_ids_with_one_fallback(self):
        examples = Path(__file__).resolve().parents[1] / "examples"
        with tempfile.TemporaryDirectory() as d:
            def run(a, b, prefix, *flags):
                args = [str(examples / a), str(examples / b),
                        "--epoch-a", "2000", "--epoch-b", "2015.5",
                        "--to-epoch", "2016", "--id-a", "id", "--id-b", "id",
                        "--out", str(Path(d) / prefix), *flags]
                err = io.StringIO()
                with redirect_stdout(io.StringIO()), redirect_stderr(err):
                    code = cli_main(args)
                self.assertEqual(code, 0, err.getvalue())
                pairs = Table.read(Path(d) / (prefix + "_matched.csv"))
                return sorted(zip(pairs["id_a"], pairs["id_b"])), err.getvalue()

            plain, _ = run("cat_a.csv", "cat_b.fits", "plain")
            pairs, warning = run("cat_a_parallax.csv", "cat_b_parallax.csv",
                                 "parallax", "--parallax-a", "parallax_mas",
                                 "--parallax-b", "parallax_mas")
            self.assertEqual(pairs, plain)
            self.assertIn(("S2", "S2"), pairs)
            self.assertIn("catalogue B: 1 row(s)", warning)
            self.assertIn("using direction-only propagation", warning)

    def test_cli_propagated_columns_in_worked_example(self):
        examples = Path(__file__).resolve().parents[1] / "examples"
        with tempfile.TemporaryDirectory() as d:
            args = [str(examples / "cat_a.csv"),
                    str(examples / "cat_b.fits"), "--epoch-a", "2000.0",
                    "--epoch-b", "2015.5", "--to-epoch", "2016.0",
                    "--radius", "2.0", "--id-a", "id", "--id-b", "id"]
            for flag, prefix in (([], "plain"), (["--propagated-columns"], "prop")):
                out, err = io.StringIO(), io.StringIO()
                with redirect_stdout(out), redirect_stderr(err):
                    code = cli_main(args + flag + ["--out", str(Path(d) / prefix)])
                self.assertEqual(code, 0, err.getvalue())
                self.assertEqual(out.getvalue().splitlines()[:4],
                                 ["Matched: 4", "Ambiguous: 3",
                                  "Unmatched in A: 1", "Unmatched in B: 1"])
            plain = Table.read(Path(d) / "plain_ambiguous.csv")
            prop = Table.read(Path(d) / "prop_ambiguous.csv")
            self.assertEqual(plain.colnames, self.base_columns)
            self.assertEqual(prop.colnames, self.base_columns + self.columns)
            self.assertEqual(len(prop), 3)
            self.assertEqual(list(map(tuple, prop[self.base_columns])),
                             list(map(tuple, plain)))
            for name in ("unmatched_a", "unmatched_b"):
                self.assertEqual((Path(d) / f"plain_{name}.csv").read_bytes(),
                                 (Path(d) / f"prop_{name}.csv").read_bytes())
            a = Table.read(examples / "cat_a.csv")
            b = Table.read(examples / "cat_b.fits")
            for row in prop:
                ai = list(a["id"]).index(row["id_a"])
                bi = list(b["id"]).index(row["id_b"])
                expected_a = self.reference_position(a, ai, 2000., 2016.)
                expected_b = self.reference_position(b, bi, 2015.5, 2016.)
                np.testing.assert_allclose(
                    [row[name] for name in self.columns],
                    [expected_a.ra.deg, expected_a.dec.deg,
                     expected_b.ra.deg, expected_b.dec.deg],
                    rtol=0, atol=1e-10)
