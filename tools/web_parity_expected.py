"""Generate expected matcher results (CPython) for the web parity run.

Usage: ../venv/bin/python tools/web_parity_expected.py > /tmp/epochmatch-expected.json

The Node script tools/web_parity.mjs runs the same cases through the
browser package (docs/py/, via Pyodide, Astropy 7.0 + SciPy) and
requires the exit code, stdout, stderr and all four output CSVs to
match exactly.
"""
import contextlib
import io
import json
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from epochmatch import cli  # noqa: E402

BASE = ["--epoch-a", "2000.0", "--epoch-b", "2015.5", "--to-epoch", "2016.0",
        "--radius", "2.0", "--id-a", "id", "--id-b", "id", "--out", "result"]
CASES = [
    {"case": "demo-fits", "files": {"a.csv": "examples/cat_a.csv",
                                    "b.fits": "examples/cat_b.fits"},
     "argv": ["a.csv", "b.fits"] + BASE},
    {"case": "sexagesimal", "files": {"a.csv": "examples/cat_sex.csv",
                                      "b.fits": "examples/cat_b.fits"},
     "argv": ["a.csv", "b.fits"] + BASE},
    {"case": "votable", "files": {"a.csv": "examples/cat_a.csv",
                                  "b.vot": "examples/cat_b.vot"},
     "argv": ["a.csv", "b.vot"] + BASE},
    {"case": "parallax",
     "files": {"a.csv": "examples/cat_a_parallax.csv",
               "b.csv": "examples/cat_b_parallax.csv"},
     "argv": ["a.csv", "b.csv"] + BASE +
     ["--parallax-a", "parallax_mas", "--parallax-b", "parallax_mas"]},
    {"case": "no-proper-motion", "files": {"a.csv": "examples/cat_nopm.csv",
                                           "b.fits": "examples/cat_b.fits"},
     "argv": ["a.csv", "b.fits"] + BASE},
    {"case": "bad-column", "files": {"a.csv": "examples/cat_a.csv",
                                     "b.csv": "examples/cat_a.csv"},
     "argv": ["a.csv", "b.csv"] + BASE + ["--ra-col", "nope"]},
]
OUTPUTS = ["result_matched.csv", "result_unmatched_a.csv",
           "result_unmatched_b.csv", "result_ambiguous.csv"]

root = Path(__file__).resolve().parent.parent
out = []
for case in CASES:
    with tempfile.TemporaryDirectory() as td:
        for name, src in case["files"].items():
            Path(td, name).write_bytes((root / src).read_bytes())
        import os
        old = os.getcwd()
        os.chdir(td)
        try:
            stdout, stderr = io.StringIO(), io.StringIO()
            try:
                with contextlib.redirect_stdout(stdout), \
                        contextlib.redirect_stderr(stderr):
                    code = cli.main(case["argv"])
            except SystemExit as exc:
                code = exc.code if isinstance(exc.code, int) else 2
            outputs = {}
            for name in OUTPUTS:
                if Path(name).exists():
                    outputs[name] = Path(name).read_text()
        finally:
            os.chdir(old)
    out.append({"case": case["case"], "code": code,
                "stdout": stdout.getvalue(), "stderr": stderr.getvalue(),
                "outputs": outputs})
print(json.dumps(out))
