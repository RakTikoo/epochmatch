// Web parity: run the shipped browser package (docs/py/) under Pyodide
// (Node) over the same cases as tools/web_parity_expected.py and compare
// exit code, stdout, stderr and the four output CSVs exactly.
// Usage: PYODIDE_DIR=/path/to/node_modules/pyodide node tools/web_parity.mjs /tmp/epochmatch-expected.json
import { readFileSync } from "node:fs";
import { pathToFileURL } from "node:url";

const dir = process.env.PYODIDE_DIR;
if (!dir) { console.error("set PYODIDE_DIR"); process.exit(2); }
const { loadPyodide } = await import(pathToFileURL(dir + "/pyodide.mjs").href);
const pyodide = await loadPyodide({ indexURL: dir + "/" });
await pyodide.loadPackage(["astropy", "scipy"]);

pyodide.FS.mkdir("/pkg"); pyodide.FS.mkdir("/pkg/epochmatch");
for (const f of ["__init__.py", "__main__.py", "cli.py", "core.py"]) {
  pyodide.FS.writeFile("/pkg/epochmatch/" + f, readFileSync("docs/py/epochmatch/" + f, "utf8"));
}
pyodide.runPython("import sys; sys.path.insert(0, '/pkg')");

const BASE = ["--epoch-a", "2000.0", "--epoch-b", "2015.5", "--to-epoch", "2016.0", "--radius", "2.0", "--id-a", "id", "--id-b", "id", "--out", "result"];
const CASES = [
  { case: "demo-fits", files: { "a.csv": "examples/cat_a.csv", "b.fits": "examples/cat_b.fits" }, argv: ["a.csv", "b.fits", ...BASE] },
  { case: "sexagesimal", files: { "a.csv": "examples/cat_sex.csv", "b.fits": "examples/cat_b.fits" }, argv: ["a.csv", "b.fits", ...BASE] },
  { case: "votable", files: { "a.csv": "examples/cat_a.csv", "b.vot": "examples/cat_b.vot" }, argv: ["a.csv", "b.vot", ...BASE] },
  { case: "parallax", files: { "a.csv": "examples/cat_a_parallax.csv", "b.csv": "examples/cat_b_parallax.csv" }, argv: ["a.csv", "b.csv", ...BASE, "--parallax-a", "parallax_mas", "--parallax-b", "parallax_mas"] },
  { case: "no-proper-motion", files: { "a.csv": "examples/cat_nopm.csv", "b.fits": "examples/cat_b.fits" }, argv: ["a.csv", "b.fits", ...BASE] },
  { case: "bad-column", files: { "a.csv": "examples/cat_a.csv", "b.csv": "examples/cat_a.csv" }, argv: ["a.csv", "b.csv", ...BASE, "--ra-col", "nope"] },
];
const OUTPUTS = ["result_matched.csv", "result_unmatched_a.csv", "result_unmatched_b.csv", "result_ambiguous.csv"];

const expected = JSON.parse(readFileSync(process.argv[2], "utf8"));
let fail = 0, ci = 0;
for (const c of CASES) {
  const want = expected.find((e) => e.case === c.case);
  const cdir = "/case" + (ci++);
  pyodide.FS.mkdir(cdir);
  for (const [name, src] of Object.entries(c.files)) {
    pyodide.FS.writeFile(cdir + "/" + name, readFileSync(src));
  }
  pyodide.globals.set("argv", c.argv);
  const got = JSON.parse(pyodide.runPython([
    "import io, json, os, contextlib",
    "os.chdir(" + JSON.stringify(cdir) + ")",
    "from epochmatch import cli",
    "_o, _e = io.StringIO(), io.StringIO()",
    "try:",
    "    with contextlib.redirect_stdout(_o), contextlib.redirect_stderr(_e):",
    "        _code = cli.main([str(x) for x in argv.to_py()])",
    "except SystemExit as _x:",
    "    _code = _x.code if isinstance(_x.code, int) else 2",
    "_outs = {}",
    "for _n in " + JSON.stringify(OUTPUTS) + ":",
    "    if os.path.exists(_n):",
    "        _outs[_n] = open(_n).read()",
    "_r = {'code': _code, 'stdout': _o.getvalue(), 'stderr': _e.getvalue(), 'outputs': _outs}",
    "json.dumps(_r)",
  ].join("\n")));
  const diffs = [];
  if (got.code !== want.code) diffs.push(`code ${want.code} vs ${got.code}`);
  if (got.stdout !== want.stdout) diffs.push("stdout");
  if (got.stderr !== want.stderr) diffs.push("stderr");
  if (JSON.stringify(got.outputs) !== JSON.stringify(want.outputs)) {
    for (const n of OUTPUTS) {
      if (got.outputs[n] !== want.outputs[n]) diffs.push("output " + n);
    }
  }
  if (diffs.length) {
    fail++;
    console.log("MISMATCH " + c.case + ": " + diffs.join(", "));
    if (diffs.includes("stdout")) { console.log("  stdout cpython:", JSON.stringify(want.stdout)); console.log("  stdout pyodide:", JSON.stringify(got.stdout)); }
    if (diffs.includes("stderr")) { console.log("  stderr cpython:", JSON.stringify(want.stderr)); console.log("  stderr pyodide:", JSON.stringify(got.stderr)); }
    for (const d of diffs) if (d.startsWith("output")) { const n = d.slice(7); console.log("  " + n + " cpython:", JSON.stringify((want.outputs[n] || "").slice(0, 300))); console.log("  " + n + " pyodide:", JSON.stringify((got.outputs[n] || "").slice(0, 300))); }
  }
}
console.log(`web parity: ${CASES.length - fail}/${CASES.length} cases match`);
process.exit(fail ? 1 : 0);
