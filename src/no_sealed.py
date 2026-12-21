"""Library (no command line): makes the sealed held-out file unreadable from the baseline code. install() wraps pandas.read_csv, builtins.open and pathlib.Path.open/read_bytes/read_text so that any path containing
'sealed_heldout' raises PermissionError. Imported by baselines.py, baseline_metrics.py, baseline_bootstrap.py, baseline_figure.py and evaluate.py. Since 2026-12-12 the sealed file holds identifiers only; the only script that may join them to scores is src/final_eval.py, which does NOT import this module, and install() also makes `import final_eval` raise ImportError in any process that installed the guard.
Inputs: none. Outputs: none (it only blocks reads and that import)."""
import builtins, pathlib, sys
import pandas as pd

TOKEN = "sealed_heldout"
def _check(path):
    try: s = str(path)
    except Exception: return
    if TOKEN in s.lower(): raise PermissionError(f"BLOCKED: {TOKEN} must not be read by development and baseline code (it is scored once, on Day 7)")

def install():
    if getattr(builtins, "_no_sealed_installed", False): return
    _open = builtins.open; _rc = pd.read_csv; _po, _prb, _prt = pathlib.Path.open, pathlib.Path.read_bytes, pathlib.Path.read_text
    def open_(f, *a, **k): _check(f); return _open(f, *a, **k)
    def read_csv_(f, *a, **k): _check(f); return _rc(f, *a, **k)
    def p_open(self, *a, **k): _check(self); return _po(self, *a, **k)
    def p_rb(self): _check(self); return _prb(self)
    def p_rt(self, *a, **k): _check(self); return _prt(self, *a, **k)
    class _BlockFinalEval:                                   # the scoring script must not be importable from guarded (development) code
        def find_spec(self, name, path=None, target=None):
            if name == "final_eval": raise ImportError("BLOCKED: final_eval joins the sealed identifiers to scores; it is run from the command line on Day 7 only")
    sys.meta_path.insert(0, _BlockFinalEval())
    builtins.open = open_; pd.read_csv = read_csv_; pathlib.Path.open = p_open; pathlib.Path.read_bytes = p_rb; pathlib.Path.read_text = p_rt; builtins._no_sealed_installed = True
