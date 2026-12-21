"""Day 4 runner: runs baseline_metrics.py, baseline_bootstrap.py and baseline_figure.py in order, each as its own command-line script (no computation here).
Inputs/outputs: those of the three scripts; each script's output is also written to results/logs/<script>.txt, and the concatenation to results/logs/baselines.txt."""
import sys, subprocess, pathlib
sys.path.insert(0, pathlib.Path(__file__).parent.as_posix())
import no_sealed; no_sealed.install()
HERE = pathlib.Path(__file__).parent; LOGS = HERE.parent / "results" / "logs"

def main():
    parts = []
    for name in ["baseline_metrics", "baseline_bootstrap", "baseline_figure"]:
        r = subprocess.run([sys.executable, "-I", str(HERE / f"{name}.py")], capture_output=True, text=True)
        (LOGS / f"{name}.txt").write_text(r.stdout)
        if r.returncode: sys.stderr.write(r.stderr); raise SystemExit(f"{name}.py failed (exit {r.returncode})")
        parts.append(r.stdout)
    (LOGS / "baselines.txt").write_text("".join(parts)); print("".join(parts), end="")

if __name__ == "__main__":
    main()
