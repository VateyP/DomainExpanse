"""Day 4 (rule frozen 2026-12-12): flag variants near the assay limits. implied dG = wild-type dG + DMS_score."""
import sys, pathlib, pandas as pd
sys.path.insert(0, pathlib.Path(__file__).parent.as_posix())
from config import *
V = pd.read_csv(PROCESSED / "single_substitutions.csv.gz", usecols=["DMS_filename", "mutant", "DMS_score"]); W = pd.read_csv(PROCESSED / "wt_dg_by_domain.csv")[["DMS_filename", "wt_dg_med"]]
X = V.merge(W, on="DMS_filename", how="left"); assert X.wt_dg_med.notna().all() and len(X) == len(V)
X["implied_dG"] = X.wt_dg_med + X.DMS_score; X["near_limit_low"] = X.implied_dG < NEAR_LIMIT_LOW; X["near_limit_high"] = X.implied_dG > NEAR_LIMIT_HIGH
X["near_limit"] = X.near_limit_low | X.near_limit_high
X[["DMS_filename", "mutant", "implied_dG", "near_limit_low", "near_limit_high", "near_limit"]].to_csv(VARIANT_FLAGS_FILE, index=False)
print(f"rule: implied dG < {NEAR_LIMIT_LOW} or > {NEAR_LIMIT_HIGH}; implied dG range {X.implied_dG.min():.3f} to {X.implied_dG.max():.3f}")
print(f"flagged low {int(X.near_limit_low.sum())} ({X.near_limit_low.mean():.2%}), high {int(X.near_limit_high.sum())} ({X.near_limit_high.mean():.2%}), total {int(X.near_limit.sum())} ({X.near_limit.mean():.2%}) of {len(X):,}")
g = X.groupby("DMS_filename").near_limit.agg(["sum", "mean", "size"]); print("per domain flagged share: median %.3f, max %.3f (%s), domains with >20%% flagged: %d; min unflagged variants in a domain: %d" % (g["mean"].median(), g["mean"].max(), g["mean"].idxmax(), (g["mean"] > .2).sum(), (g["size"] - g["sum"]).min()))
