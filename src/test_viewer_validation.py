"""Day 11 step 10: test the validation panel of viewer/index.html in headless Chrome. Nothing is modelled, scored, refitted or changed; the sealed identifier file is not opened (guard in no_sealed.py).
What:    every number that the rendered panel shows is read from the page (table cells, text, and the data attributes and positions of the drawn marks) and compared with the SOURCE files, recomputed here, not taken from viewer/data/validation.json:
         (1) the regime figure, dev and sealed, for each of the three kinds of bars (fold spread, spread across domains, seed spread): the mean per-domain rho, sd, recall, fold range, seed sd, domains, variants of the tables, and the position of every marker and bar end.
             rho_mean, rho_sd, recall_mean and recall_sd are RECOMPUTED from the per-domain files (results/m1_per_domain.csv, m2_per_domain.csv, baselines_per_domain.csv, final_eval_sealed.csv) and must equal the saved summary files (results/m1_metrics.csv, m2_metrics.csv, baselines_metrics.csv, final_eval_summary.csv)
             to 1e-9; fold ranges are read from the saved fold files and results/model_comparison.csv, seed sd from m1_seed_spread.csv and m2_seed_spread.csv;
         (2) the leakage gap table and figure: the gap is recomputed as mean rho(A) minus mean rho(C primary) from the per-domain files and compared with the saved gap files (m1_leakage_gap.csv, m2_leakage_gap.csv, baselines_leakage_gap.csv); lo and hi from those files; B1 and B2 gap exactly 0;
         (3) the sealed panel: A, B, C for M1 and M2 only; the texts "not scored on the sealed set" for the baselines and for the gap, and no gap number or baseline mark in the sealed panel;
         (4) the nearest-training-domain identity of all 64 domains, RECOMPUTED here from data/processed/pairwise_identity.csv, data/processed/dev_splits.csv and results/sealed_bundles.csv by a third code path (numpy matrix); the summary table (min, quartiles, median, 99.9th, max, mean) and the saved null
             (results/null_identity.csv.gz): the text with the real and null means (the three single-pair dashed lines of step 10 are gone: the test asserts none is drawn);
             step 11: the shuffled highest identity over n training domains (results/nearest_identity_null_dist.csv.gz, summary and per-domain csv): the summary and the per-domain counts are RECOMPUTED here from the saved 30,000 maxima with numpy and must equal the saved csv files (1e-12);
             the drawn marks (line min to max, box 2.5th to 97.5th percentile, tick at the median, with positions), the second table, the explanation text, and the selected-domain sentence with its count and percentage; the selected-domain sentence for every domain; every dot of the strip;
         (5) the per-domain scatter for every domain and both models: every point (measured, predicted, flag, position), the axis range, the point count, the saved per-domain rho and recall in the caption, the badge; development points are the out-of-fold predictions, sealed points the saved final-model predictions;
         (6) the counts table (results/dev_fold_table.csv, results/sealed_summary.csv), the text "not built" for the map, and the two limits (canary status; the sealed set was scored once) in the Limitations panel, which must equal the text of the domain JSON file and are not repeated in the validation panel.
         The domain-independent parts are read in the first page of each browser run (8 pages); the domain-dependent parts (scatter, identity sentence, dots, limits) in every page.
         --self-test damages in the browser a table number, a scatter point and the identity sentence of RCRO_LAMBD and asserts that exactly those are reported.
Inputs:  viewer/index.html, viewer/data/glossary.json (text templates), index.json (labels), the domain JSON files (limits only), the source CSVs above, no_sealed guard; Google Chrome (headless, 3D library disabled for this test).
Outputs: results/test_viewer_validation.csv (one row per domain: counts), results/logs/test_viewer_validation.txt (the printout, with every mismatch). Exit code 0 only if there is no mismatch.
Usage:   python -I src/test_viewer_validation.py [--self-test] [--domains A,B] [--chrome PATH] [--chunk 8]"""
import sys, pathlib, json, math, argparse, tempfile, os
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
import numpy as np, pandas as pd
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from config import *
import no_sealed; no_sealed.install()
from test_viewer_table import CHROME, VIEWER, AAS, dq
from test_viewer_ranking import fx, tpl, serve_and_run, load_sources as rank_sources, domain_table

METHODS = [("M1", "M1"), ("M2", "M2"), ("B0", "B0 pair mean"), ("B1", "B1 BLOSUM62"), ("B2", "B2 burial x dHyd")]; REGS = [("A", "A"), ("B", "B"), ("C", "C_primary")]; UNC = ("fold", "domain", "seed")
GROUPS = ["nearest training domain, development domains (out-of-fold)", "nearest training domain, sealed domains", "all 2016 real domain pairs (saved)", "shuffled null, 100800 pairs (saved)"]

HARNESS = r"""<!DOCTYPE html><html><head><meta charset="utf-8"></head><body><pre id="out">running</pre>
<script>
const DOMS = __DOMS__, STATIC = __STATIC__, DAMAGE = __DAMAGE__, sleep = (ms) => new Promise((r) => setTimeout(r, ms)), out = { domains: {}, error: null };
async function waitFor(fn, what) { for (let i = 0; i < 800; i++) { try { if (fn()) return; } catch (e) {} await sleep(50); } throw new Error("timeout: " + what); }
async function openDomain(dom, n) { const f = document.createElement("iframe"); f.width = 1440; f.height = 1000; document.body.append(f); await new Promise((res) => { f.onload = res; f.src = "viewer/index.html#" + dom; }); await waitFor(() => f.contentDocument.querySelectorAll(".col").length === n && f.contentDocument.querySelector("#val-id-sel") && f.contentDocument.querySelector("#val-scatter-svg"), "page " + dom); return f; }
(async () => {
  try {
    for (const dom of Object.keys(DOMS)) {
      const n = DOMS[dom], f = await openDomain(dom, n), d = f.contentDocument, res = { static: null, models: {}, id: null, limits: null };
      const T = (sel) => { const t = d.querySelector(sel); return t ? { head: [...t.querySelectorAll("thead th")].map((x) => x.textContent), rows: [...t.querySelectorAll("tbody tr")].map((tr) => [...tr.cells].map((c) => c.textContent)) } : null; };
      const X = (sel) => { const e = d.querySelector(sel); return e ? e.textContent : null; };
      const P = (sel) => [...d.querySelectorAll(sel + " g.pt")].map((g) => ({ method: g.dataset.method, group: g.dataset.group, value: g.dataset.value, x: g.dataset.x, y: g.dataset.y, lo: g.dataset.lo ?? null, hi: g.dataset.hi ?? null, x1: g.dataset.x1 ?? null, x2: g.dataset.x2 ?? null }));
      const dmg = (view) => { for (const x of DAMAGE.filter((q) => q.dom === dom && q.view === view)) { if (x.kind === "table") d.querySelectorAll(x.sel + " tbody tr")[x.row].cells[x.cell].textContent = x.text; else if (x.kind === "attr") d.querySelectorAll(x.sel)[x.idx].setAttribute(x.attr, x.value); else if (x.kind === "text") { const e = d.querySelector(x.sel); e.textContent = e.textContent.replace(x.find, x.text); } } };
      if (STATIC.includes(dom)) {
        res.static = {};
        for (const u of ["fold", "domain", "seed"]) {
          d.querySelector('input[name="valunc"][value="' + u + '"]').click(); dmg("static-" + u);
          res.static[u] = { dev: P("#val-dev"), sealed: P("#val-sealed"), devTab: T("#val-dev table.vtab"), sealedTab: T("#val-sealed table.vtab"), note: X("#val-unc-note"), noteSealed: X("#val-unc-note-sealed"), naDev: X("#val-na-dev"),
            sealedText: X("#val-sealed-text"), scoring: X("#val-scoring"), baselines: X("#val-dev details #val-baselines"), baselinesOutside: d.querySelectorAll("#val-dev > p#val-baselines").length, caveat: X("#val-caveat"), gone: ["#val-sealed-note", "#val-sealed-nobase", "#val-sealed-nogap", "#val-na-sealed", "#val-id-nullmax"].filter((q) => d.querySelector(q)), sealedMarks: d.querySelectorAll("#val-sealed g.pt").length, sealedMethods: [...new Set([...d.querySelectorAll("#val-sealed g.pt")].map((g) => g.dataset.method))] };
        }
        d.querySelector('input[name="valunc"][value="fold"]').click();
        res.static.gap = { pts: P("#val-gap-dev"), tab: T("#val-gap-dev table.vtab"), zero: X("#val-gap-zero"), bars: [...d.querySelectorAll("#val-gap-dev p.note")][0].textContent, constr: [...d.querySelectorAll("#val-gap-dev svg text")].filter((t) => t.textContent.includes("construction")).map((t) => t.textContent), sealedHasGap: d.querySelectorAll("#val-sealed svg[data-kind=gap]").length };
        res.static.counts = T("#val-counts table.vtab"); res.static.umap = X("#val-umap"); res.static.idnull = X("#val-id-null"); res.static.idtab = T("#val-id table.vtab");
        res.static.nref = d.querySelectorAll("#val-id-svg line.ref").length; res.static.nullmax = X("#val-id-more"); res.static.idnote = X("#val-id-note"); res.static.idmoreInToggle = d.querySelectorAll("#val-id details #val-id-more").length; res.static.nulltab = (() => { const t = d.querySelectorAll("#val-id table.vtab")[1]; return t ? { head: [...t.querySelectorAll("thead th")].map((x) => x.textContent), rows: [...t.querySelectorAll("tbody tr")].map((tr) => [...tr.cells].map((c) => c.textContent)) } : null; })(); res.static.nullcap = X("#val-id-caption");
        res.static.bars = [...d.querySelectorAll("#val-id-svg g.nb")].map((g) => ({ n: g.dataset.n, role: g.dataset.role, v: [g.dataset.min, g.dataset.q025, g.dataset.median, g.dataset.q975, g.dataset.max], x: [g.dataset.xmin, g.dataset.xq025, g.dataset.xmedian, g.dataset.xq975, g.dataset.xmax], y: g.dataset.y, drawn: [...g.children].map((e) => [e.tagName, e.getAttribute("x1") ?? e.getAttribute("x"), e.getAttribute("x2") ?? e.getAttribute("width"), e.getAttribute("y1") ?? e.getAttribute("y"), e.getAttribute("y2") ?? e.getAttribute("height")]) }));
        res.static.barlabels = [...d.querySelectorAll("#val-id-svg text")].map((t) => t.textContent).filter((t) => t.startsWith("shuffled highest"));
      }
      { const vb = d.getElementById("valbox"), was = vb.open; vb.open = true; const cs = (e) => d.defaultView.getComputedStyle(e);        // the three rows of figures, measured with the section open
        res.rows = ["#val-figs", "#val-row2", "#val-row3"].map((sel) => { const row = d.querySelector(sel), cols = [...row.children].filter((e) => e.classList.contains("vcol")), r = cols.map((c) => c.getBoundingClientRect()), h3 = cols.map((c) => { const e = c.querySelector("h3"); return e ? e.getBoundingClientRect().top : null; });
          return { sel, ids: cols.map((c) => c.id || (c.querySelector("[id]") || {}).id), n: cols.length, tops: r.map((x) => Math.round(x.top * 10) / 10), h3tops: h3.map((x) => x == null ? null : Math.round(x * 10) / 10), lefts: r.map((x) => Math.round(x.left)), rights: r.map((x) => Math.round(x.right)), ruleColor: cs(row).columnRuleColor, ruleW: cs(row).columnRuleWidth, ruleStyle: cs(row).columnRuleStyle, borderTop: cs(row).borderTopColor, borderTopW: cs(row).borderTopWidth, svgOverflow: [...row.querySelectorAll("svg.vsvg")].filter((v) => v.getBoundingClientRect().right > row.getBoundingClientRect().right + 1).length, height: Math.round(row.getBoundingClientRect().height), ovx: cols.map((c) => cs(c).overflowX), clipped: cols.map((c) => c.scrollWidth > c.clientWidth + 1) }; });
        vb.open = was; }
      res.limits = [...d.querySelectorAll("#limits-list li")].map((e) => e.textContent); res.valText = d.getElementById("val-sec").textContent;
      res.id = { sel: null, selnull: X("#val-id-sel-null"), pts: [...d.querySelectorAll("#val-id-svg circle.idp")].map((c) => ({ domain: c.dataset.domain, id: c.dataset.id, role: c.dataset.role, cx: c.getAttribute("cx"), cy: c.getAttribute("cy"), sel: c.classList.contains("sel") })) };
      for (const m of ["M1", "M2"]) {
        d.querySelector('input[name="model"][value="' + m + '"]').click(); await waitFor(() => d.querySelector("#val-scatter-cap").textContent.includes(", " + m + ":"), "scatter " + m); dmg("model-" + m);
        const svg = d.getElementById("val-scatter-svg"), cap = d.getElementById("val-scatter-cap");
        res.models[m] = { cap: cap.textContent, badgeSealed: cap.querySelector(".badge").classList.contains("sealed"), n: svg.dataset.n, lo: svg.dataset.lo, hi: svg.dataset.hi, idsel: X("#val-id-sel"),
          pts: [...svg.querySelectorAll("circle.dot")].map((c) => [c.dataset.mutant, c.dataset.m, c.dataset.p, c.dataset.flag, c.getAttribute("cx"), c.getAttribute("cy"), c.classList.contains("sealed") ? 1 : 0]) };
      }
      out.domains[dom] = res; f.remove();
    }
  } catch (e) { out.error = String(e && e.stack || e); }
  document.getElementById("out").textContent = JSON.stringify(out);
})();
</script></body></html>"""

def fs(x, nd):
    """Expected text of a number the page writes with its fs(): the page's minus sign, then toFixed(nd). Step 12a-3: half-up rounding of the decimal value of the source number (not of its binary expansion)."""
    v = dq(x)
    return ("−" if v < 0 else "") + f"{abs(v).quantize(Decimal(1).scaleb(-nd), rounding=ROUND_HALF_UP):.{nd}f}"

def Q(v):
    """exact rational value of a number as the source file writes it (an int, a Fraction, or the decimal of a float)"""
    return v if isinstance(v, Fraction) else Fraction(dq(v))

def x2(v):
    """Expected text of a drawing coordinate that the page writes with X2() = toFixed(2): half-up rounding of the exact rational value (step 12a-3: the position is computed here in exact arithmetic, not with the page's float expression). Coordinates are not negative."""
    f = Q(v); assert f >= 0, v; n = int(f * 100 + Fraction(1, 2))
    return f"{n // 100}.{n % 100:02d}"

# ---------------------------------------------------------------- expectations
class Src:
    def __init__(self, doms):
        self.G = json.loads((VIEWER / "data" / "glossary.json").read_text()); self.ui = self.G["ui"]; self.idx = {e["id"]: e for e in json.loads((VIEWER / "data" / "index.json").read_text())["domains"]}
        self.rs = rank_sources(sorted(self.idx)); self.sealed = self.rs["sealed"]; self.E = {d: {m: domain_table(d, m, self.rs) for m in ("m1", "m2")} for d in doms}
        R = lambda f: pd.read_csv(RESULTS / f)
        self.pd_model = {"M1": R("m1_per_domain.csv"), "M2": R("m2_per_domain.csv")}; self.pd_base = R("baselines_per_domain.csv"); self.fe = R("final_eval_sealed.csv"); self.met = {"M1": R("m1_metrics.csv"), "M2": R("m2_metrics.csv"), "B": R("baselines_metrics.csv")}
        self.fsum = R("final_eval_summary.csv"); self.folds = {"M1": R("m1_folds.csv"), "M2": R("m2_folds.csv"), "B": R("baselines_folds.csv")}; self.seed = {"M1": R("m1_seed_spread.csv"), "M2": R("m2_seed_spread.csv")}
        self.gap = {"M1": R("m1_leakage_gap.csv"), "M2": R("m2_leakage_gap.csv"), "B": R("baselines_leakage_gap.csv")}; self.mc = R("model_comparison.csv"); self.recomp = [0, 0, []]       # recomputation counters
        self.make_cells(); self.make_identity()

    def per_domain(self, mid, name, rs):
        if mid in ("M1", "M2"): d = self.pd_model[mid]; return d[(d.regime == rs) & (d.subset == "all")]
        d = self.pd_base; return d[(d.regime == rs) & (d.method == name) & (d.subset == "all")]

    def make_cells(self):
        self.cells = {}; self.gap_exp = {}
        for mid, name in METHODS:
            self.cells[mid] = {}
            for rg, rs in REGS:
                pdm = self.per_domain(mid, name, rs); m = self.met[mid if mid in ("M1", "M2") else "B"]; m = m[(m.regime == rs) & (m.subset == "all")]; m = m[m.method == name]; assert len(m) == 1 and len(pdm) == 56, (mid, rg); m = m.iloc[0]
                rec = dict(rho_mean=pdm.rho.mean(), rho_sd=pdm.rho.std(ddof=1), recall_mean=pdm.recall.mean(), recall_sd=pdm.recall.std(ddof=1))
                for k, v in rec.items():
                    self.recomp[0] += 1; ok = abs(v - float(m[k])) < 1e-9; self.recomp[1] += ok
                    if not ok: self.recomp[2].append((mid, rg, k, v, float(m[k])))
                f = self.folds[mid] if mid in ("M1", "M2") else self.folds["B"][self.folds["B"].method == name]; f = f[f.regime == rs]; assert len(f) == 5
                sd = None
                if mid in ("M1", "M2"): sd = float(self.seed[mid][self.seed[mid].regime == rs].iloc[0].rho_mean_sd_over_seeds)
                self.cells[mid][rg] = dict(rho_mean=float(m.rho_mean), rho_sd=float(m.rho_sd), recall_mean=float(m.recall_mean), domains=int(m.domains), fold_min=float(f.rho_mean.min()), fold_max=float(f.rho_mean.max()), seed_sd=sd)
            row = self.mc[self.mc.model == mid].iloc[0]
            for rg, rs in (("A", "A"), ("C", "C_primary")):
                assert abs(row[f"fold_rho_min_{rs}"] - self.cells[mid][rg]["fold_min"]) < 1e-12 and abs(row[f"fold_rho_max_{rs}"] - self.cells[mid][rg]["fold_max"]) < 1e-12, (mid, rg)
            g = self.gap[mid] if mid in ("M1", "M2") else self.gap["B"][self.gap["B"].method == name]; g = g[g.subset == "all"].iloc[0]
            a = self.per_domain(mid, name, "A").set_index("domain").rho; c = self.per_domain(mid, name, "C_primary").set_index("domain").rho; gap = float((a - c).mean())
            self.recomp[0] += 1; ok = abs(gap - float(g.gap)) < 1e-9; self.recomp[1] += ok
            if not ok: self.recomp[2].append((mid, "gap", "gap", gap, float(g.gap)))
            self.gap_exp[mid] = dict(gap=float(g.gap), lo=float(g.lo), hi=float(g.hi))
        self.sealed_cells = {}
        for m in ("M1", "M2"):
            self.sealed_cells[m] = {}
            for rg in "ABC":
                d = self.fe[(self.fe.model == m) & (self.fe.regime == rg) & (self.fe.subset == "all")]; s = self.fsum[(self.fsum.model == m) & (self.fsum.regime == rg) & (self.fsum.subset == "all")].iloc[0]
                rec = dict(rho_mean=d.rho.mean(), rho_sd=d.rho.std(ddof=1), recall_mean=d.recall.mean(), recall_sd=d.recall.std(ddof=1))
                for k, v in rec.items():
                    self.recomp[0] += 1; ok = abs(v - float(s[k])) < 1e-9; self.recomp[1] += ok
                    if not ok: self.recomp[2].append(("sealed " + m, rg, k, v, float(s[k])))
                self.sealed_cells[m][rg] = dict(rho_mean=float(s.rho_mean), rho_sd=float(s.rho_sd), recall_mean=float(s.recall_mean), domains=int(s.domains), variants=int(s.variants))

    def make_identity(self):
        P = pd.read_csv(PROCESSED / "pairwise_identity.csv"); names = sorted(set(P.a) | set(P.b)); ix = {n: i for i, n in enumerate(names)}; n = len(names)
        S = np.full((n, n), np.nan); A = np.full((n, n), np.nan); TMIN = np.full((n, n), np.nan); TMAX = np.full((n, n), np.nan)
        for r in P.itertuples():
            for i, j in ((ix[r.a], ix[r.b]), (ix[r.b], ix[r.a])): S[i, j] = r.id_short; A[i, j] = r.id_aln; TMIN[i, j] = r.id_short_min_tie; TMAX[i, j] = r.id_short_max_tie
        fold = pd.read_csv(PROCESSED / "dev_splits.csv", usecols=["domain", "fold_C_primary"]).drop_duplicates().set_index("domain").fold_C_primary.astype(int)
        sealed = set(" ".join(pd.read_csv(RESULTS / "sealed_bundles.csv").members).split()); self.id = {}
        for d in names:
            tr = [y for y in names if y in fold.index and (d in sealed or fold[y] != fold[d])]; ti = [ix[y] for y in tr]; i = ix[d]; s = S[i, ti]; a = A[i, ti]
            bs = [y for y, v in zip(tr, s) if v == s.max()]; bs = sorted(bs)[0]; ba = sorted(y for y, v in zip(tr, a) if v == a.max())[0]; j = ix[bs]
            self.id[d] = dict(role="sealed_final" if d in sealed else "dev_oof", nearest=bs, id=float(S[i, j]), idaln=float(A[i, j]), tmin=float(TMIN[i, j]), tmax=float(TMAX[i, j]), ntrain=len(tr), med=float(np.median(s)), aln=float(a.max()), aln_dom=ba, ties=int((s == s.max()).sum()))
        N = pd.read_csv(RESULTS / "null_identity.csv.gz"); self.null = {k: dict(mean=float(N[k].mean()), p999=float(np.quantile(N[k], .999)), max=float(N[k].max())) for k in ("id_short", "id_aln")}
        def q(x): x = np.asarray(x, float); return dict(n=len(x), min=x.min(), q25=np.quantile(x, .25), median=np.median(x), q75=np.quantile(x, .75), max=x.max(), mean=x.mean())
        self.id_summary = []
        for g, role in ((GROUPS[0], "dev_oof"), (GROUPS[1], "sealed_final")):
            for dfn, key in (("id_short", "id"), ("id_aln", "aln")): self.id_summary.append((g, dfn, dict(q([v[key] for v in self.id.values() if v["role"] == role]), p99=None)))
        for g, src in ((GROUPS[2], P), (GROUPS[3], N)):
            for dfn in ("id_short", "id_aln"): self.id_summary.append((g, dfn, dict(q(src[dfn]), p99=float(np.quantile(src[dfn], .999)))))
        self.real_mean = float(P.id_short.mean()); self.real_max = float(P.id_short.max()); self.make_null()

    def make_null(self):
        """step 11: the shuffled highest identity over n pairs, recomputed from the saved 30,000 maxima (numpy) and compared with the saved summary and per-domain csv files"""
        D = pd.read_csv(RESULTS / "nearest_identity_null_dist.csv.gz"); Sm = pd.read_csv(RESULTS / "nearest_identity_null_summary.csv"); Dm = pd.read_csv(RESULTS / "nearest_identity_null_domains.csv"); col = {"id_short": "max_id_short", "id_aln": "max_id_aln"}
        self.null_rows = []; self.null_dom = {}
        for r in Sm.itertuples():
            x = D[D.n_training == r.n_training][col[r.definition]].values; rec = dict(mean=x.mean(), min=x.min(), q025=np.quantile(x, .025), median=np.median(x), q975=np.quantile(x, .975), q99=np.quantile(x, .99), max=x.max())
            for k, v in rec.items():
                self.recomp[0] += 1; ok = abs(float(v) - float(getattr(r, k))) < 1e-12; self.recomp[1] += ok
                if not ok: self.recomp[2].append(("null max", r.n_training, k, float(v), float(getattr(r, k))))
            self.null_rows.append((int(r.n_training), r.definition, int(r.n_domains), {k: float(v) for k, v in rec.items()}))
        for r in Dm.itertuples():
            xs_ = D[D.n_training == r.n_training].max_id_short.values; xa = D[D.n_training == r.n_training].max_id_aln.values; e = self.id[r.domain]; cs = int((xs_ >= e["id"]).sum()); ca = int((xa >= e["aln"]).sum())
            for k, v, w in (("count id_short", cs, r.null_ge_observed_id_short), ("count id_aln", ca, r.null_ge_observed_id_aln), ("median id_short", np.median(xs_), r.null_median_id_short), ("median id_aln", np.median(xa), r.null_median_id_aln)):
                self.recomp[0] += 1; ok = abs(float(v) - float(w)) < 1e-12; self.recomp[1] += ok
                if not ok: self.recomp[2].append(("null max", r.domain, k, float(v), float(w)))
            self.null_dom[r.domain] = dict(n=int(r.n_training), count=cs, countaln=ca, med=float(np.median(xs_)), medaln=float(np.median(xa)))

def pc(k):
    """percentage of the 10,000 draws from the integer count, one decimal, half up (exact decimal arithmetic)"""
    from decimal import Decimal, ROUND_HALF_UP
    return str((Decimal(int(k)) / Decimal(100)).quantize(Decimal("0.1"), rounding=ROUND_HALF_UP))

# ---------------------------------------------------------------- comparison
class Cmp:
    def __init__(self): self.n = 0; self.ok = 0; self.bad = []
    def eq(self, dom, view, item, got, want, tol=None):
        self.n += 1
        ok = (abs(float(got) - float(want)) <= tol) if (tol is not None and got is not None and want is not None) else (got == want)
        self.ok += bool(ok)
        if not ok: self.bad.append((dom, view, item, got, want))

def xs_chart(v, L, pw, hi): return Q(L) + max(Fraction(0), min(Q(hi), Q(v))) / Q(hi) * Q(pw)

def cmp_static(dom, st, S, c):
    ui = S.ui; MD = METHODS; L, pw = 128, 520 - 128 - 16
    for u in UNC:
        v = st[u]; view = "static-" + u
        for setname, cells, mets in (("dev", S.cells, MD), ("sealed", S.sealed_cells, MD[:2])):
            pts = v[setname]; c.eq(dom, view, setname + " number of marks", len(pts), len(mets) * 3)
            got = {(p["method"], p["group"]): p for p in pts}
            for i, (mid, _) in enumerate(mets):
                for k, (rg, _rs) in enumerate(REGS):
                    e = cells[mid][rg]; p = got.get((mid, rg)); item = f"{setname} {mid} {rg}"
                    if p is None: c.eq(dom, view, item + " mark present", None, "present"); continue
                    bar = None
                    if u == "fold": bar = (e["fold_min"], e["fold_max"]) if setname == "dev" else None
                    elif u == "domain": bar = (e["rho_mean"] - e["rho_sd"], e["rho_mean"] + e["rho_sd"])
                    else: bar = (e["rho_mean"] - e["seed_sd"], e["rho_mean"] + e["seed_sd"]) if setname == "dev" and e.get("seed_sd") is not None else None
                    c.eq(dom, view, item + " value", p["value"], e["rho_mean"], tol=1e-12); c.eq(dom, view, item + " x", p["x"], x2(xs_chart(e["rho_mean"], L, pw, 1))); c.eq(dom, view, item + " y", p["y"], x2(8 + 50 * i + 12 + 13 * k))
                    c.eq(dom, view, item + " bar present", p["lo"] is not None, bar is not None)
                    if bar is not None and p["lo"] is not None:
                        c.eq(dom, view, item + " bar lo", p["lo"], bar[0], tol=1e-12); c.eq(dom, view, item + " bar hi", p["hi"], bar[1], tol=1e-12); c.eq(dom, view, item + " bar x1", p["x1"], x2(xs_chart(bar[0], L, pw, 1))); c.eq(dom, view, item + " bar x2", p["x2"], x2(xs_chart(bar[1], L, pw, 1)))
        # tables
        t = v["devTab"]; c.eq(dom, view, "dev table head", t["head"], [ui["val_th_method"], ui["val_th_regime"], ui["val_th_rho"], ui["val_th_rhosd"], ui["val_th_fold"], ui["val_th_seed"], ui["val_th_recall"], ui["val_th_domains"]])
        want = [[name, rg, fs(S.cells[mid][rg]["rho_mean"], 4), fs(S.cells[mid][rg]["rho_sd"], 4), fs(S.cells[mid][rg]["fold_min"], 4) + " " + ui["val_to"] + " " + fs(S.cells[mid][rg]["fold_max"], 4),
                 ui["val_na"] if S.cells[mid][rg]["seed_sd"] is None else fs(S.cells[mid][rg]["seed_sd"], 5), fs(S.cells[mid][rg]["recall_mean"], 4), str(S.cells[mid][rg]["domains"])] for mid, name in MD for rg, _ in REGS]
        c.eq(dom, view, "dev table rows", len(t["rows"]), len(want))
        for r, (a, b) in enumerate(zip(t["rows"], want)):
            for j, (x, y) in enumerate(zip(a, b)): c.eq(dom, view, f"dev table row {r + 1} {b[0]} {b[1]} col {t['head'][j] if j < len(t['head']) else j}", x, y)
        t = v["sealedTab"]; c.eq(dom, view, "sealed table head", t["head"], [ui["val_th_method"], ui["val_th_regime"], ui["val_th_rho"], ui["val_th_rhosd"], ui["val_th_recall"], ui["val_th_domains"], ui["val_th_variants"]])
        want = [[name, rg, fs(S.sealed_cells[mid][rg]["rho_mean"], 4), fs(S.sealed_cells[mid][rg]["rho_sd"], 4), fs(S.sealed_cells[mid][rg]["recall_mean"], 4), str(S.sealed_cells[mid][rg]["domains"]), str(S.sealed_cells[mid][rg]["variants"])] for mid, name in MD[:2] for rg in "ABC"]
        c.eq(dom, view, "sealed table rows", len(t["rows"]), len(want))
        for r, (a, b) in enumerate(zip(t["rows"], want)):
            for j, (x, y) in enumerate(zip(a, b)): c.eq(dom, view, f"sealed table row {r + 1} {b[0]} {b[1]} col {t['head'][j] if j < len(t['head']) else j}", x, y)
        # words
        c.eq(dom, view, "dev spread note (shown for spread across domains and seed spread; the scoring paragraph carries the fold spread)", v["note"], None if u == "fold" else ui["val_note_" + u]); c.eq(dom, view, "dev seed-not-saved note", v["naDev"], ui["val_na_dev_seed"] if u == "seed" else None)
        c.eq(dom, view, "sealed spread note", v["noteSealed"], ui["val_note_domain"] if u == "domain" else None)
        c.eq(dom, view, "scoring paragraph under the first figure", v["scoring"], ui["val_scoring"]); c.eq(dom, view, "baselines paragraph is inside the table toggle", (v["baselines"], v["baselinesOutside"]), (ui["val_baselines"], 0))
        sc = S.sealed_cells["M1"]; c.eq(dom, view, "sealed paragraph (counts and the rest)", v["sealedText"], tpl(ui["val_sealed_text"], a=sc["A"]["variants"], b=sc["B"]["variants"], c=sc["C"]["variants"], d=sc["C"]["domains"]))
        c.eq(dom, view, "sealed paragraph says: scored once, final model, only the spread across domains saved, no gap computed, do not compare with development values", tuple(x in v["sealedText"] for x in ("Scored once, with the final model.", "only the spread across domains was saved", "No gap is computed", "Do not compare sealed values with development values.")), (True,) * 4)
        c.eq(dom, view, "removed paragraphs are gone", v["gone"], [])
        c.eq(dom, view, "sealed panel has only M1 and M2", sorted(v["sealedMethods"]), ["M1", "M2"]); c.eq(dom, view, "Day 4 disclosure text", v["caveat"], ui["val_caveat"])
    # gap
    g = st["gap"]; L, pw = 128, 376; c.eq(dom, "gap", "sealed panel holds a gap figure", g["sealedHasGap"], 0)
    got = {p["method"]: p for p in g["pts"]}; c.eq(dom, "gap", "marks", len(g["pts"]), 5)
    for i, (mid, name) in enumerate(MD):
        e = S.gap_exp[mid]; p = got[mid]
        for key, val in (("value", e["gap"]), ("lo", e["lo"]), ("hi", e["hi"])): c.eq(dom, "gap", f"{mid} {key}", p[key], val, tol=1e-12)
        c.eq(dom, "gap", f"{mid} x", p["x"], x2(xs_chart(e["gap"], L, pw, 0.15))); c.eq(dom, "gap", f"{mid} y", p["y"], x2(8 + 28 * i + 14))
        c.eq(dom, "gap", f"{mid} x1", p["x1"], x2(xs_chart(e["lo"], L, pw, 0.15))); c.eq(dom, "gap", f"{mid} x2", p["x2"], x2(xs_chart(e["hi"], L, pw, 0.15)))
    for mid in ("B1", "B2"): c.eq(dom, "gap", f"{mid} gap exactly 0 (no fitted parameters)", (S.gap_exp[mid]["gap"], S.gap_exp[mid]["lo"], S.gap_exp[mid]["hi"]), (0.0, 0.0, 0.0))
    t = g["tab"]; c.eq(dom, "gap", "table head", t["head"], [ui["val_th_method"], ui["val_th_gap"], ui["val_th_lo"], ui["val_th_hi"]])
    for r, ((mid, name), row) in enumerate(zip(MD, t["rows"])):
        e = S.gap_exp[mid]
        for j, (x, y) in enumerate(zip(row, [name, fs(e["gap"], 4), fs(e["lo"], 4), fs(e["hi"], 4)])): c.eq(dom, "gap", f"table row {name} col {t['head'][j]}", x, y)
    c.eq(dom, "gap", "gap paragraph (definition and bootstrap)", g["bars"], tpl(ui["val_gap_text"], n=N_BOOTSTRAP)); c.eq(dom, "gap", "zero-by-construction sentence", g["zero"], ui["val_gap_zero_note"]); c.eq(dom, "gap", "figure notes for B1 and B2", g["constr"], [ui["val_gap_zero"]] * 2)
    # counts
    ft = pd.read_csv(RESULTS / "dev_fold_table.csv"); ft = ft[ft.regime == "C_primary"].sort_values("fold"); ss = pd.read_csv(RESULTS / "sealed_summary.csv").set_index("regime")
    want = [[f"{ui['val_counts_fold']} {r.fold}", str(r.domains), str(r.variants)] for r in ft.itertuples()] + [[ui["val_counts_dev"], "56", str(int(ss.loc["development", "variants"]))], [ui["val_counts_sealed"], str(int(ss.loc["C", "domains"])), str(int(ss.loc["C", "variants"]))]]
    c.eq(dom, "counts", "rows", st["counts"]["rows"], want); c.eq(dom, "counts", "head", st["counts"]["head"], [ui["val_counts_fold"], ui["val_th_domains"], ui["val_th_variants"]]); c.eq(dom, "counts", "map not built (text)", ("not built" in st["umap"], st["umap"]), (True, ui["val_umap"]))
    # identity statics
    ni = S.null["id_short"]; c.eq(dom, "identity", "reference text", st["idnull"], tpl(ui["val_id_lim"], rmean=fs(S.real_mean, 3), nmean=fs(ni["mean"], 3))); c.eq(dom, "identity", "short identity note", st["idnote"], ui["val_id_note"])
    c.eq(dom, "identity", "real mean 0.208 and null mean 0.207 (the logged values)", (fs(S.real_mean, 3), fs(ni["mean"], 3)), ("0.208", "0.207"))
    L2, pw2 = 168, 560 - 168 - 16; c.eq(dom, "identity", "no single-pair dashed reference line is drawn (replaced by the shuffled highest identity)", st["nref"], 0)
    from config import NEAREST_NULL_SEED
    c.eq(dom, "identity", "shuffled-highest explanation text (now inside the table toggle)", (st["nullmax"], st["idmoreInToggle"]), (tpl(ui["val_id_more"], draws=10000, seed=NEAREST_NULL_SEED), 1)); c.eq(dom, "identity", "second table caption", st["nullcap"], ui["val_idn_caption"])
    xp = lambda v: x2(Q(L2) + Q(v) / Q(0.5) * Q(pw2)); bars = {(int(b["n"]), b["role"]): b for b in st["bars"]}; want_bars = [(43, "dev_oof", 64), (46, "dev_oof", 78), (56, "sealed_final", 146)]
    c.eq(dom, "identity", "number of shuffled-highest marks", len(st["bars"]), 3); c.eq(dom, "identity", "labels of the marks", st["barlabels"], [tpl(ui["val_id_nullbar"], n=n) for n, _, _ in want_bars])
    S_ = {(n, dfn): (nd, rec) for n, dfn, nd, rec in S.null_rows}
    for n, role, yb in want_bars:
        b = bars.get((n, role)); nm = f"mark n={n} ({role})"
        if b is None: c.eq(dom, "identity", nm + " present", None, "present"); continue
        rec = S_[(n, "id_short")][1]; keys = ("min", "q025", "median", "q975", "max")
        for k, v in zip(keys, b["v"]): c.eq(dom, "identity", f"{nm} {k} value", v, rec[k], tol=1e-12)
        for k, v in zip(keys, b["x"]): c.eq(dom, "identity", f"{nm} {k} x", v, xp(rec[k]))
        c.eq(dom, "identity", nm + " y", b["y"], x2(yb)); dr = b["drawn"]
        c.eq(dom, "identity", nm + " drawn elements", [d_[0] for d_ in dr], ["line", "rect", "line"]); c.eq(dom, "identity", nm + " whisker ends", (dr[0][1], dr[0][2]), (xp(rec["min"]), xp(rec["max"])))
        c.eq(dom, "identity", nm + " box left and width", (dr[1][1], dr[1][2]), (xp(rec["q025"]), x2(Q(rec["q975"]) / Q(0.5) * Q(pw2) - Q(rec["q025"]) / Q(0.5) * Q(pw2)))); c.eq(dom, "identity", nm + " median tick x", (dr[2][1], dr[2][2]), (xp(rec["median"]), xp(rec["median"])))
    t = st["nulltab"]; c.eq(dom, "identity", "second table head", t["head"], [ui[k] for k in ("val_idn_n", "val_idn_def", "val_idn_ndom", "val_idn_mean", "val_idn_min", "val_idn_q025", "val_idn_median", "val_idn_q975", "val_idn_q99", "val_idn_max")]); c.eq(dom, "identity", "second table rows", len(t["rows"]), 6)
    for r, ((n, dfn, nd, rec), row) in enumerate(zip(S.null_rows, t["rows"])):
        want = [str(n), dfn, str(nd)] + [fs(rec[k], 3) for k in ("mean", "min", "q025", "median", "q975", "q99", "max")]
        for j, (x, y) in enumerate(zip(row, want)): c.eq(dom, "identity", f"second table row {r + 1} (n {n}, {dfn}) col {t['head'][j]}", x, y)
    t = st["idtab"]; c.eq(dom, "identity", "table head", t["head"], [ui[k] for k in ("val_id_group", "val_id_def", "val_id_n", "val_id_min", "val_id_q25", "val_id_median", "val_id_q75", "val_id_p999", "val_id_max", "val_id_mean")]); c.eq(dom, "identity", "table rows", len(t["rows"]), 8)
    for r, ((g_, dfn, q), row) in enumerate(zip(S.id_summary, t["rows"])):
        want = [g_, dfn, str(q["n"]), fs(q["min"], 3), fs(q["q25"], 3), fs(q["median"], 3), fs(q["q75"], 3), ui["val_na"] if q["p99"] is None else fs(q["p99"], 3), fs(q["max"], 3), fs(q["mean"], 3)]
        for j, (x, y) in enumerate(zip(row, want)): c.eq(dom, "identity", f"table row {r + 1} ({g_[:22]}, {dfn}) col {t['head'][j]}", x, y)

def cmp_rows(dom, res, c):
    """The validation section is three rows of two figures: Development | Sealed, Leakage gap | Measured against predicted, Nearest-training-domain identity | Domains and variants per fold. Lines of 1 px, black at 48% opacity, between the columns and between the rows."""
    R = res["rows"]; c.eq(dom, "layout", "three rows", [r["sel"] for r in R], ["#val-figs", "#val-row2", "#val-row3"])
    c.eq(dom, "layout", "figures in each row (first heading or first element)", [r["ids"] for r in R], [["val-dev", "val-sealed"], ["val-gaps", "h-val-scatter"], ["h-val-id", "h-val-counts"]])
    for i, r in enumerate(R):
        c.eq(dom, "layout", f"row {i + 1}: two columns side by side at 1440 px (same top, second to the right of the first)", (r["n"], r["tops"][0] == r["tops"][1], r["lefts"][1] > r["rights"][0] - 1), (2, True, True))
        if all(x is not None for x in r["h3tops"]): c.eq(dom, "layout", f"row {i + 1}: the two headings start at the same height", abs(r["h3tops"][0] - r["h3tops"][1]) < 1.01, True)
        c.eq(dom, "layout", f"row {i + 1}: line between the columns, 1px solid black at 48% opacity", (r["ruleColor"], r["ruleW"], r["ruleStyle"]), ("rgba(0, 0, 0, 0.48)", "1px", "solid"))
        c.eq(dom, "layout", f"row {i + 1}: no drawing wider than its column", r["svgOverflow"], 0); c.eq(dom, "layout", f"row {i + 1}: a column wider content scrolls inside its column and never crosses the line", r["ovx"], ["auto", "auto"])
        c.eq(dom, "layout", f"row {i + 1}: line above the row (rows 2 and 3 only)", (r["borderTop"], r["borderTopW"]) if i > 0 else r["borderTopW"], ("rgba(0, 0, 0, 0.48)", "1px") if i > 0 else "0px")

def cmp_domain(dom, res, S, c):
    ui = S.ui; sealed = dom in S.sealed; label = S.idx[dom]["label"]; e = S.id[dom]; L2, pw2 = 168, 376
    cmp_rows(dom, res, c)
    lim = json.loads((VIEWER / "data" / S.idx[dom]["file"]).read_text())["metadata"]["limitations"]; keep = [ui["val_limit_prefix_canary"]]
    c.eq(dom, "limits", "canary status in the Limitations panel equals the domain JSON", [t for k in keep for t in res["limits"] if t.startswith(k)], [next(t for t in lim if t.startswith(k)) for k in keep])
    c.eq(dom, "limits", "it is not repeated in the validation panel", [t for k in keep for t in lim if t.startswith(k) and t in res["valText"]], [])
    # identity strip
    pts = {p["domain"]: p for p in res["id"]["pts"]}; c.eq(dom, "identity", "dots", len(pts), 64)
    for role in ("dev_oof", "sealed_final"):
        rs = sorted([d for d in S.id if S.id[d]["role"] == role], key=lambda d: (S.id[d]["id"], d))
        for i, d in enumerate(rs):
            p = pts.get(d);
            if p is None: c.eq(dom, "identity", f"dot {d} present", None, "present"); continue
            c.eq(dom, "identity", f"dot {d} id_short", p["id"], S.id[d]["id"], tol=1e-12); c.eq(dom, "identity", f"dot {d} role", p["role"], role); c.eq(dom, "identity", f"dot {d} cx", p["cx"], x2(Q(L2) + Q(S.id[d]["id"]) / Q(0.5) * Q(pw2)))
            y0 = 40 if role == "dev_oof" else 122; c.eq(dom, "identity", f"dot {d} cy", p["cy"], x2(y0 + ((i % 5) - 2) * 7)); c.eq(dom, "identity", f"dot {d} highlighted only if selected", p["sel"], d == dom)
    rolet = ui["rank_badge_sealed"] if sealed else ui["val_badge_dev"]
    want = tpl(ui["val_id_sel"], domain=dom, role=rolet, nearest=e["nearest"], id=fs(e["id"], 3), idaln=fs(e["idaln"], 3), tmin=fs(e["tmin"], 3), tmax=fs(e["tmax"], 3), ntrain=e["ntrain"], med=fs(e["med"], 3), aln=fs(e["aln"], 3), nearest_aln=e["aln_dom"]) + (" " + tpl(ui["val_id_ties"], n=e["ties"]) if e["ties"] > 1 else "")
    for m in ("M1", "M2"): c.eq(dom, m, "selected-domain identity sentence", res["models"][m]["idsel"], want)
    nd = S.null_dom[dom]; c.eq(dom, "identity", "null n equals the number of training domains", nd["n"], e["ntrain"])
    c.eq(dom, "identity", "selected-domain shuffled-highest sentence", res["id"]["selnull"], tpl(ui["val_id_sel_null"], n=nd["n"], count=nd["count"], draws=10000, pct=pc(nd["count"]), med=fs(nd["med"], 3), idaln=fs(e["aln"], 3), countaln=nd["countaln"], pctaln=pc(nd["countaln"]), medaln=fs(nd["medaln"], 3)))
    # scatter
    for m in ("M1", "M2"):
        v = res["models"][m]; k = m.lower(); t = S.E[dom][k]; view = m
        pd_ = (S.fe[(S.fe.model == m) & (S.fe.domain == dom) & (S.fe.regime == "C") & (S.fe.subset == "all")] if sealed else S.pd_model[m][(S.pd_model[m].domain == dom) & (S.pd_model[m].regime == "C_primary") & (S.pd_model[m].subset == "all")]); assert len(pd_) == 1; pd_ = pd_.iloc[0]
        c.eq(dom, view, "point count equals saved n and the shown variants", (int(v["n"]), len(v["pts"])), (int(pd_.n), len(t)))
        mn = min(t.meas.min(), t.pred.min()); mx = max(t.meas.max(), t.pred.max()); lo = math.floor(mn * 2) / 2; hi = math.ceil(mx * 2) / 2; c.eq(dom, view, "axis lo", v["lo"], lo, tol=1e-12); c.eq(dom, view, "axis hi", v["hi"], hi, tol=1e-12)
        c.eq(dom, view, "caption", v["cap"].replace(label, "", 1), " " + tpl(ui["val_scatter_caption"], domain=dom, model=m, n=len(t), rho=fx(pd_.rho, 3), recall=fx(pd_.recall, 3))); c.eq(dom, view, "badge dashed iff sealed", v["badgeSealed"], sealed)
        c.eq(dom, view, "caption starts with the badge label", v["cap"].startswith(label), True)
        want = {r.mutant: r for r in t.itertuples()}; got = {p[0]: p for p in v["pts"]}; c.eq(dom, view, "points are exactly the shown variants", sorted(got), sorted(want))
        for mu, r in want.items():
            p = got.get(mu)
            if p is None: continue
            c.eq(dom, view, f"{mu} measured", p[1], r.meas, tol=1e-12); c.eq(dom, view, f"{mu} predicted", p[2], r.pred, tol=1e-12); c.eq(dom, view, f"{mu} flag", p[3], "1" if r.flagged else "0")
            c.eq(dom, view, f"{mu} cx", p[4], x2(Q(50) + (Q(r.meas) - Q(lo)) / (Q(hi) - Q(lo)) * Q(320))); c.eq(dom, view, f"{mu} cy", p[5], x2(Q(10) + Q(320) - (Q(r.pred) - Q(lo)) / (Q(hi) - Q(lo)) * Q(320))); c.eq(dom, view, f"{mu} sealed colour", p[6], 1 if sealed else 0)

# ---------------------------------------------------------------- run
def run(doms, static, damage, chrome):
    tmp = tempfile.mkdtemp(); vd = pathlib.Path(tmp, "viewer"); vd.mkdir()
    for p in VIEWER.iterdir():
        if p.name != "lib": os.symlink(p, vd / p.name)
    (vd / "lib").mkdir(); (vd / "lib" / "3Dmol-min.js").write_text("")
    return serve_and_run(HARNESS.replace("__DOMS__", json.dumps(doms)).replace("__STATIC__", json.dumps(static)).replace("__DAMAGE__", json.dumps(damage)), tmp, chrome, 3000, 2400000)["domains"]

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--self-test", action="store_true"); ap.add_argument("--domains"); ap.add_argument("--chrome", default=CHROME); ap.add_argument("--chunk", type=int, default=8); a = ap.parse_args(); lines = []
    def say(*x): s = " ".join(str(i) for i in x); print(s, flush=True); lines.append(s)
    idx = json.loads((VIEWER / "data" / "index.json").read_text())["domains"]; allp = {e["id"]: int(e["length"]) for e in idx}
    doms = ["RCRO_LAMBD"] if a.self_test else (a.domains.split(",") if a.domains else sorted(allp)); full = not a.self_test and not a.domains
    S = Src(doms); say(f"viewer validation test: {len(doms)} domain page(s); Chrome headless, 3D library disabled for this test")
    say(f"recomputation of the saved summary numbers from the per-domain files: {S.recomp[1]} of {S.recomp[0]} equal (|difference| < 1e-9; rho mean, sd, recall mean, sd for 15 dev cells and 6 sealed cells, and the 5 leakage gaps)" + "".join(f"\n  DIFFERENT {b}" for b in S.recomp[2][:10]))
    chunks = [doms[i:i + a.chunk] for i in range(0, len(doms), a.chunk)]; static = [ch[0] for ch in chunks]; damage = []
    if a.self_test:
        damage = [dict(dom="RCRO_LAMBD", view="static-fold", kind="table", sel="#val-dev table.vtab", row=0, cell=2, text="0.9999"), dict(dom="RCRO_LAMBD", view="model-M1", kind="attr", sel="#val-scatter-svg circle.dot", idx=5, attr="data-p", value="9.99"),
                  dict(dom="RCRO_LAMBD", view="model-M2", kind="text", sel="#val-id-sel", find="id_short 0.", text="id_short 0.9"),
                  dict(dom="RCRO_LAMBD", view="static-fold", kind="attr", sel="#val-id-svg g.nb", idx=1, attr="data-q975", value="0.99"), dict(dom="RCRO_LAMBD", view="static-fold", kind="text", sel="#val-id-sel-null", find="Of the 10000", text="Of the 99999"),
                  dict(dom="RCRO_LAMBD", view="static-fold", kind="text", sel="#val-sealed-text", find="Scored once", text="Scored twice")]
        say("self-test: RCRO_LAMBD: the M1 regime-A mean rho in the dev table -> 0.9999; the predicted value of the 6th scatter point (M1) -> 9.99; the id_short in the identity sentence (M2) -> 0.9xx; the 97.5th percentile of the shuffled highest identity of the second mark (n = 46) -> 0.99; the number of draws in the selected-domain shuffled-highest sentence -> 99999; the word once in the new sealed paragraph -> twice")
    res = {}
    for ch in chunks: say(f"  running {len(ch)} domains in the browser: {ch[0]} ... {ch[-1]}"); res.update(run({d: allp[d] for d in ch}, static, damage, a.chrome))
    c = Cmp(); rows = []
    say(f"\n{'domain':<14}{'role':<8}{'items':>8}{'matched':>9}{'mismatches':>12}")
    for d in doms:
        c0 = (c.n, c.ok, len(c.bad))
        if res[d]["static"] is not None: cmp_static(d, res[d]["static"], S, c)
        cmp_domain(d, res[d], S, c); n_, k_, b_ = c.n - c0[0], c.ok - c0[1], len(c.bad) - c0[2]
        rows.append(dict(domain=d, role="sealed" if d in S.sealed else "dev", items=n_, matched=k_, mismatches=b_, static_read=res[d]["static"] is not None)); say(f"{d:<14}{rows[-1]['role']:<8}{n_:>8}{k_:>9}{b_:>12}" + ("   (domain-independent parts also read here)" if res[d]["static"] is not None else ""))
    say(f"\ntotal: {len(doms)} domains, {c.n} numbers and texts compared with the source files, {c.ok} matched, {len(c.bad)} mismatching; domain-independent parts read in {len(static)} pages; scatter points compared: {sum(len(res[d]['models'][m]['pts']) for d in doms for m in ('M1', 'M2'))} (both models)")
    for b in c.bad[:40]: say(f"  MISMATCH {b[0]} [{b[1]}] {b[2]}: page {b[3]!r} vs source {b[4]!r}")
    fail = bool(c.bad) or S.recomp[1] != S.recomp[0]
    if a.self_test:
        kinds = sorted((b[1], "table number" if b[2].startswith("dev table row 1 M1 A col mean rho") else "scatter predicted value" if b[2].endswith(" predicted") else "identity sentence" if b[2] == "selected-domain identity sentence" else "shuffled-highest mark" if b[2] == "mark n=46 (dev_oof) q975 value" else "shuffled-highest sentence" if b[2] == "selected-domain shuffled-highest sentence" else "sealed paragraph" if b[2] == "sealed paragraph (counts and the rest)" else "sealed paragraph key phrases" if b[2].startswith("sealed paragraph says") else "OTHER: " + b[2]) for b in c.bad)
        want = sorted([("static-fold", "table number"), ("M1", "scatter predicted value"), ("M2", "identity sentence"), ("identity", "shuffled-highest mark"), ("identity", "shuffled-highest sentence"), ("static-fold", "sealed paragraph"), ("static-fold", "sealed paragraph key phrases")]); ok = kinds == want and S.recomp[1] == S.recomp[0]
        say(f"self-test: {len(c.bad)} mismatch(es) reported: {kinds}; expected exactly {want} -> {'PASS' if ok else 'FAIL'}"); raise SystemExit(0 if ok else 1)
    if full: pd.DataFrame(rows).to_csv(RESULTS / "test_viewer_validation.csv", index=False); say("wrote results/test_viewer_validation.csv")
    say("RESULT: " + ("EVERY NUMBER IN THE VALIDATION PANEL MATCHES THE SOURCE FILES" if not fail else f"{len(c.bad)} MISMATCH(ES) OR A RECOMPUTATION DIFFERENCE"))
    if full: (RESULTS / "logs").mkdir(exist_ok=True); (RESULTS / "logs" / "test_viewer_validation.txt").write_text("\n".join(lines) + "\n")
    raise SystemExit(1 if fail else 0)

if __name__ == "__main__":
    main()
