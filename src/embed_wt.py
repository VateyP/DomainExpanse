"""Day 6: ESM-2 wild-type features, one forward pass per wild-type domain (64 passes), cached by domain ID. Plan section 6i. Reads no score and not the sealed file.

What:    uses the ESM-2 35M model (Lin et al. 2023) stored in data/raw/models/esm2_t12_35M_UR50D/; with --hub-id <organisation>/<model name> it downloads (once, only the files needed, safetensors weights; public model page) the model at the revision resolved on the hub, records model
         name, revision, licence, file hashes, library versions and device in results/esm2_model_record.csv, then runs the model on the unmasked wild-type construct sequence of each of the 64
         domains (target_seq of the ProteinGym reference file, cross-checked against position_maps.csv). Per domain it caches, with start and end tokens dropped:
           logp  (L x 20) log-softmax of the output over the model's full vocabulary, restricted to the 20 standard amino acids (columns in the order of AA_ORDER)
           emb   (L x 480) final-layer hidden state (after the model's final layer norm)
         Device is explicit (--device cpu|mps, default cpu); PYTORCH_ENABLE_MPS_FALLBACK must not be set; there is no silent CPU fallback. Fails loudly if a domain is missing from the cache,
         a cached length differs from the construct length, or the wild-type token at a position differs from the sequence. Inference only (no_grad, eval mode).
Inputs:  data/raw/DMS_substitutions.csv (DMS_filename, target_seq, seq_len), data/processed/position_maps.csv (target_pos, target_aa); the model files on the public hub
Outputs: data/raw/models/esm2_t12_35M_UR50D/ (raw, not for git), data/processed/esm2_cache/<DMS_filename>.npz, results/esm2_model_record.csv, results/logs/embed_wt.txt
Run:     /opt/anaconda3/envs/domainexpanse/bin/python -I src/embed_wt.py [--device cpu] [--force]
"""
import argparse, hashlib, os, sys, time, pathlib, datetime
import numpy as np, pandas as pd
sys.path.insert(0, pathlib.Path(__file__).parent.as_posix())
from config import *

AA_ORDER = "ACDEFGHIKLMNPQRSTVWY"
FILES = ["config.json", "model.safetensors", "special_tokens_map.json", "tokenizer_config.json", "vocab.txt"]          # no pickle (.bin) and no TensorFlow weights
MODEL_DIR = RAW / "models" / "esm2_t12_35M_UR50D"; CACHE = PROCESSED / "esm2_cache"


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


def fetch(force=False, hub_id=None):
    """Without hub_id: use the files already in MODEL_DIR and return the revision and licence of the saved record. With hub_id: download only FILES at the revision the hub reports; return (revision, licence)."""
    if hub_id is None:
        assert all((MODEL_DIR / f).exists() for f in FILES), "model files not found in data/raw/models/esm2_t12_35M_UR50D; pass --hub-id <organisation>/<model name> to download them"
        rec = pd.read_csv(RESULTS / "esm2_model_record.csv").set_index("field").value if (RESULTS / "esm2_model_record.csv").exists() else {}
        return rec.get("revision", "not recorded"), rec.get("licence", "not recorded")
    from huggingface_hub import HfApi, snapshot_download
    info = HfApi().model_info(hub_id); rev = info.sha; lic = info.card_data.license if info.card_data else None
    names = {s.rfilename for s in info.siblings}; missing = [f for f in FILES if f not in names]; assert not missing, f"files absent on the model page: {missing}"
    if force or not all((MODEL_DIR / f).exists() for f in FILES):
        snapshot_download(hub_id, revision=rev, local_dir=MODEL_DIR, allow_patterns=FILES)
    assert all((MODEL_DIR / f).exists() for f in FILES), "a model file is missing after the download"
    return rev, lic


def get_device(name):
    import torch
    assert os.environ.get("PYTORCH_ENABLE_MPS_FALLBACK", "0") != "1", "PYTORCH_ENABLE_MPS_FALLBACK is set: a silent CPU fallback is not allowed"
    if name == "mps": assert torch.backends.mps.is_available(), "mps was requested but is not available"
    return torch.device(name)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--device", choices=["cpu", "mps"], default="cpu"); ap.add_argument("--force", action="store_true"); ap.add_argument("--hub-id", default=None, help="<organisation>/<model name> on the model hub; needed only to download the model"); a = ap.parse_args()
    import torch, transformers
    from transformers import AutoTokenizer, EsmForMaskedLM
    t0 = time.time(); rev, lic = fetch(a.force, a.hub_id); dev = get_device(a.device); print(f"model {ESM_MODEL}; revision {rev}; licence {lic}; device {dev}; torch {torch.__version__}; transformers {transformers.__version__}", flush=True)
    ref = pd.read_csv(RAW / "DMS_substitutions.csv", usecols=["DMS_filename", "target_seq", "seq_len"]); ref = ref[ref.DMS_filename.str.contains(ASSAY_TAG)].reset_index(drop=True)
    pm = pd.read_csv(PROCESSED / "position_maps.csv", usecols=["DMS_filename", "target_pos", "target_aa"])
    assert len(ref) == 64 and ref.DMS_filename.is_unique, f"expected 64 domains, found {len(ref)}"
    tok = AutoTokenizer.from_pretrained(MODEL_DIR, local_files_only=True); model = EsmForMaskedLM.from_pretrained(MODEL_DIR, local_files_only=True, use_safetensors=True).eval().to(dev)
    ids = [tok.convert_tokens_to_ids(c) for c in AA_ORDER]; assert tok.unk_token_id not in ids and len(set(ids)) == 20
    CACHE.mkdir(parents=True, exist_ok=True); done = reused = 0
    for r in ref.itertuples():
        fn = CACHE / f"{r.DMS_filename}.npz"; seq = r.target_seq
        g = pm[pm.DMS_filename == r.DMS_filename].sort_values("target_pos"); assert "".join(g.target_aa) == seq and len(seq) == r.seq_len, f"{r.DMS_filename}: sequence differs from position_maps or seq_len"
        if fn.exists() and not a.force: reused += 1; continue
        enc = tok(seq, return_tensors="pt"); assert enc["input_ids"].shape[1] == len(seq) + 2, "start/end tokens not as expected"
        with torch.no_grad(): out = model(**{k: v.to(dev) for k, v in enc.items()}, output_hidden_states=True)
        logp = torch.log_softmax(out.logits[0, 1:-1].float(), dim=-1).cpu().numpy()[:, ids]; emb = out.hidden_states[-1][0, 1:-1].float().cpu().numpy()
        assert logp.shape == (len(seq), 20) and emb.shape == (len(seq), model.config.hidden_size) and np.isfinite(logp).all() and np.isfinite(emb).all()
        tokid = enc["input_ids"][0, 1:-1].cpu().numpy(); assert (tokid == np.array([tok.convert_tokens_to_ids(c) for c in seq])).all()
        np.savez(fn, logp=logp.astype(np.float32), emb=emb.astype(np.float32), seq=np.array(seq), aa_order=np.array(AA_ORDER)); done += 1
        print(f"{r.DMS_filename:55s} L {len(seq):3d}  wt log-prob mean {np.mean([logp[i, AA_ORDER.index(c)] for i, c in enumerate(seq)]):+.3f}", flush=True)
    missing = [f for f in ref.DMS_filename if not (CACHE / f"{f}.npz").exists()]; assert not missing, f"MISSING from the cache: {missing}"
    for r in ref.itertuples():
        z = np.load(CACHE / f"{r.DMS_filename}.npz", allow_pickle=False); assert str(z["seq"]) == r.target_seq and z["logp"].shape[0] == r.seq_len == z["emb"].shape[0], f"{r.DMS_filename}: cached shapes differ"
    rec = dict(model=ESM_MODEL, revision=rev, licence=lic, source="public model page on the Hugging Face hub", hidden_size=int(model.config.hidden_size), layers=int(model.config.num_hidden_layers),
               parameters=int(sum(p.numel() for p in model.parameters())), device=str(dev), torch=torch.__version__, transformers=transformers.__version__, domains=len(ref), passes_run_now=done, passes_reused=reused,
               date=datetime.date.today().isoformat(), **{f"sha256_{f}": sha256(MODEL_DIR / f) for f in FILES})
    pd.DataFrame([rec]).T.rename(columns={0: "value"}).rename_axis("field").reset_index().to_csv(RESULTS / "esm2_model_record.csv", index=False)
    print(f"\n64 domains cached ({done} run now, {reused} reused) in {time.time() - t0:,.0f}s; record: results/esm2_model_record.csv")


if __name__ == "__main__":
    out = []
    class Tee:
        def write(s, x): sys.__stdout__.write(x); out.append(x)
        def flush(s): sys.__stdout__.flush()
    sys.stdout = Tee()
    try: main()
    finally: sys.stdout = sys.__stdout__; (RESULTS / "logs" / "embed_wt.txt").write_text("".join(out))
