#!/usr/bin/env python3
"""DEEPrior TF2 Inference — manual h5py weight transfer version.
Apple Silicon compatible. No TF1 dependency.
"""
import os, sys, pickle, hashlib, json, time
os.environ["TF_CPP_MIN_LOG_LEVEL"] = "2"

from pathlib import Path
from urllib.request import urlopen, Request
from urllib.error import HTTPError
import h5py
import numpy as np
import pandas as pd

import tensorflow as tf
from tensorflow.keras.models import Sequential
from tensorflow.keras.layers import (Embedding, Conv1D, MaxPooling1D, 
                                      Dropout, Bidirectional, LSTM, Dense)
from tensorflow.keras.preprocessing.sequence import pad_sequences

# ── Paths ──────────────────────────────────────────────────────
ROOT = Path(__file__).resolve().parents[1]
DEEPPRIOR_DIR = ROOT / "tmp" / "DEEPrior" / "DEEPrior"
MODEL_PATH = DEEPPRIOR_DIR / "resources" / "HN32_OPTrmsprop_DR2_03_CPU_model.hdf5"
TOKENIZER_PATH = DEEPPRIOR_DIR / "resources" / "tokenizer.pickle"
INPUT_PATH = ROOT / "workflow/external_benchmark/deepprior_general_input.tsv"
FUSION_IDS_PATH = ROOT / "workflow/external_benchmark/deepprior_general_input_with_fusion_ids.tsv"
OUTPUT_PATH = ROOT / "results/tables/deepprior_real_scores.csv"
RANKED_PATH = ROOT / "results/tables/cfos_ranked.tsv"
CACHE_DIR = ROOT / "tmp/deepprior_cache"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

# ── Constants ──────────────────────────────────────────────────
NUM_AA, MAX_PROT_SEQ, MIN_PROT_SEQ = 20, 4000, 5
ENSEMBL_REST = "https://rest.ensembl.org"

# ── Ensembl cache ──────────────────────────────────────────────
def _cache_key(url): 
    return hashlib.md5(url.encode()).hexdigest() + ".json"

def ensembl_get(endpoint, params=None):
    url = f"{ENSEMBL_REST}{endpoint}"
    if params: 
        url += "?" + "&".join(f"{k}={v}" for k, v in params.items())
    cf = CACHE_DIR / _cache_key(url)
    if cf.exists():
        return json.loads(cf.read_text())
    req = Request(url, headers={"Content-Type": "application/json"})
    for attempt in range(3):
        try:
            with urlopen(req, timeout=30) as r:
                data = json.loads(r.read().decode())
            cf.write_text(json.dumps(data))
            return data
        except HTTPError as e:
            if e.code == 429: 
                time.sleep(2 ** attempt)
                continue
            raise
        except Exception:
            if attempt < 2: 
                time.sleep(2)
                continue
            raise
    return {}

# ── Model ──────────────────────────────────────────────────────
def build_model():
    model = Sequential(name="DEEPrior")
    model.add(Embedding(21, 16, input_length=4000))
    model.add(Conv1D(128, 5, padding="valid", activation="relu", strides=1))
    model.add(MaxPooling1D(pool_size=3))
    model.add(Dropout(0.3))
    model.add(Bidirectional(LSTM(32, return_sequences=False)))
    model.add(Dropout(0.3))
    model.add(Dense(1, activation="sigmoid"))
    # Build to initialize weights before set_weights
    model.build((None, 4000))
    return model

def load_weights_manually(model, h5_path):
    """Manually read Keras2 h5 weights and set on Keras3 model."""
    with h5py.File(h5_path, "r") as f:
        mw = f["model_weights"]

        def read_tensor(grp, name):
            d = grp[name]
            return d[()] if hasattr(d, "shape") else None

        weights = []

        # embedding_3: (21, 16)
        w = read_tensor(mw["embedding_3"]["embedding_3"], "embeddings:0")
        weights.append(np.array(w))

        # conv1d_3: kernel (5,16,128), bias (128,)
        g = mw["conv1d_3"]["conv1d_3"]
        weights.append(np.array(g["kernel:0"][()]))
        weights.append(np.array(g["bias:0"][()]))

        # max_pooling1d_3: skip
        # dropout_5: skip

        # bidirectional_3 (forward + backward LSTM)
        g = mw["bidirectional_3"]["bidirectional_3"]
        # Forward LSTM
        fwd = g["forward_lstm_3"]
        weights.append(np.array(fwd["kernel:0"][()]))       # (128, 128)
        weights.append(np.array(fwd["recurrent_kernel:0"][()]))  # (32, 128)
        weights.append(np.array(fwd["bias:0"][()]))            # (128,)
        # Backward LSTM
        bwd = g["backward_lstm_3"]
        weights.append(np.array(bwd["kernel:0"][()]))       # (128, 128)
        weights.append(np.array(bwd["recurrent_kernel:0"][()]))  # (32, 128)
        weights.append(np.array(bwd["bias:0"][()]))            # (128,)

        # dropout_6: skip

        # dense_3: kernel (64,1), bias (1,)
        g = mw["dense_3"]["dense_3"]
        weights.append(np.array(g["kernel:0"][()]))
        weights.append(np.array(g["bias:0"][()]))

    model.set_weights(weights)
    return model

# ── Fusion protein construction ────────────────────────────────
CODON_TABLE = {
    'ATA':'I','ATC':'I','ATT':'I','ATG':'M','ACA':'T','ACC':'T','ACG':'T','ACT':'T',
    'AAC':'N','AAT':'N','AAA':'K','AAG':'K','AGC':'S','AGT':'S','AGA':'R','AGG':'R',
    'CTA':'L','CTC':'L','CTG':'L','CTT':'L','TTA':'L','TTG':'L','CCA':'P','CCC':'P',
    'CCG':'P','CCT':'P','CAC':'H','CAT':'H','CAA':'Q','CAG':'Q','CGA':'R','CGC':'R',
    'CGG':'R','CGT':'R','GTA':'V','GTC':'V','GTG':'V','GTT':'V','GCA':'A','GCC':'A',
    'GCG':'A','GCT':'A','GAC':'D','GAT':'D','GAA':'E','GAG':'E','GGA':'G','GGC':'G',
    'GGG':'G','GGT':'G','TCA':'S','TCC':'S','TCG':'S','TCT':'S','TTC':'F','TTT':'F',
    'TAC':'Y','TAT':'Y','TGC':'C','TGT':'C','TGA':'*','TAA':'*','TAG':'*','TGG':'W',
}

def translate(dna_seq):
    aa = ""
    for i in range(0, len(dna_seq) - 2, 3):
        aa += CODON_TABLE.get(dna_seq[i:i+3].upper().replace('U','T'), 'X')
    return aa

def build_fusion(chr5p, coord5p, chr3p, coord3p):
    result = {"proteins": [], "fusion_pair": "", "status": "ok"}
    g5 = ensembl_get(f"/overlap/region/human/{chr5p}:{coord5p-1}-{coord5p+1}", {"feature": "gene"})
    g3 = ensembl_get(f"/overlap/region/human/{chr3p}:{coord3p-1}-{coord3p+1}", {"feature": "gene"})
    if not isinstance(g5, list) or not isinstance(g3, list) or not g5 or not g3:
        result["status"] = "no_gene"; return result
    g5, g3 = g5[0], g3[0]
    result["fusion_pair"] = f"{g5.get('external_name', g5['id'])}--{g3.get('external_name', g3['id'])}"

    t5_raw = ensembl_get(f"/lookup/id/{g5['id']}", {"expand": "1"})
    t3_raw = ensembl_get(f"/lookup/id/{g3['id']}", {"expand": "1"})
    if not isinstance(t5_raw, dict) or not isinstance(t3_raw, dict):
        result["status"] = "no_transcript"; return result

    t5_list = t5_raw.get("Transcript", [])
    t3_list = t3_raw.get("Transcript", [])
    if isinstance(t5_list, dict): t5_list = [t5_list]
    if isinstance(t3_list, dict): t3_list = [t3_list]
    t5_list = [t for t in t5_list if t.get("biotype") == "protein_coding"][:3]
    t3_list = [t for t in t3_list if t.get("biotype") == "protein_coding"][:3]
    if not t5_list or not t3_list:
        result["status"] = "no_transcript"; return result

    for t5 in t5_list:
        for t3 in t3_list:
            try:
                seq5 = ensembl_get(f"/sequence/id/{t5['id']}", {"type": "cdna"})
                seq3 = ensembl_get(f"/sequence/id/{t3['id']}", {"type": "cdna"})
                if not isinstance(seq5, dict) or not isinstance(seq3, dict): continue
                s5, s3 = seq5.get("seq", ""), seq3.get("seq", "")
                if not s5 or not s3: continue

                t5s, t5e, t3s, t3e = t5.get("start", 0), t5.get("end", 0), t3.get("start", 0), t3.get("end", 0)
                if t5e <= t5s or t3e <= t3s: continue

                strand5 = t5.get("strand", 1)
                strand3 = t3.get("strand", 1)
                frac5 = max(0, min(1, (coord5p - t5s) / (t5e - t5s))) if strand5 == 1 else max(0, min(1, (t5e - coord5p) / (t5e - t5s)))
                frac3 = max(0, min(1, (coord3p - t3s) / (t3e - t3s))) if strand3 == 1 else max(0, min(1, (t3e - coord3p) / (t3e - t3s)))
                cut5, cut3 = int(len(s5) * frac5), int(len(s3) * frac3)
                fusion_seq = s5[:cut5] + s3[cut3:]
                if len(fusion_seq) < 3: continue

                clean = fusion_seq[:-(len(fusion_seq) % 3)] if len(fusion_seq) % 3 else fusion_seq
                if len(clean) < 3: continue
                aa = translate(clean)
                prot = aa.split("*")[0]
                if prot and MIN_PROT_SEQ < len(prot) <= MAX_PROT_SEQ and prot not in result["proteins"]:
                    result["proteins"].append(prot)
            except Exception:
                continue

    if not result["proteins"]:
        result["status"] = "no_protein"
    return result

# ── Main ───────────────────────────────────────────────────────
def main():
    print("=" * 60)
    print("DEEPrior TF2 Inference (h5py weight transfer)")
    print("=" * 60)

    # 1. Build model & load weights
    print("\n[1/3] Building model & loading weights...")
    model = build_model()
    model = load_weights_manually(model, str(MODEL_PATH))
    print("  Model ready.")

    # Test
    x_test = np.zeros((1, 4000))
    p = model.predict(x_test, verbose=0)
    print(f"  Test prediction (all zeros): {float(p[0][0]):.4f}")

    # 2. Load tokenizer
    with open(TOKENIZER_PATH, "rb") as f:
        tokenizer = pickle.load(f)
    print(f"  Tokenizer: {len(tokenizer.word_index)} tokens")

    # 3. Load input
    print("\n[2/3] Loading fusions...")
    if FUSION_IDS_PATH.exists():
        df = pd.read_csv(FUSION_IDS_PATH, sep="\t")
    else:
        df = pd.read_csv(INPUT_PATH, sep="\t")
    print(f"  {len(df)} fusions loaded")

    # Normalize columns
    rename = {}
    for c in df.columns:
        cl = c.lower()
        if c == "fusion": pass
        elif "chr5" in cl: rename[c] = "chr5p"
        elif "coord5" in cl: rename[c] = "coord5p"
        elif "chr3" in cl: rename[c] = "chr3p"
        elif "coord3" in cl: rename[c] = "coord3p"
    df = df.rename(columns=rename)

    # 4. Run inference
    print("\n[3/3] Running DEEPrior inference...")
    results = []
    stats = {"ok": 0, "no_gene": 0, "no_transcript": 0, "no_protein": 0, "error": 0}

    for i, row in df.iterrows():
        try:
            chr5p = str(row.get("chr5p", "")).strip()
            coord5p = int(float(row.get("coord5p", 0)))
            chr3p = str(row.get("chr3p", "")).strip()
            coord3p = int(float(row.get("coord3p", 0)))
            fid = str(row.get("fusion", f"fusion_{i}"))

            if not chr5p.startswith("chr"): chr5p = f"chr{chr5p}"
            if not chr3p.startswith("chr"): chr3p = f"chr{chr3p}"

            if coord5p == 0 or coord3p == 0:
                results.append({"fusion": fid, "DEEPrior_score": np.nan, "status": "invalid_coords"})
                stats["error"] += 1
                continue

            fb = build_fusion(chr5p, coord5p, chr3p, coord3p)

            if fb["status"] != "ok":
                results.append({"fusion": fid, "DEEPrior_score": np.nan, 
                               "status": fb["status"], "fusion_pair": fb.get("fusion_pair", "")})
                stats[fb["status"]] = stats.get(fb["status"], 0) + 1
                continue

            proteins = fb["proteins"]
            valid = [p for p in proteins if MIN_PROT_SEQ < len(p) <= MAX_PROT_SEQ]
            if not valid:
                results.append({"fusion": fid, "DEEPrior_score": np.nan, "status": "no_valid_protein"})
                stats["no_protein"] += 1
                continue

            seqs = tokenizer.texts_to_sequences(valid)
            x = pad_sequences(seqs, maxlen=MAX_PROT_SEQ, padding="post")
            preds = model.predict(x, verbose=0)
            max_score = float(np.max(preds))

            results.append({"fusion": fid, "DEEPrior_score": max_score, 
                           "status": "ok", "fusion_pair": fb["fusion_pair"],
                           "n_proteins": len(valid)})
            stats["ok"] += 1

        except Exception as e:
            results.append({"fusion": str(row.get("fusion", f"fusion_{i}")),
                          "DEEPrior_score": np.nan, "status": f"error: {str(e)[:80]}"})
            stats["error"] += 1

        if (i + 1) % 20 == 0 or i == 0:
            print(f"  [{i+1}/{len(df)}] ok={stats['ok']} ng={stats.get('no_gene',0)} "
                  f"nt={stats.get('no_transcript',0)} np={stats.get('no_protein',0)} err={stats['error']}")

    # 5. Save
    result_df = pd.DataFrame(results)
    result_df.to_csv(OUTPUT_PATH, index=False)

    n_scored = (result_df["DEEPrior_score"].notna()).sum()
    print(f"\n{'=' * 60}")
    print(f"DEEPrior inference COMPLETE")
    print(f"  Total: {len(df)} | Scored: {n_scored} | Mean score: {result_df['DEEPrior_score'].mean():.4f}")
    print(f"  Stats: {stats}")
    print(f"  Output: {OUTPUT_PATH}")

    # Benchmark
    if RANKED_PATH.exists() and n_scored > 10:
        print("\n[Benchmark] DEEPrior vs CFOS-NSCLC...")
        cfos = pd.read_csv(RANKED_PATH, sep="\t")
        result_df["fusion_str"] = result_df["fusion"].astype(str)
        cfos["fusion_str"] = cfos["fusion"].astype(str)
        merged = result_df.merge(cfos, left_on="fusion_str", right_on="fusion_str", how="inner")
        valid = merged.dropna(subset=["DEEPrior_score"])
        if len(valid) > 10:
            from scipy.stats import spearmanr
            rho, p = spearmanr(valid["DEEPrior_score"], valid["cfos_final"])
            print(f"  ρ(DEEPrior, CFOS-final) = {rho:.4f} (p={p:.2e})")
            if "patient_exact_pair" in merged.columns:
                from sklearn.metrics import roc_auc_score
                v2 = merged.dropna(subset=["DEEPrior_score", "patient_exact_pair"])
                if v2["patient_exact_pair"].nunique() > 1:
                    auc = roc_auc_score(v2["patient_exact_pair"], v2["DEEPrior_score"])
                    print(f"  AUC (patient exact-pair) = {auc:.4f}")

    return result_df

if __name__ == "__main__":
    main()
