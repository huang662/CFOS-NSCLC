#!/usr/bin/env python3
from __future__ import annotations
import argparse
from pathlib import Path
import joblib
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import StratifiedKFold, cross_val_score


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--features", default="results/tables/cfos_features.tsv")
    ap.add_argument("--out_model", default="results/models/cfos_rf.joblib")
    ap.add_argument("--out_rank", default="results/tables/cfos_ranked.tsv")
    args = ap.parse_args()

    root = Path(__file__).resolve().parents[1]
    df = pd.read_csv(root / args.features, sep="\t")

    feats = ["A_structure", "B_expression", "C_tumor_specificity", "D_functional", "E_knowledge", "cfos_rule_score"]
    for c in feats:
        if c not in df.columns:
            df[c] = 0.0

    if df.empty:
        out_rank = root / args.out_rank
        out_rank.parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(out_rank, sep="\t", index=False)
        print(f"No rows in feature table. Wrote empty ranking: {out_rank}")
        return

    # weak labels: known evidence as positives, others unlabeled (PU approximation)
    y = ((df.get("civic_evidence_count", 0) > 0) | (df.get("tumor_recurrence", 0) >= 2)).astype(int)
    X = df[feats].fillna(0)

    clf = RandomForestClassifier(n_estimators=500, random_state=7, class_weight="balanced_subsample")
    if len(df) >= 20 and y.nunique() > 1:
        cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=7)
        auc = cross_val_score(clf, X, y, cv=cv, scoring="roc_auc").mean()
        print(f"CV ROC-AUC: {auc:.4f}")

    clf.fit(X, y)
    prob = clf.predict_proba(X)[:, 1] if y.nunique() > 1 else np.zeros(len(df))

    df["cfos_ml_score"] = prob
    df["cfos_final"] = 0.4 * df["cfos_rule_score"].fillna(0) + 0.6 * df["cfos_ml_score"]
    df = df.sort_values("cfos_final", ascending=False)

    out_model = root / args.out_model
    out_model.parent.mkdir(parents=True, exist_ok=True)
    joblib.dump(clf, out_model)

    out_rank = root / args.out_rank
    out_rank.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_rank, sep="\t", index=False)

    print(f"Saved model: {out_model}")
    print(f"Saved ranking: {out_rank}")


if __name__ == "__main__":
    main()
