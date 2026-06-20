#!/usr/bin/env python3
import argparse, json
from pathlib import Path
import pandas as pd
p=argparse.ArgumentParser(); p.add_argument('--input'); p.add_argument('--manifest'); p.add_argument('--output'); a=p.parse_args()
rows=[]
for js in Path(a.input).glob('*_scores_rank_*.json'):
    try: data=json.loads(js.read_text())
    except Exception: continue
    plddt=data.get('plddt') or data.get('plddts') or []
    rows.append({'model_file': js.name, 'mean_plddt': sum(plddt)/len(plddt) if plddt else None, 'n_residues': len(plddt)})
out=pd.DataFrame(rows)
Path(a.output).parent.mkdir(parents=True, exist_ok=True)
out.to_csv(a.output, sep='\t', index=False)
