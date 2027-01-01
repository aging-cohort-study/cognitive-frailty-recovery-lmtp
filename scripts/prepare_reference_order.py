"""Recover the benchmark row order. The baseline file has one row per person."""
from pathlib import Path
import pandas as pd
import argparse
parser=argparse.ArgumentParser()
parser.add_argument('--write',action='store_true')
args=parser.parse_args()
base=Path(__file__).resolve().parents[1]/'data_clean'
x=pd.read_csv(base/'ALL5_impaired_baseline_upload.csv')
dest=base/'ALL5_impaired_baseline_ordered_upload.csv'
front=[5996,1907,1879,5112,2]
order=front+[i for i in range(len(x)) if i not in front]
y=x.iloc[order]
if list(y.dual_regime_t1[:4])!=['0_Neither','1_Social_only','2_Digital_only','3_Both_engaged'] or not x.person_uid.is_unique:
    raise ValueError("Unexpected input row order. Inspect the baseline input.")
data=y.to_csv(index=False,lineterminator="\n",float_format="%g").encode("utf8")
if args.write:
    dest.write_bytes(data)
elif dest.read_bytes()!=data:
    raise ValueError("Archived rows differ from the expected ordered data")
print("Reference order confirmed in",len(x),"rows.")
