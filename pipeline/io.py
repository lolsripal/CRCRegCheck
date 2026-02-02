import json
import hashlib
import pandas as pd
from pathlib import Path

def write_json(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=2))

def read_json(path):
    return json.loads(path.read_text())

def parquet_write(df, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_parquet(path)

def parquet_read(path):
    return pd.read_parquet(path)

def save_tsv(df, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False)

def sha256_str(s):
    return hashlib.sha256(s.encode()).hexdigest()
