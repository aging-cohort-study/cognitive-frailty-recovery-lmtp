"""Validate every archived member using only the Python standard library."""
from pathlib import Path
import hashlib,csv
root=Path(__file__).resolve().parents[1]
with (root/'SHA256SUMS.csv').open(encoding='utf8',newline='') as h:
    rows=list(csv.DictReader(h))
if not rows or len(rows)!=len({r['path'] for r in rows}):
    raise ValueError("Invalid manifest")
for r in rows:
    path=(root/r["path"]).resolve()
    if not path.is_relative_to(root):raise ValueError(path)
    with path.open('rb') as f:
        if hashlib.file_digest(f,'sha256').hexdigest()!=r['sha256'] or path.stat().st_size!=int(r['bytes']):
            raise ValueError(f"File mismatch in {r['path']}")
print(f"Validated {len(rows)} files against SHA256SUMS.csv")
