#!/usr/bin/env python3
"""Match the exact Gram to the repository's reconstructed Schuett--Shioda parent."""
from pathlib import Path
import base64, hashlib, json
import numpy as np
d = Path(__file__).resolve().parent
p = d.parent / 'mw92_sections_20261115' / 'parent_certificate.npz'
assert hashlib.sha256(p.read_bytes()).hexdigest() == '3c2a8629853cbd3f4ac37ad128a04b8a4c21db67a41888fed766ae840e0013f0'
data = json.loads((d / 'mw92_gram.json').read_text())
with np.load(p, allow_pickle=False) as f:
    g = f['G']
    assert g.shape == (92, 92) and g.dtype.kind in 'iu'
    assert np.array_equal(g, np.frombuffer(base64.b64decode(data['G'], validate=True), dtype=np.int8).reshape(92, 92))
print('PASS: exact release Gram equals the reconstructed MW92 parent')
