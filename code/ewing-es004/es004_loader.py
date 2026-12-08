"""Loader hooks for `es004_rerun.py` (ES-004 corrected pipeline).

`load()` returns (counts cells x genes, genes, meta with a `patient` column) from
the cached GSE277083 malignant-cell matrix. `export_bulk()` writes the three
cached bulk cohorts as genes x samples CSVs for `--bulk`.

Run once to prepare the bulk CSVs and the G2M file:
    uv run python scripts/ewings/es004_loader.py
"""
from __future__ import annotations

import ast
import json
import sys
from pathlib import Path

import pandas as pd
from scipy import sparse

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "ewings"))
import q_ew4_es004 as q  # noqa: E402

PREP = ROOT / "data" / "derived" / "ewings" / "es004_rerun"


def load():
    mal, meta, _ = q.load_patient_scRNA()
    X = sparse.csr_matrix(mal.T.values)
    genes = list(mal.index)
    m = meta.set_index("Cell").reindex(mal.columns)
    patient = m["Sample"].astype(str)
    ok = (m["Sample"].notna() & (patient != "nan")).to_numpy()
    X = X[ok]
    out = pd.DataFrame({"patient": patient.to_numpy()[ok]}, index=mal.columns[ok])
    return X, genes, out


def write_g2m() -> Path:
    tree = ast.parse((ROOT / "scripts" / "compendium" / "q_002_biology.py").read_text(encoding="utf-8"))
    genes = None
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(
            isinstance(t, ast.Name) and t.id == "HALLMARK_G2M_CHECKPOINT" for t in node.targets
        ):
            genes = list(dict.fromkeys(ast.literal_eval(node.value)))
            break
    if genes is None:
        raise ValueError("G2M list not found")
    PREP.mkdir(parents=True, exist_ok=True)
    path = PREP / "hallmark_g2m.txt"
    path.write_text("\n".join(genes) + "\n", encoding="utf-8")
    return path


def export_bulk() -> dict[str, Path]:
    cohorts, _ = q.load_bulk()
    PREP.mkdir(parents=True, exist_ok=True)
    out = {}
    for acc, df in cohorts.items():
        # df is genes x samples; the script wants genes x samples CSV
        path = PREP / f"{acc}.csv"
        df.to_csv(path)
        out[acc] = path
    return out


if __name__ == "__main__":
    import numpy as np  # noqa: F401
    g2m = write_g2m()
    bulk = export_bulk()
    print("G2M:", g2m)
    for k, v in bulk.items():
        print(k, v)
