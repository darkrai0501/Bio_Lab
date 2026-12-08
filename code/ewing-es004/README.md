# Ewing ES-004 - analysis code

**Source commit:** `c0aab7b` (private repository `https://github.com/darkrai0501/BioLab`).

| File | Role |
|---|---|
| `q_ew4_es004.py` | Original analysis driver (four-module run, raw-count antigen table). |
| `es004_rerun.py` | Corrected single-run pipeline: five modules including PROLIF, normalised antigen matrix, patient mixed model, cluster bootstrap, leave-one-out states, continuous associations, rank stability, bulk statistics. |
| `es004_loader.py` | Loads the cached GSE277083 malignant cells and exports the bulk cohort CSVs for `es004_rerun.py`. |
| `test_q_ew4_es004.py` | Unit tests for the original driver. |

**Run (corrected):** `uv run python scripts/ewings/es004_rerun.py --loader scripts/ewings/es004_loader.py:load --g2m-file <hallmark_g2m.txt> --bulk GSE17618=<csv> --bulk GSE63155=<csv> --bulk GSE63156=<csv> --outdir <out>`.

Raw input data are public (GEO) and are not redistributed here; see the ES-004 data directory.
