# Ewing ES-002 — machine-readable results

**Source:** Bio Lab preprint *Ewing sarcoma transcriptional states are continuous, near-independent axes rather than fixed subclones* (ES-002).

**Files:**
- `q_ew2_es002.json` — machine-readable results (module scores, correlations, co-expression, discreteness, PC1, modelled transition). SHA-256 `f0e1649d81aa613821cd4e79a37a2dd48330c8e58af0a67d4d1183a87566e8f4`.

**Inputs (public):**
- `GSE332630` (GPL24676/GPL30173; 22 samples, 14 cell lines; multiome RNA+ATAC). The four GEX libraries used are L1–L4 = GSM9751723, GSM9751725, GSM9751727, GSM9751729 (pooled multi-line, untreated). The TGFB1-stimulated samples GSM9751737/GSM9751738 were not used.
- `GSE277083` (Goodspeed et al. 2025; 7 untreated patients; 5,253 malignant cells).

**Code:** `scripts/ewings/q_ew2_es002.py` (commit `f6acfa9`).
**Plan:** `research-questions/ewings/Q-EW2-es002-module-transition-design.md` (commit `08f9df5`).

**Key result:** modules are near-independent (mean pairwise ρ 0.023 patient / 0.096 cell-line); 0/4 meet the discrete-subclone criterion; co-expression (0.52–0.54) is below the independent-module expectation (~0.69) and does not support the continuous reading; the evidence is the near-zero correlations and absence of discrete modes.

**Non-claims:** no clinical, causal or metastasis claim; cross-sectional data; the transition rate is modelled, not measured.