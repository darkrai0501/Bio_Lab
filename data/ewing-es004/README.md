# Ewing ES-004 - machine-readable results

**Source:** Bio Lab preprint *A state-resolved surface-antigen map of Ewing sarcoma* (ES-004).

**Files:**
- `q_ew4_es004.json` - original analysis record. SHA-256 `9be12c595657ef4198a4d9fb90a0fb30292eebfd1a8d3b06eb70f724557efdd9`.
- `q_ew4b_final_rerun.txt` - corrected final-run console bundle (antigen table, patient-level models, leave-one-out, rank stability, bulk statistics).

**Inputs (public):** GSE277083 (patient scRNA; 7 patients, 5,253 malignant cells), GSE332630 (EW4 cell-line context), GSE17618, GSE63155 and GSE63156 (bulk cohorts).

**Code:** `code/ewing-es004/` (commit `c0aab7b`).

**Key result:** seven of eight antigens vary across transcriptional states (eta^2 >= 0.05), the state effect survives a patient random effect for six, and CD99 and STEAP1 lead the ranking but much of their FUSION-state enrichment is definitional. No clinical or causal claim is made.
