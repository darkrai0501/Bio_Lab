---
layout: default
title: "Open Problems & Roadmap — Bio Lab"
description: "The exact biological questions and computational bottlenecks Bio Lab is tackling next — and what would unblock each one."
permalink: /roadmap/
---

# Open problems & roadmap

Bio Lab works in the open, in public. These are the questions we are actively trying to answer, stated as precisely as we can — and, for each, the specific thing that would unblock progress. If you can supply a cohort, an assay, an annotation, or compute, this page is the fastest way to find the exact gap you could fill.

## Cancer states: from association to mechanism

**What drives the medulloblastoma dissemination state?** A frozen 192-gene score (MB-H1) has qualified external survival support. The open problem is causal: which cell state or upstream driver produces it? *Unblocked by:* a partner cohort with ≥260 events and single-cell or spatial resolution (MB-EXP-1 design ready).

**Is the gastric CD8/TGFB1 state causal, and is it druggable via TGFBR1?** The state survives external transport and T/NK-content adjustment. The decisive test is designed — donor-paired TGFBR1 blockade in primary gastric T/NK or organoid co-culture (STAD-EXP-2, ≥16 evaluable donors). *Unblocked by:* a partner wet lab.

**Does the Ewing adaptive-resistance program transport?** Protective in the discovery cohort (EFS HR 0.539), directionally consistent but underpowered in independent cohorts (85 patients, 34 events). *Unblocked by:* an annotated independent Ewing cohort.

**Peripheral T-cell lymphoma annotation.** A 98-event cohort exists publicly without per-sample subtype or IPI. *Unblocked by:* the custodian releasing those annotations.

## Structural biochemistry: variant to structure to rescue

**Does compound rescue of arylsulfatase A depend on variant class?** We have classified 263 variants by measured stability and activity (47 stable-but-dead among them) and frozen a four-arm, native-3′UTR partner experiment (L9-EXP-1 pilot → EXP-2). A new structure-based rule now predicts activity from active-site distance and stability from burial. *Unblocked by:* an assay partner running the pilot.

**Where does AlphaFold confidently disagree with experiment?** For proteins across our portfolios (the two-state protein TGM2, the agonist-bound receptor TBXA2R, FLI1's ETS domain, the Fields sickle-cell complexes), confident-but-discordant regions are candidate functional conformations and cryptic pockets. *Unblocked by:* nothing — this atlas is running now.

**Where exactly does backbone tracing break in a cryo-EM map?** With resolution and noise graded independently on synthetic ground truth (SD-004, running now), the output is a phase-boundary curve in the (resolution, SNR) plane and the mechanism that predicts it residue by residue. *Unblocked by:* nothing — running on our own GPU.

## Synthetic data with known ground truth

**Can generators be trusted?** We build synthetic single-cell, proteogenomic, cohort, and now cryo-EM datasets, and grade each by whether a frozen, unmodified pipeline recovers known findings in held-out real data. *Unblocked by:* collaborators willing to run their frozen pipelines against our generators.

## The bottlenecks, stated plainly

- **Partner cohorts and wet labs.** Several decisive experiments are designed and frozen; they wait on partners, not on us.
- **Annotations.** Public cohorts missing subtype/IPI-style fields cap entire portfolios at 98 events or fewer.
- **Compute.** One GPU node. The synthetic-data and structure programs are sized to it; larger questions wait on sponsors.

## Contact

`rc1586@georgetown.edu` — especially if you hold a cohort, an assay, an annotation, or compute that matches a gap above.
