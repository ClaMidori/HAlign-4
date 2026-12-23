# Native ultralong V37 vs FMAlign2 vs MAFFT

This directory holds metrics and process logs only; **no final aligned FASTA**.
Run 8 threads, 3 replicates/tool/dataset. HAlign4 native V36-S1 regular rescue, NOT divergence rescue.
SP_linear: +1 match -1 mismatch -1 residue-gap, 0 double gap (higher better).
SP_cost: 0 match +1 mismatch +2 residue-gap, 0 double gap (lower better).
Input is canonicalized equally for all tools to ACGTN, with IUPAC->N and U->T, recorded in dataset metadata.
Pair-link F1/Jaccard are cross-aligner concordance, NOT biological accuracy.
Scores only from valid rectangular DNA-preserving output. RSS is sampled process-tree sum.
Failed and timed-out runs are preserved, not counted in successful means.
