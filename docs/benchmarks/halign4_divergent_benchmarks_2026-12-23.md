# HAlign4: divergent alignment benchmarks, multireference diagnostic and open hypotheses

**Record date:** 2026-12-26
**Dataset runs:** 2026-12-23, with controlled rebenchmark and analyses reported subsequently
**Repository destination:** `release/ultralong` (documentation only)
**Status:** experimental research, **not** a validated native multireference feature.

## Executive summary

1. The **consolidated HAlign4** and the **experimental build with optional flags disabled** reproduced the archived output byte-for-byte (reported `MATCH_ARCHIVED=True`) for the 2-primate, 4-primate and 5-mammal cases in a one-replicate rebenchmark. The baseline binary's SHA-256 remained unchanged.
2. The **5D4E opt-in** significantly increased direct ACGT-link agreement with Cactus **and minimap2** in the primates: F1 versus Cactus from **85.33% to 94.90%** (2 primates) and from **85.78% to 95.75%** (4 primates). No comparable leap was observed in the highly divergent five-mammal dataset (**4.47% to 5.35%** versus Cactus).
3. For the five mammals, choice of the **first FASTA sequence** strongly determined which species pairs aligned. Human-first generated 113,268 links across Human–Cow, Human–Dog and Cow–Dog; Rat-first generated 156,099 Mouse–Rat links but none for the other pairs. Reordering only later sequences left counts and pair agreements unchanged in the probes.
4. A **separate, Python-based multireference diagnostic materializer**, combining baseline, 5D4E, Rat-first and selected Cow-first compatible correspondences, produced 306,471 links and F1 **12.1362%** versus cached direct Cactus links. It preserved all 113,268 baseline links and every input nucleotide. This is **not yet a feature of the HAlign4 C++ executable**.
5. The hypothesis that **excessive gaps/non-overlapping alignment columns contribute to low concordance** is supported by the dramatic reduction in MSA columns when 5D4E improves primate link recovery. The key unresolved distinction is whether gaps are **a cause** (incorrect positioning/indel scoring) or primarily **a consequence** of failed homology detection and block integration. These benchmarks do **not** establish the causal explanation or biological ground truth.

## Rebenchmark: only HAlign4 executed

One replicate, four threads, using archived input FASTA and cached Cactus MAF/minimap2 PAF. Cactus, minimap2 and HAL-to-MAF were **not rerun**. Times are per observed run and not representative of a statistically stable performance distribution.

| Dataset | HAlign4 variant | Time (s) | Direct ACGT links | MSA columns | Identity among linked bases | F1 vs Cactus | F1 vs minimap2 |
|---|---|---:|---:|---:|---:|---:|---:|
| 2 Evolver primates (Chimp/Orang) | Consolidated | 1.394 | 433,881 | 753,542 | 96.1840% | 85.3314% | 84.6060% |
| 2 Evolver primates | Experimental, flags off | 1.456 | 433,881 | 753,542 | 96.1840% | 85.3314% | 84.6060% |
| 2 Evolver primates | Experimental + 5D4E | 1.871 | 527,812 | 659,611 | 96.1772% | **94.9026%** | **94.3794%** |
| 2 Evolver primates | Experimental + corrected Multiway | 1.454 | 433,881 | 753,542 | 96.1840% | 85.3314% | 84.6060% |
| 4 Evolver primates (Chimp/Orang/Human/Gorilla) | Consolidated | 3.574 | 2,654,941 | 977,644 | 97.3386% | 85.7776% | 85.6657% |
| 4 Evolver primates | Experimental, flags off | 3.554 | 2,654,941 | 977,644 | 97.3386% | 85.7776% | 85.6657% |
| 4 Evolver primates | Experimental + 5D4E | 4.562 | 3,258,333 | 723,639 | 97.2606% | **95.7483%** | **95.5972%** |
| 4 Evolver primates | Experimental + corrected Multiway | 3.566 | 2,654,941 | 977,644 | 97.3386% | 85.7776% | 85.6657% |
| 5 Evolver mammals (Human/Mouse/Rat/Cow/Dog) | Consolidated | 3.542 | 113,268 | 2,994,958 | 69.5589% | 4.4675% | N/A |
| 5 Evolver mammals | Experimental, flags off | 3.593 | 113,268 | 2,994,958 | 69.5589% | 4.4675% | N/A |
| 5 Evolver mammals | Experimental + 5D4E | 7.314 | 139,448 | 2,968,778 | 69.6546% | **5.3468%** | N/A |
| 5 Evolver mammals | Experimental + corrected Multiway | 3.918 | 113,268 | 2,994,958 | 69.5589% | 4.4675% | N/A |

**minimap2 limitation:** for five mammals, 0/10 cached pairwise PAF comparisons were available. The earlier `-x asm20 -c --secondary=no` execution returned an empty PAF for Human–Mouse and the runner aborted. Do **not** compare overall minimap2 quality or speed on this mammal case without a complete controlled run.

### Gap / sparsity proxy

The values below are **fractions of '-' cells in a rectangular MSA**, calculated as `1 - (total ungapped DNA bases)/(number of taxa × MSA columns)`. These are **not** genomic indel rates and do not prove that any specific gap is erroneous.

| Dataset | Consolidated | With 5D4E | Change in MSA columns | Change in direct links |
|---|---:|---:|---:|---:|
| 2 primates | 21.21% | 9.99% | -93,931 | +93,931 |
| 4 primates | 39.03% | 17.63% | -254,005 | +603,392 |
| 5 mammals | 79.42% | 79.24% | -26,180 | +26,180 |

**Working hypothesis:** in primates, much of the lower concordance is related to homologous nucleotides being placed in separate MSA columns, whether from missing anchors, block acceptance/integration or gap placement. In mammals, nearly 80% of MSA matrix cells are gaps and Mouse/Rat have zero direct links with Human-first: this points especially to **homology discovery / reference-selection / MSA integration**, not necessarily bad affine-gap penalties. Validate using `Cactus link -> HAlign4 NO_PAIR_LINK vs DIFFERENT_POSITION`; do not claim a confirmed gap-scoring defect.

## Five-mammal reference-order and pair isolation findings

Five taxa: A=simHuman (601,863 bp), B=simMouse (636,262), C=simRat (647,215), D=simCow (602,619), E=simDog (593,897), total 3,081,856 bases.

| First taxon | Direct links | Nonzero taxon pairs | Micro F1 vs cached direct Cactus |
|---|---:|---|---:|
| Human | 113,268 | Human–Cow; Human–Dog; Cow–Dog | 4.4675% |
| Mouse | 151,506 | Mouse–Rat only | 6.7476% |
| Rat | 156,099 | Mouse–Rat only | 6.9460% |
| Cow | 31,372 | Human–Cow only | 1.3231% |
| Dog | 144,037 | Human–Cow; Human–Dog; Cow–Dog | 4.5401% |

Paired independent tests showed: Human–Mouse = **0** in both directions; Mouse→Rat = **151,506**, Rat→Mouse = **156,099**; Cow→Dog = **0**, Dog→Cow = **89,214**; Human→Cow = **47,420**, Cow→Human = **31,372**. The first-taxon and direction effects are directly observed, but the exact failure stage remains open.

Cactus five-mammal direct links total **3,273,914**, including 484,556 Mouse–Rat links (Cactus also reports many inverted links, not counted here). Baseline HAlign4 directly shares **75,661** links, i.e. recall relative to these direct Cactus links **2.31%**, micro F1 **4.4675%**. Cactus agreement is a **proxy**, not simulated true homology / ground truth.

## Multireference diagnostic, external to the C++ binary

- Shadow composition Human-first baseline + Rat-first: **269,367** links, F1 **10.9947%** vs Cactus.
- Shadow composition Human-first 5D4E + Rat-first: **295,547** links, F1 **11.7876%**.
- Global compatibility audit: `d4e + rat` passed; `d4e + rat + cow` passed with **0 same-taxon collisions** and **global order PASS**. Adding all Dog-first candidate links produced **3,516 same-taxon collisions** and an **order cycle**, so this unfiltered union was rejected.
- **Materialized `d4e + rat + cow`**: **2,802,055** MSA columns, **306,471** total direct links, **156,099** Mouse–Rat links, **217,262** links shared with direct Cactus, **12.1362% micro F1**, all baseline **113,268** links preserved, **DNA_PRESERVED=True**, `GLOBAL_ORDER=PASS`.
- Pair-specific examples from this MSA: Human–Cow 58,802 links (F1 17.5264%); Human–Dog 63,594 (20.3169%); Mouse–Rat 156,099 (37.1885%); Cow–Dog 27,976 (9.1637%).

This is a **feasibility demonstration using existing HAlign4 outputs**, not a validated native multiple-reference algorithm and not proof of accuracy against known Evolver homology. No Cactus links were used to select additions; they were used **only for evaluation**.

## Experimental Multiway regression and fix (not merged into release)

The original Multiway opt-in, with its required macros/Stage3 options enabled, returned `EXIT=0` but yielded **20,126** links instead of baseline **113,268**, with `proposed=0 accepted=0` and local blocks declining from 12 to 4. Code inspection identified eager splits of >3,000-bp local blocks that initialized `part.query` without carrying existing projections. This is consistent with destroying preexisting candidate blocks before any proposal is accepted.

A **small experimental-only patch** in `exp/divergent-multiref` preserved blocks with accepted primary candidates. On five mammals: `STAGE3_IDENTICAL=YES`, `MULTIWAY_IDENTICAL=YES`, byte-for-byte with baseline (SHA-256 `9ba6cf147fec0fb530dd5e4576bc578396e4d8122942a2e13c9785a5de4caf57`); `checked=41 proposed=0 accepted=0 rejected=41`. The experimental default and corrected Multiway also matched archived outputs for all three benchmarks. **This patch is not being merged into `release/ultralong` in this documentation-only update.** Broader regression coverage is still needed before a code promotion.

## Reproducibility and immutability

- Consolidated ultralong benchmark binary SHA-256: `3ca85c481e78c9cbb2fefcb822d2844766148f3f2887c1a0182cddbda6284173`.
- Experimental binary SHA-256: `f791be625b0149ec771356a6807fdad440a01dcd21d992278cceae5072d6c5e5`.
- Five-mammal baseline aligned FASTA SHA-256: `9ba6cf147fec0fb530dd5e4576bc578396e4d8122942a2e13c9785a5de4caf57`.
- All 12 rebenchmark variant runs passed and **only HAlign4 was executed**. `MATCH_ARCHIVED=True` for consolidated, experimental-default and corrected-Multiway across all three datasets. The 5D4E opt-in intentionally changed the alignment.
- Archive directories on the test host:
  - `~/test_results/halign_divergent/simchimp_simorang_evolver_loci1_20261223T161125Z`
  - `~/test_results/halign_divergent/evolver_primates_loci1_4taxa_20261223T165914Z`
  - `~/test_results/halign_divergent/evolver_mammals_loci1_5taxa_20261223T185236Z`
  - `~/test_results/halign_divergent/halign4_only_rebenchmark_20261223T225213648821Z/results.csv`
- Worktrees: `~/HAlign4_v36_rc0_worktree` on `release/ultralong`; `~/HAlign4_divergent_worktree` on `exp/divergent-multiref`. **Do not modify the original/main aligner or the consolidated ultralong binary.**

## Next experiments and promotion gates

1. Classify missing direct Cactus links as **NO_PAIR_LINK** (HAlign4 lacks a pair alignment at the Cactus-linked base) vs **DIFFERENT_POSITION** (HAlign4 aligns that base to a different coordinate). Separate true indels from missing homology anchors; inspect inverted/rearranged blocks separately.
2. Assess softmasked/unmasked sequences, alternative seed sizes, candidate acceptance, local budget, cursor and reference-selection behavior under controlled conditions, without making optimistic changes to thresholds based solely on Cactus F1.
3. Develop a **new explicit opt-in divergent-multireference mode** in the experimental branch, with global same-taxon and order/cycle checks; reject conflicting links; ensure failure produces unchanged baseline, and add independent benchmark/oracle validations.
4. Do not promote until original mode, consolidated ultralong, rescue mode and no-flag default pass regression tests including byte-for-byte output comparison. Require genuine improvement in independent biological benchmarks, not merely fewer gaps or higher link counts.
5. Obtain complete comparable minimap2 results for the five-mammal dataset separately. This does not require changing historical cached reference data.

**Important:** this record intentionally documents *hypotheses and results* only. It is not a merge or endorsement of experimental C++ changes.
