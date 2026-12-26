# Testing, validation and benchmarking HAlign-4

HAlign-4 must retain its **original capability to align many shorter nucleotide sequences**, while extending its input range to **small collections of ultralong DNA sequences**, including more divergent cases with optional rescue. Testing therefore has **three complementary layers**:

1. **Original HAlign-4 unit and integration tests**, including the historical doctest/CTest suite and short-sequence examples.
2. **Native ultralong regression and validity tests**, covering the `--ultralong-stream` C++ route and its optional features.
3. **Comparative benchmarks**, using the same six user-facing result fields for both input regimes.

Passing an ultralong smoke test does **not** establish that the original short-sequence route still works; the original route must be tested independently, especially after external-backend changes.

<!-- V37-RELEASE:BEGIN -->
## V37 native global 31-mer offset validation

**Validated source:** `release/ultralong`, commit
`e6cc44c9c1a08240782bd51a70436b96215f41ae`.
The code change is confined to `src/ultralong/window64_plan.cpp`.

When `--ultralong-stream-rescue` is selected, V37 enables global exact 31-mer
offset candidate generation by default. `HALIGN4_GLOBAL_OFFSETS_OPT_IN=0`
disables it; `=1` explicitly enables it. Without the rescue flag, the previous
native path is retained. These offsets are candidate evidence for planning,
not truth labels or proof of homology.

### Full multiscale regression

The corrected harness `v37_regressao_multiescala_v2.py` completed the full suite:

- **16/16 scenarios passed; 52/52 runs passed.**
- Every run passed DNA-integrity checks after gap removal.
- With GO31 disabled, V37 outputs matched their V36 counterparts exactly.
- With GO31 enabled by default, V37 outputs matched the previously validated
  V36 GO31 opt-in outputs exactly.
- Output row ordering was compared between V36 and V37, rather than requiring
  every MSA to preserve the original FASTA record order. Some valid native
  outputs reorder rows; the corrected harness treats matching IDs and matching
  V36/V37 output order as the regression criterion.

The initial V1 harness stopped at `FASTA_IDS_OR_ORDER_CHANGED` because it
incorrectly assumed that the MSA row order must equal input FASTA order. The
V2 comparator corrected that assumption and retained strict V36-versus-V37
identity checks. The earlier V1 failure is therefore a harness-validation
failure, not a reported V37 alignment failure.

The 16 scenarios were:

| Regime | Scenarios |
| --- | --- |
| Short synthetic | `synthetic_2x350`, `synthetic_4x1400`, `synthetic_6x3200`, `synthetic_8x5000` |
| Intermediate synthetic | `synthetic_4x50000`, `synthetic_8x90000` |
| Oracle-backed ultralong | `oracle_2x2Mb`, `oracle_4x1p25Mb`, `oracle_6x2p2Mb`, `oracle_8x2Mb` |

The oracle-backed cases were evaluated under the applicable `baseline`, `v35A`
and `v36S1` profiles. The full run recorded 52 executions across these
scenarios and profiles.

Validation artifacts on the test host:

- Suite output: `~/halign4_benchmarks/v37_regressao_multiescala_full_20261220T082605`
- Log: `~/v37_multiescala_full_v2.log`
- Harness: `v37_regressao_multiescala_v2.py`

### Representative performance samples

The following are individual-run measurements from the full-suite log, not
three-run means. They show that resource impact varies by workload even when
the MSA output is identical.

| Dataset / profile | Comparison | Wall time (s) | Peak RSS (MiB) |
| --- | --- | ---: | ---: |
| `oracle_4x1p25Mb`, V36S1 | previous GO31 opt-in vs V37 default | 31.87 vs 31.88 | 585.38 vs 586.36 |
| `oracle_6x2p2Mb`, V36S1 | previous GO31 opt-in vs V37 default | 205.02 vs 209.58 | 1,237.52 vs 1,430.68 |
| `oracle_8x2Mb`, V36S1 | previous GO31 opt-in vs V37 default | 313.90 vs 290.37 | 1,422.94 vs 1,420.39 |

Do not interpret one-run differences as stable performance regressions or
improvements. The `oracle_6x2p2Mb` V36S1 sample in particular showed higher
peak RSS in the V37 run despite matching output; repeat controlled measurements
before making a general resource claim.

### Low-similarity E. coli: exact-link comparison with Cactus

The Cactus v4.0.0 MAFs were compared in ungapped input-coordinate space.
For each pair, **agreement** is shared exact links divided by HAlign-4 links;
**forward recovery** is shared exact links divided by Cactus forward links.
Inverted Cactus links are reported separately and are not represented as
forward links by the current linear MSA.

| Pair | GO31-refined agreement | Cactus forward recovery |
| --- | ---: | ---: |
| G1_G2 | 99.147% | 90.152% |
| G1_G3 | 98.001% | 82.951% |
| G1_G4 | 98.342% | 84.773% |
| G2_G3 | 99.361% | 73.013% |
| G2_G4 | 99.357% | 73.386% |
| G3_G4 | 99.762% | 68.392% |
| **Aggregate (6 pairs)** | **98.985%** | **78.563%** |

Across the six pairs, the refined output contained 19,487,879 HAlign-4 links,
of which 19,290,101 were exact Cactus forward-link matches; Cactus contributed
24,553,676 forward links to the recovery denominator. The comparison passed
the exact-link audit. These are **alignment-agreement** measurements against
Cactus, not biological precision/recall against known evolutionary truth.

For context, the earlier no-GO31 baseline recovered only 0.085%–2.782% of
Cactus forward links per pair, while the GO31-refined output recovered
68.392%–90.152%. The higher recovery came with slightly lower candidate-link
agreement in some pairs; both quantities should be reported.

### Evolver mammals loci1: no-effect case

The official five-genome Evolver mammals `loci1` dataset was evaluated over
ten sequence pairs. `native_default` and `explicit_off` produced the same MSA
(SHA-256 `88174f330498aab832b095b5f4d45d0d6d2803536c34bb39e8764d1524ffd4c6`).
The GO31 scan found only one unique match for G2 and none for G3, G4 or G5.
Accordingly, the new candidate source did not change this dataset's output.

The Cactus comparison found HAlign-4 links in only three pairs:

| Pair | HAlign/Cactus exact-link agreement | Cactus forward recovery |
| --- | ---: | ---: |
| G1_G4 | 69.391% | 8.400% |
| G1_G5 | 66.555% | 7.433% |
| G4_G5 | 62.614% | 4.861% |

The remaining seven pairs had no HAlign-4 exact-coordinate links in this
comparison. The Evolver manifest records `truth_available=false`; Cactus is
a comparator, **not ground truth**. These numbers therefore describe
agreement/coverage against Cactus, not biological F1 or evolutionary accuracy.

### Scope of this validation

This suite validates the **native stream/window-planning path** from small
synthetic sequences through multi-megabase cases. It does not replace the
original doctest/CTest suite or the separate end-to-end regression of the
original many-short-sequence workflow and its external `abpoa` backend. Do not
claim that the 52-run native suite certifies the original workflow.

<!-- V37-RELEASE:END -->

<!-- V36-S1-RELEASE:BEGIN -->
## Historical V36-S1 acceptance evidence (frozen baseline)

**Scope.** The evidence below applies to the tested V36-S1 opt-in binary,
not automatically to a rebuilt binary or to the original many-short-sequence
workflow. Default V34 and V35 behavior are separate compatibility targets.

- **Internal biological replicates:** 4 datasets x 2 modes (V35-A, V36-S1)
  x 3 runs = **24/24 accepted** with intact ungapped input DNA and
  identical output hashes within every mode/dataset.
- **True external aligners:** FMAlign2 with MAFFT command-template backend
  (`FMAlign2_source_mafft_4datasets_12runs`) and standalone MAFFT
  (`MAFFT_standalone_4datasets_12runs`), 4 datasets x 3 runs each = **24/24**
  integrity checks and deterministic within dataset.
- **Uniform external scoring:** 16 distinct MSAs (4 datasets x 4 modes) and
  96 pair-level SP scores; 16 dataset-level link-agreement comparisons and
  96 pairwise agreement comparisons. All final corrected audits passed.
- **Synthetic truth-based validation:** on independent ultralong cases,
  homology F1 rose from 94.11377% to 94.36803% (4 x 1.25 Mb), 91.34791%
  to 91.45178% (6 x 2.2 Mb), and 90.24271% to 90.32684% (8 x 2 Mb).
  These are synthetic oracle measurements made **after** alignment selection.
  They do not establish universal optimality.

### Uniform linear SP on four real datasets

All values maximize the same post-hoc score: exact match +1, mismatch -1,
residue-gap -1, gap-gap 0. Larger scores indicate optimization of this
particular criterion, not independently established true homology.

| Dataset | V35-A | V36-S1 | FMAlign2 (verified) | MAFFT standalone |
| --- | ---: | ---: | ---: | ---: |
| VARV | 1,109,738 | 1,109,738 | 1,109,610 | 1,110,258 |
| M. genitalium | 3,413,991 | 3,413,991 | 3,404,652 | 3,415,579 |
| S. pneumoniae | 6,517,122 | 6,572,390 | 9,929,409 | 7,684,004 |
| E. coli (IUPAC-to-N for HAlign-4) | 19,596,180 | 19,651,153 | 23,009,540 | 22,671,210 |

**Corrected external provenance:** two older directories with `FMAlign2` in
the name (`FMAlign2_ultralong_4datasets_12runs` and
`FMAlign2_E_coli_IUPAC_to_N_3runs`) were in fact produced by the **older
HAlign-4** executable; they must **not** be labeled FMAlign2 results.
For the correct FMAlign2 comparison, consult
`~/halign4_benchmarks/v36_corrected_external_l5ij5x11` on the validation host.

### Biological FASTA provenance

| Dataset | Effective HAlign-4 input SHA-256 |
| --- | --- |
| VARV | `0e79d1b46333b0a5a3803e3e7b494785c2f728f7056aa77ff9f1c833093dd303` |
| M. genitalium | `8fbcbdabd20da926a2e9ee52a32810e0cc59fda430e8a11142c2f7696ddb05bc` |
| S. pneumoniae | `5afae0121acedc94611b2f7936b37e92475d3e4bb8ac013280f3c4ee151caf69` |
| E. coli, original | `c6e273fd401384dfc965edd4370575bbfaae8afa1d53b1829a547009e9f0b0a9` |
| E. coli, normalized IUPAC-to-N | `7d7f5dcc0af983a198c4c992b6633edb28cdb3477ac4e1aab3dba07840b137ad` |

**Benchmark caveats.** For normalized *E. coli*, the external audit checked
original FASTA provenance, integrity, and equivalence under documented
IUPAC-to-`N` scoring. It did not establish identical raw input bytes across
all tools. Aligners used distinct options and, for FMAlign2, an MAFFT backend;
resource results from historical runs are not an equivalent controlled
hardware/process-tree benchmark. In particular, GNU Time's child-process RSS
may not represent a whole pipeline's simultaneous peak memory. Agreement F1
against another aligner is not biological accuracy. The frozen V36-S1
configuration showed deterministic hashes in three repetitions, not a proof
of determinism on all hardware or compilers.

### Release acceptance checks

```bash
# On the exact Git worktree intended for release:
git status --short --branch
git submodule status
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DHALIGN4_WITH_CURL=OFF
cmake --build build --parallel 2 --target halign4
./build/halign4 --help
sha256sum ./build/halign4
ctest --test-dir build -N  # inspect registration; do not treat zero tests as PASS
```

These checks document the frozen V36 baseline. For the current V37 source,
use the V37 multiscale evidence above and rerun the representative native
alignment after any subsequent source change. The legacy short-read `abpoa`
external-backend regression remains a distinct acceptance check; do not claim
it passed based on native ultralong results. Historical RC1 results below are kept
for provenance and do not replace the V37-specific evidence above.

## Historical RC1 evidence (previous milestone)
<!-- V36-S1-RELEASE:END -->

## 1. Original HAlign-4 test infrastructure (doctest / CTest)

The original repository includes a `test/` directory, a doctest-based unit-test suite and a `run_tests.sh` helper. Preserve this as part of the combined project, rather than replacing it with only ultralong smoke tests.

From the repository root:

```bash
cd test
./run_tests.sh -t Release -j 8
```

The original helper configures the test build (often `build-test/` or a user-selected directory), builds test executables and invokes CTest. Inspect `./run_tests.sh --help` and the current script source if the checkout's available flags differ.

### Common original test workflows

Select a test by name (example from the original documentation):

```bash
cd test
./run_tests.sh -t Release -- -- -R align
```

Enable heavier performance tests, where registered:

```bash
cd test
./run_tests.sh -t Release --perf
```

The `--perf` helper convention enables `HALIGN4_RUN_PERF=1` for performance-gated tests. Custom build directory:

```bash
cd test
./run_tests.sh -B ../build-test-release -t Release -j 16
```

Clean rebuild:

```bash
cd test
./run_tests.sh --clean -t Release
```

Or, for an already-configured **test** build directory:

```bash
ctest --test-dir build-test -V
```

**Registration warning:** the top-level release build has previously reported `Total Tests: 0` for `ctest --test-dir build -N`. This is **not** a passing unit-test result. Configure the original test subproject correctly and check the number of discovered tests. Do not claim that the complete original test suite passed until its actual executable tests run successfully.

## 2. Original short-sequence integration tests

The original project includes example FASTA datasets such as:

- `test/data/mt1x.fasta.gz` for a simple short-sequence alignment;
- `test/data/covid-test.fasta.gz` and `test/data/covid-ref.fasta.gz` for alignment against an explicit center/reference set.

Verify that the files exist in the checked-out repository. The following tests are **required regression targets**, not claims that they have already passed after the latest backend migration.

### Short-sequence regression sizes

Do not limit original-mode testing to one small smoke case. Use **several numbers of shorter sequences** to test the original scaling objective independently of the ultralong extension:

| Original input regime | Suggested dataset | What this checks |
| --- | --- | --- |
| Small | 8 or 16 sequences from `mt1x.fasta.gz` | Backend and output-format sanity, quick local regression |
| Intermediate | 128 sequences from the same dataset | Original hierarchical behavior on a larger collection |
| Larger | Full `mt1x.fasta.gz` (672 sequences in the published dataset) | Original many-short-sequence capability, subject to declared machine limits |
| Reference-aware | `covid-ref.fasta.gz` + `covid-test.fasta.gz` | Explicit center and optional reference-length preservation |

Prepare a small smoke subset without modifying the original dataset:

```bash
mkdir -p short_test_inputs
# Keep the first 16 FASTA records, including multi-line sequences.
gzip -dc test/data/mt1x.fasta.gz | \
  awk '/^>/{n++} n<=16' > short_test_inputs/mt16.fasta

./build/halign4 \
  -i short_test_inputs/mt16.fasta \
  -o short_mt16.fasta -p abpoa -t 8
```

Benchmark the 128- and 672-sequence workloads separately rather than using them as a startup smoke test. The new direct external-abPOA default can change resource consumption compared with the historical minipoa or fixed-chunk behavior; **record failures instead of claiming the original scale is preserved without testing**. The original published method targeted substantially larger collections, but that published result is not an experimental result for this fork.

### 2.1 End-to-end original route with its new default backend

```bash
cd /path/to/HAlign-4
command -v abpoa
./build/halign4 \
  -i test/data/mt1x.fasta.gz \
  -o short_default.fasta \
  -t 8
```

This validates that the legacy/hierarchical processing still reaches its external `abpoa` backend and produces an aligned FASTA. It must be run after replacing the previous Python backend. The `abpoa` standalone CLI smoke test does not substitute for it.

### 2.2 Backend selection tests

```bash
./build/halign4 -i test/data/mt1x.fasta.gz -o short_abpoa.fasta -p abpoa -t 8
./build/halign4 -i test/data/mt1x.fasta.gz -o short_minipoa_alias.fasta -p minipoa -t 8
```

The two keyword mappings should resolve to the **same external `abpoa` command template**. If MAFFT/Clustal Omega are installed, test them independently with `-p mafft` and `-p clustalo`; different algorithms may legitimately produce different valid MSAs.

### 2.3 Reference and `--keep-length` tests

```bash
./build/halign4 \
  -i test/data/covid-test.fasta.gz \
  -c test/data/covid-ref.fasta.gz \
  -o covid_reference.fasta -t 8

./build/halign4 \
  -i test/data/covid-test.fasta.gz \
  -c test/data/covid-ref.fasta.gz \
  -o covid_keep_length.fasta \
  --keep-length -t 8
```

Check the reference/center policy, output IDs and MSA column consistency. Under `--keep-length`, query insertion columns may be discarded by design; do **not** automatically fail a run because dropping all gaps does not reconstruct every query insertion. Instead verify the explicit reference length/coordinate guarantee and the declared column-filtering behavior.

### 2.4 Test original workdir and preservation options

Check that the original path still supports a user-supplied working directory, retains intermediates when requested, and does not overwrite an existing benchmark run:

```bash
./build/halign4 \
  -i test/data/mt1x.fasta.gz \
  -o short_workdir_test.fasta \
  -w original_test_workdir \
  --save-workdir -t 8
```

Use new paths for each run. Test startup errors on missing aligners, missing input, invalid `-p` templates and non-empty workdirs where relevant. The optional `--save-workdir` output is a troubleshooting artifact, **not** a user-facing benchmark metric.

### 2.5 Minimum regression acceptance criteria

The original route should: start without a missing-script dependency; successfully call the intended external backend; create a valid alignment; support `-p` selection and the `minipoa` compatibility alias; and preserve expected reference/`--keep-length` semantics. Record any behavioral differences from the previous default backend before asserting full backward compatibility.

**Important distinction:** replacing a fixed-coordinate Python wrapper with direct external abPOA may change MSA content, time and memory in the original route. The change is not a change to the native ultralong algorithm, but **it is** a change to the legacy backend behavior and deserves a separate regression result.

## 3. Native ultralong-DNA tests

The new native dispatcher executes before the original external MSA backend. Test it separately using a small multi-record DNA FASTA, then representative multi-megabase inputs.

### 3.1 Native C++ smoke test

```bash
cd /path/to/HAlign-4
./build/halign4 \
  --ultralong-stream \
  -i /path/to/small_dna.fasta \
  -o native_smoke.fasta -t 8
```

The post-cleanup local regression reported **two successful native executions**, with DNA reconstruction passing and identical text output on that tested synthetic input. This is evidence for that tested native configuration only; it does **not** verify the original route after the external-backend change.

### 3.2 Ultralong advanced configuration

```bash
env \
  -u HALIGN4_5D4E_DIVERGENCE_RESCUE \
  -u HALIGN4_5D4R_LOCAL_ENABLE \
  -u HALIGN4_MACRO_FEEDBACK \
  -u HALIGN4_5D4Q_LOCAL_AUDIT \
  -u HALIGN4_GLOBAL_SEED_GUIDE \
  HALIGN4_MACROSEGMENTS=1 \
  HALIGN4_VIRTUAL_MACROS=1 \
  HALIGN4_MACRO_BLOCK_FEEDBACK=1 \
  HALIGN4_LOCAL_CONSOLIDATE=1 \
  HALIGN4_MULTIWAY_LOCAL_RECRUIT=1 \
  HALIGN4_SP_REPORT=1 \
  ./build/halign4 \
    --ultralong-stream \
    --ultralong-stream-rescue \
    --ultralong-rescue-work-cells 100000000 \
    -i /path/to/ultralong.fasta \
    -o ultralong_advanced.fasta -t 8 \
    --ultralong-report ultralong_blocks.tsv
```

Use **separate, fresh output paths** for each run. This environment intentionally leaves the distinct experimental divergence-rescue variables unset. The `--ultralong-rescue-work-cells` setting is an estimate of local computational work, not a resident-memory ceiling.

### 3.3 Divergent ultralong test cases

To assess divergent inputs, include datasets with known shifts, substitutions, indels, rearrangements or lower local similarity. Where independent homology truth is available, measure aligned-residue-pair precision, recall and F1. Do not equate SP or overall coverage with proof of correct homology.

`HALIGN4_5D4E_DIVERGENCE_RESCUE=1` is a **separate opt-in variant** that requires `--ultralong-stream-rescue`. Benchmark and validate it separately rather than silently mixing it with the default native configuration. The external divergence shell launcher is not required; the code is compiled into the main C++ binary.

## 4. Output validity checks (before calculating metrics)

All benchmark runs must produce a non-empty aligned FASTA, have the expected sequence identities and aligned-row lengths, and exit successfully. For ordinary full-preservation MSAs, verify that removing gaps reproduces the corresponding effective input sequence, accounting for any documented normalization. For `--keep-length` original runs, use the explicitly documented reference-length and filtering criteria instead.

These are **pass/fail prerequisites**, not additional public benchmark scores. Textual differences (including the placement of gaps) do not automatically invalidate an MSA.

## 5. Official shared benchmark metrics

Use the same core result fields in **each test regime**, and compare methods only on inputs that fall within their supported operating conditions:

| Result | How to report | Notes |
| --- | --- | --- |
| **Processing time** | Wall-clock seconds, mean ± SD across **three** independent runs | Measure end-to-end execution with a monotonic timer |
| **Memory use** | Peak RSS in MiB, per run; report mean and maximum | State whether the monitor covers one process or all concurrently running descendants |
| **Mean SP score** | SP under a documented scoring model and normalization | Prefer a single independent evaluator across methods; do not mix incompatible SP fields |
| **Alignment coverage** | Mean pairwise aligned-residue coverage (%) | Define numerator and denominator; not synonymous with biological recall |
| **Reference-based agreement** | Precision, recall and F1 against a compatible reference, when present | Another aligner's MSA measures **agreement**, not independently proven biological accuracy |
| **Final alignment** | FASTA file and column count | Primary scientific artifact, rather than an additional scalar score |

### SP and coverage

SP scores depend on whether matches/mismatches receive rewards or penalties, the gap cost model, scoring direction and normalization. These choices must be **the same** when comparing original HAlign-4, native ultralong HAlign-4 or external tools. Interpret SP together with coverage; an under-aligned MSA can have a favorable score on only a small fraction of residues.

### F1 and alternate gap placements

Do not compare the literal FASTA text or column numbers of two MSAs to calculate reference agreement. Convert both MSAs to **pairs of ungapped input coordinates aligned in the same columns**, then calculate precision, recall and F1 of those residue pairs. State whether pair-level results are micro- or macro-aggregated and how large alignments are handled computationally.

For curated or simulated ground truth, this can support biological accuracy claims. With an alignment generated by another algorithm, the same statistic should be labeled **alignment agreement**. If no suitable reference exists, report `N/A`.

## 6. Recommended benchmark design

Conduct **three independent executions** of each tool and dataset under the same machine, compiler/build, thread policy, available resources, input FASTA and options. Include both classes of data:

- **Original HAlign-4 datasets:** large collections of relatively short, similar nucleotide sequences and reference-aware examples; add representative short-sequence datasets from the published use case when available.
- **Native ultralong datasets:** a small number of multi-megabase DNA sequences, including synthetic known-homology and real biological cases; run divergent/rescue variants as separately labeled configurations.

Record, as **provenance**, the dataset origin, input transformations, software version, source revision, CPU/machine, thread count, flags, environment variables and resource limits. Checksums are allowed for internal provenance but are **not official end-user quality or performance metrics**. Do not present any previous paper's runtime numbers as a direct speed comparison against a different computer or thread count.

Example compact results table:

| Workflow / dataset | Time (s), mean ± SD | Peak RSS (MiB), mean/max | Mean SP | Coverage (%) | Reference P / R / F1 | Final MSA |
| --- | ---: | ---: | ---: | ---: | --- | --- |
| Original / short dataset | N/A | N/A | N/A | N/A | N/A | `short.fasta` |
| Native / ultralong dataset | N/A | N/A | N/A | N/A | N/A | `ultralong.fasta` |
| Native + rescue / divergent | N/A | N/A | N/A | N/A | N/A | `divergent.fasta` |

Populate this table only with measurements from real, valid, comparable runs. If some metrics are unavailable, state `N/A` and why; do not replace them with internal diagnostics. Keep failed runs and their error logs separately.

## 7. Interpretation and release checks

Before releasing a revision that changes the original MSA backend or native code, validate **both** compatibility and the extension. The V37 native multiscale suite passed 16/16 scenarios and 52/52 runs, but the combined source's original pipeline has not yet been shown to pass all of these checks after the backend migration:

1. Build the combined C++ executable with the pinned submodules.
2. Run the original doctest/CTest suite and **check the discovered test count**.
3. Run at least one original short-sequence alignment through the default external backend and `-p` compatibility mapping.
4. Run the center/reference and `--keep-length` smoke tests.
5. Run the native ultralong smoke test with all independent input sequences reconstructed correctly.
6. Run both usual and divergent ultralong benchmarks when evaluating the claimed extension, with SP, coverage and reference agreement as available.

A passing native multiscale suite and successful compilation **do not establish that the original HAlign-4 behavior was preserved**. Both capabilities are part of the final project and must be supported by their own evidence.

See [usage.md](usage.md) for the command-line interface and [install.md](install.md) for installing the original and ultralong dependencies.

<!-- DIVERGENT-BENCHMARK-2026-12-23 -->
## Divergent simulated-genome benchmark record (2026-12-23)

The [archived benchmark report](benchmarks/halign4_divergent_benchmarks_2026-12-23.md) and [machine-readable rebenchmark CSV](benchmarks/halign4_divergent_rebenchmark_2026-12-23.csv) record a four-thread, one-replicate re-run of **only the HAlign4 executable**, with previously stored Cactus MAFs and minimap2 PAFs used as immutable comparison references. The 2-primate (1 pair), 4-primate (6 pairs) and 5-mammal (10 pairs) datasets use direct, forward ACGT coordinate links. Full comparable minimap2 results are unavailable for the five mammals. Cactus/minimap2 were **not re-executed** during this rebenchmark.

Cactus F1 (consolidated HAlign4 -> opt-in 5D4E): **85.3314% -> 94.9026%** (2 primates), **85.7776% -> 95.7483%** (4 primates) and **4.4675% -> 5.3468%** (5 mammals). The consolidated binary and no-flag experimental binary both matched archived FASTA outputs in all three cases. A corrected Multiway path was tested in an **unmerged experimental worktree**, not included in this release branch. An external multireference MSA materializer gave **12.1362%** five-mammal F1, but is not a native C++ feature.

**Interpretation limits:** reference-based F1 measures inter-aligner agreement, not true Evolver homology; an elevated percentage of gap characters measures MSA sparsity, not error in indel penalties. Investigate missing pair links versus displaced coordinates, inversions and genome rearrangements before attributing causality. No new source-code behavior is claimed by this documentation-only record.
