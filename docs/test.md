# Testing, validation and benchmarking HAlign-4

HAlign-4 must retain its **original capability to align many shorter nucleotide sequences**, while extending its input range to **small collections of ultralong DNA sequences**, including more divergent cases with optional rescue. Testing therefore has **three complementary layers**:

1. **Original HAlign-4 unit and integration tests**, including the historical doctest/CTest suite and short-sequence examples.
2. **Native ultralong regression and validity tests**, covering the `--ultralong-stream` C++ route and its optional features.
3. **Comparative benchmarks**, using the same six user-facing result fields for both input regimes.

Passing an ultralong smoke test does **not** establish that the original short-sequence route still works; the original route must be tested independently, especially after external-backend changes.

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

Before releasing a revision that changes the original MSA backend or native code, validate **both** compatibility and the extension. The current post-cleanup native smoke passed, but the combined source's original pipeline has not yet been shown to pass all of these checks after the backend migration:

1. Build the combined C++ executable with the pinned submodules.
2. Run the original doctest/CTest suite and **check the discovered test count**.
3. Run at least one original short-sequence alignment through the default external backend and `-p` compatibility mapping.
4. Run the center/reference and `--keep-length` smoke tests.
5. Run the native ultralong smoke test with all independent input sequences reconstructed correctly.
6. Run both usual and divergent ultralong benchmarks when evaluating the claimed extension, with SP, coverage and reference agreement as available.

A passing native smoke test and successful compilation **do not establish that the original HAlign-4 behavior was preserved**. Both capabilities are part of the final project and must be supported by their own evidence.

See [usage.md](usage.md) for the command-line interface and [install.md](install.md) for installing the original and ultralong dependencies.
