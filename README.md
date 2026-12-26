# HAlign-4: multiple sequence alignment from short to ultralong DNA

[![Downloads](https://anaconda.org/malab/halign4/badges/downloads.svg)](https://anaconda.org/malab/halign4)
[![License](https://anaconda.org/malab/halign4/badges/license.svg)](https://anaconda.org/malab/halign4)
[![Platforms](https://anaconda.org/malab/halign4/badges/platforms.svg)](https://anaconda.org/malab/halign4)

**HAlign-4** is a C++ multiple sequence alignment (MSA) project. Its original workflow was developed to align **large collections of relatively short, similar nucleotide sequences**. This repository preserves that workflow and extends the same application with a **native ultralong-DNA workflow** for a smaller number of sequences of multi-megabase length, including optional mechanisms to investigate more divergent regions.

**The objective of this fork is extension without regression:** retain the original HAlign-4 capability to align large numbers of shorter, similar nucleotide sequences, then add support for multiple ultralong sequences and, with separately selected rescue mechanisms, more divergent ultralong sequences. **Neither workflow replaces the other.** Both remain accessible through the same `halign4` executable and have different backend, resource, and parameter requirements. The release branch for the combined version is `release/ultralong`.

<!-- V37-RELEASE:BEGIN -->
## V37: native global 31-mer offset candidates

**Release target:** `release/ultralong`, commit
`e6cc44c9c1a08240782bd51a70436b96215f41ae`.
V37 adds global exact 31-mer offset candidate generation to the native
ultralong window planner. With `--ultralong-stream --ultralong-stream-rescue`,
the feature is enabled by default; `HALIGN4_GLOBAL_OFFSETS_OPT_IN=0` disables
it and `=1` explicitly enables it. Without the rescue flag, the prior native
behavior is preserved. The original many-short-sequence workflow remains a
separate route.

The V36-S1 refinement profile remains available. It can be combined with V37
GO31 by setting `HALIGN4_V34_STAR_REALIGN=1`,
`HALIGN4_V35_GATE_MODE=A` and `HALIGN4_V36_RC0=1`.

**Native multiscale regression:** the corrected V2 harness completed **16/16
scenarios and 52/52 runs**, covering synthetic inputs from 2 x 350 bases to
8 x 90 kb and oracle-backed ultralong inputs from 2 x 2 Mb to 8 x 2 Mb.
All runs preserved ungapped DNA; V37 with GO31 disabled matched the V36
baseline outputs, and V37 default matched the previously validated GO31
opt-in outputs. This validates the native stream path across the tested
lengths, not the original legacy short-sequence pipeline.

**E. coli low-similarity comparison:** across six sequence pairs, the refined
GO31 output had **98.985% aggregate exact-link agreement** with Cactus forward
links and recovered **78.563%** of those forward links. Cactus is an independent
aligner comparator, not biological ground truth. On the five-genome Evolver
mammals loci1 dataset, V37 default and explicit GO31-off produced identical
MSAs because the run found almost no unique 31-mer anchors; this is a useful
no-effect regression case, not evidence of biological accuracy.

See [usage](docs/usage.md) for configuration and ablations, [installation](docs/install.md)
for the pinned source build, and [tests](docs/test.md) for the complete scenario
matrix, per-pair Cactus results, performance samples and interpretation limits.
<!-- V37-RELEASE:END -->

## Fork date and upstream development

This project was forked from the original HAlign-4 repository on **March 4, 2026**. The codebase available at that time was intentionally retained as the baseline for developing and validating the ultralong-sequence extension. Continuously incorporating upstream changes alongside substantial algorithmic development would have added compatibility and regression risks, so keeping this research fork synchronized with every subsequent upstream release was outside the project's scope.

**The original HAlign-4 project has received updates since the fork.** Consequently, the original short-sequence MSA workflow preserved in this repository may not include all refinements, optimizations, or features introduced upstream after March 4, 2026. This is a deliberate baseline choice, **not** a claim that the short-sequence workflow in this fork is identical to the latest upstream version. Users interested primarily in the most recent development of the original short-sequence aligner should consult the [upstream HAlign-4 project](https://github.com/pinglu-zhang/HAlign-4) and compare its current version independently.

## Choose a workflow

| Workflow | Intended input | Entry point | Alignment backend |
| --- | --- | --- | --- |
| **Original HAlign-4** | Many shorter nucleotide sequences, including the original reference/center workflows | `halign4 -i input.fasta -o aligned.fasta` | Original hierarchical pipeline; the default external consensus/insertion MSA backend in this branch is `abpoa` |
| **Native ultralong DNA** | A small collection of long DNA sequences, including multi-megabase inputs | `halign4 --ultralong-stream -i input.fasta -o aligned.fasta` | Native, indexed/window-based C++ processing with the linked abPOA library |
| **Native ultralong DNA with additional homology rescue** | Ultralong DNA with unresolved or divergent homologous regions | `--ultralong-stream --ultralong-stream-rescue` | Conservative rescue plus V37 global 31-mer offset candidates by default; `HALIGN4_GLOBAL_OFFSETS_OPT_IN=0` disables GO31 |

The original HAlign-4 method uses a center/star-alignment strategy, Burrows–Wheeler Transform (BWT) indexing and wavefront alignment (WFA). The ultralong extension adds sparse/index-backed FASTA access, local window planning, evidence-guided homologous blocks, bounded native local alignment and global MSA assembly. Optional context and rescue mechanisms can be enabled individually. These are **two different input regimes and execution strategies**, not interchangeable aliases.

For highly divergent sequences, an aligned FASTA is **not proof of correct evolutionary homology**. Report SP together with coverage and, where available, reference-based precision/recall/F1.

## Documentation

- [Install both workflows and their dependencies](docs/install.md)
- [Original HAlign-4 and native ultralong usage, parameters and examples](docs/usage.md)
- [Original test suite, smoke tests and benchmark methodology](docs/test.md)

## Installation

### Original packaged HAlign-4

The original HAlign-4 distribution can be installed via Conda:

```bash
conda install -c malab halign4
halign4 --version
halign4 -h
```

**Important:** a packaged upstream build does not necessarily contain the native ultralong additions described here. To obtain **both workflows in one binary**, build this repository branch from source.

### Build the combined source version (Linux / WSL2)

```bash
git clone --branch release/ultralong --recurse-submodules \
  https://github.com/ClaMidori/HAlign-4.git
cd HAlign-4
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DHALIGN4_WITH_CURL=OFF
cmake --build build --parallel 2 --target halign4
./build/halign4 --help
```

Use the pinned submodules supplied by the branch. The default **original** workflow requires the external `abpoa` executable on `PATH`; the **native ultralong** workflow uses its linked C++ abPOA library and does not require that executable.

For the V37 GO31 implementation, verify `git rev-parse HEAD` reports
`e6cc44c9c1a08240782bd51a70436b96215f41ae`. See [installation](docs/install.md) for how to install optional MAFFT/Clustal Omega backends and how to check the original test suite.

## Quick start: original HAlign-4

For a small included example dataset (if present in the checkout):

```bash
./build/halign4 \
  -i test/data/mt1x.fasta.gz \
  -o original_aligned.fasta \
  -t 8
```

To use MAFFT for the original workflow's external MSA stage:

```bash
./build/halign4 \
  -i test/data/mt1x.fasta.gz \
  -o original_mafft.fasta \
  -p mafft -t 8
```

The original workflow also supports an explicit center/reference (`-c`), `--keep-length`, configurable k-mer/sketch parameters, a working directory (`-w`) and optional preservation of intermediates (`--save-workdir`). For example:

```bash
./build/halign4 \
  -i test/data/covid-test.fasta.gz \
  -c test/data/covid-ref.fasta.gz \
  -o covid_keep_length.fasta \
  --keep-length -t 8
```

`--keep-length` preserves reference-coordinate rules by potentially dropping alignment columns containing query insertions; this is a deliberate output policy. For full parameter semantics and examples (including MAFFT, Clustal Omega and external abPOA), see the [original workflow reference](docs/usage.md#original-halign-4-workflow).

## Quick start: native ultralong DNA

```bash
mkdir -p results
./build/halign4 \
  --ultralong-stream \
  -i long_sequences.fasta \
  -o results/ultralong_aligned.fasta \
  -t 8 \
  --ultralong-report results/blocks.tsv
```

For conservative rescue, V37 also enables global 31-mer offset candidates by
default. Set `HALIGN4_GLOBAL_OFFSETS_OPT_IN=0` to reproduce the previous
native behavior while keeping rescue enabled:

```bash
env HALIGN4_GLOBAL_OFFSETS_OPT_IN=0 ./build/halign4 \
  --ultralong-stream --ultralong-stream-rescue \
  -i long_sequences.fasta \
  -o results/ultralong_rescued_go31_off.fasta -t 8
```

For V37's default rescue-enabled mode (including global 31-mer offset candidates):

```bash
./build/halign4 \
  --ultralong-stream \
  --ultralong-stream-rescue \
  --ultralong-rescue-work-cells 100000000 \
  -i long_sequences.fasta \
  -o results/ultralong_rescued.fasta \
  -t 8
```

Additional C++ divergence rescue is opt-in, disabled by default and should be evaluated separately. The former Bash launcher is not needed; see [usage](docs/usage.md#divergent-ultralong-dna-and-optional-rescue).

## Testing both capabilities

The original upstream project includes a doctest/CTest suite under `test/` and example FASTAs under `test/data/`. Run its test helper on the combined branch:

```bash
cd test
./run_tests.sh -t Release -j 8
```

In addition, validate an end-to-end original alignment (including the new default external abPOA command), a center/`--keep-length` example, and at least one native ultralong alignment. The original suite and the ultralong regressions are **complementary**. Details are in [test.md](docs/test.md).

## Outputs and benchmark evaluation

The primary deliverable is the **aligned FASTA**. A complete run should be evaluated using the same six reporting fields for either workflow:

| Benchmark output | Recommended report |
| --- | --- |
| Processing time | Mean wall-clock seconds and standard deviation across three runs |
| Memory use | Peak RSS in MiB; mean and maximum across runs |
| Mean SP score | Defined scoring function, direction, scale and normalization |
| Alignment coverage | Mean pairwise aligned-residue coverage (%) |
| Reference agreement | Precision, recall and F1 when a compatible reference exists; otherwise N/A |
| Final alignment | FASTA and aligned-column count |

Validation checks (correct FASTA identifiers, rectangular MSA, source DNA reconstruction) are prerequisites to accepting a benchmark run. File checksums are optional internal provenance metadata, **not end-user alignment-quality metrics**. Compare the original and ultralong modes separately by input regime, and ensure cross-tool comparisons use the same input, hardware, thread policy and evaluator. See [testing and benchmarking](docs/test.md).

## Main source components

- `src/` and `include/`: original HAlign-4 implementation, shared alignment utilities and CLI configuration.
- `src/ultralong/` and `include/ultralong/`: native indexing, window planning, local homology, rescue and MSA assembly.
- `extern/abPOA/`: pinned abPOA library for native, in-process alignment.
- Wavefront alignment dependency and related native libraries: see [installation](docs/install.md).
- `test/`: original project test infrastructure and test datasets.

The legacy default MSA command is now `abpoa {input} -r 1 > {output}`. It directly invokes the external abPOA program and **no longer relies on Python chunking**. The external default's resource behavior may differ from earlier installations; do not route ultralong genomes through it.

## Citation

For the published HAlign-4 method, cite: *HAlign 4: a new strategy for rapidly aligning millions of sequences*, *Bioinformatics*, 40(12), btae718 (2024). https://doi.org/10.1093/bioinformatics/btae718

When reporting native ultralong results, also identify this fork/branch, source revision, execution flags, dataset and evaluation methodology. The original paper does not describe or validate the later ultralong additions.

<!-- DIVERGENT-BENCHMARK-2026-12-23 -->
## Divergent-DNA benchmarking (December 2026)

The native ultralong pipeline has been compared with cached Cactus and minimap2 coordinate links on simulated primate and mammal data. In a one-replicate, four-thread rebenchmark, HAlign4's **experimental, opt-in 5D4E rescue** increased F1 agreement versus Cactus from **85.33% to 94.90%** for two primates and **85.78% to 95.75%** for four primates. For five more divergent mammals, agreement increased only from **4.47% to 5.35%**. The five-mammal minimap2 comparison remains incomplete.

A separately materialized **Python multireference diagnostic** reached **12.14% F1** against direct Cactus links on five mammals, preserving the original coordinate links and input DNA. **This is not a feature of the release C++ executable.** The suggested connection between sparse alignments, gaps, reference choice and failed homology recovery is a **working hypothesis**, not a demonstrated gap-scoring defect. F1 here is agreement between aligners, **not** a ground-truth homology accuracy score.

For methods, per-variant data, checksums and caveats, see [divergent alignment benchmarks](docs/benchmarks/halign4_divergent_benchmarks_2026-12-23.md).
