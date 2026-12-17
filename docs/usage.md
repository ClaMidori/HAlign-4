# HAlign-4 usage: original multiple-sequence alignment and ultralong DNA

The same `halign4` executable supports **the original HAlign-4 workflow for large collections of shorter nucleotide sequences** and **an opt-in, native C++ workflow for a small number of ultralong DNA sequences**. These workflows have different backend, memory and parameter semantics. The original workflow remains available; using HAlign-4 for ultralong DNA does not require removing or replacing it.

Always consult the exact source build with `./build/halign4 --help` and `./build/halign4 --version`; some options differ from packaged upstream releases.

<!-- V36-S1-RELEASE:BEGIN -->
## Final V36-S1 configuration (opt-in)

The final V36 implementation is the native S1 rethreading selector, bounded to
five accepted changes and selected without biological-truth/oracle input.
Default/legacy and V35-only execution are preserved when V36 is disabled.

```bash
mkdir -p results

env -u HALIGN4_ULTRALONG_CONSERVATIVE_REFINE \
  HALIGN4_V34_STAR_REALIGN=1 \
  HALIGN4_V35_GATE_MODE=A \
  HALIGN4_V36_RC0=1 \
  ./build/halign4 \
    --ultralong-stream \
    --ultralong-stream-rescue \
    -t 8 \
    -i input.fasta \
    -o results/v36_aligned.fasta
```

`HALIGN4_V36_RC0=1` is **not** the default; `HALIGN4_V35_GATE_MODE=A`
selects the V35-A baseline, and `HALIGN4_V34_STAR_REALIGN=1` enables the
V34 step used by the evaluated configuration. Keep the separate
`HALIGN4_ULTRALONG_CONSERVATIVE_REFINE` opt-in unset for equivalence with the
frozen V36 reference. Do not write over earlier benchmark output files.

**Input policy:** the verified HAlign-4 biological pilot accepts `A/C/G/T/N`;
unsupported IUPAC ambiguity symbols in the original *E. coli* file required an
explicit IUPAC-to-`N` normalized input. Disclose the transformation and its
SHA-256; do not describe the original and normalized inputs as identical.

**What is scored:** a common post-hoc linear SP convention gives +1 for an
exact residue match, -1 for a mismatch, -1 for a residue-gap pair and 0 for
double gaps. This scorer is distinct from FMAlign2's native cost convention.
Pairwise-link agreement calculated in ungapped sequence coordinates measures
agreement **between aligners**, not true evolutionary homology.

The tested binary and detailed commands are archived outside the source tree.
A newly compiled release binary is not automatically bit-identical to the
frozen benchmark binary: record its SHA-256 and run release acceptance checks
before attributing the published benchmark results to it.
<!-- V36-S1-RELEASE:END -->

## Choose your mode

| Input / purpose | Command route | Notes |
| --- | --- | --- |
| Many shorter, relatively similar DNA/RNA sequences | `halign4 -i ... -o ...` | Original HAlign-4 center/hierarchical alignment, with configurable external MSA backend |
| Shorter sequences with an explicit reference set | `-c reference.fasta`, optionally `--keep-length` | Original reference-aware workflow |
| Shorter sequences using a specific MSA backend | `-p abpoa`, `-p mafft`, `-p clustalo` or custom template | Backend applies to appropriate stages of the original workflow |
| Short DNA fitting a separately bounded direct route | `--mode direct` (or `auto`, when eligible) | Optional routing; not the ultralong stream route |
| A small set of multi-megabase DNA sequences | `--ultralong-stream` | Native 64-bit indexed/window-based alignment |
| Ultralong sequences with locally unresolved homology | `--ultralong-stream --ultralong-stream-rescue` | Conservative, opt-in native rescue |
| Investigating additional divergent homology | `HALIGN4_5D4E_DIVERGENCE_RESCUE=1` plus both stream flags | Separate opt-in that requires independent biological validation |

## Original HAlign-4 workflow

This is the default route when `--ultralong-stream` and other standalone experimental modes are not selected. It retains the published HAlign-4 problem setting: aligning many relatively short sequences, using center selection, indexing and pairwise alignment, then constructing an MSA. The original HAlign-4 method combines BWT indexing with wavefront alignment and scalable center/star alignment. Its intended scale is **many relatively similar sequences**, including hundreds to millions of reads, rather than necessarily very long individual reads. The original publication evaluates short-genome and viral datasets. The separate ultralong route addresses a different dimension of scale: the **length of each input sequence**.

### Basic input and output

```bash
./build/halign4 \
  -i test/data/mt1x.fasta.gz \
  -o mt1x.out.fasta
```

`-i, --input` requires an existing FASTA (including `.gz` when supported by the compiled build). `-o, --output` specifies the resulting aligned FASTA. The sample file is part of the original repository's `test/data/` directory; check it exists before running. `-w, --workdir` can specify an intermediate work directory; otherwise the program may create a temporary directory automatically.

The **default external MSA backend** for the original/hierarchical pipeline in this consolidated source is now the executable `abpoa`. The command configured in `include/config.hpp` is:

```text
abpoa {input} -r 1 > {output}
```

This backend is invoked on the data provided to it by the original workflow. It no longer performs fixed-coordinate Python chunking. Ensure `command -v abpoa` succeeds before running the default original command. The **linked** abPOA library used in the native ultralong path is a different dependency; see [installation](install.md).

### Choose an original-workflow MSA backend (`-p`)

```bash
# Default external abPOA, stated explicitly
./build/halign4 -i test/data/mt1x.fasta.gz -o short_abpoa.fasta -p abpoa -t 8

# MAFFT, if installed
./build/halign4 -i test/data/mt1x.fasta.gz -o short_mafft.fasta -p mafft -t 8

# Clustal Omega, if installed
./build/halign4 -i test/data/mt1x.fasta.gz -o short_clustalo.fasta -p clustalo -t 8
```

Supported mappings in this branch:

| `-p` value | Result |
| --- | --- |
| `abpoa` | External `abpoa {input} -r 1 > {output}` |
| `minipoa` | **Compatibility alias for external `abpoa`** in this branch; it does not invoke the historical minipoa executable |
| `mafft` | `mafft --thread {thread} --auto {input} > {output}` |
| `clustalo` | `clustalo -i {input} -o {output} --threads {thread}` |
| `native` | In-process native backend **where supported by the bounded/legacy routing**, not an alias for ultralong stream |
| Custom template | Trusted shell command containing `{input}` and `{output}`, with optional `{thread}` |

Custom example:

```bash
./build/halign4 -i short.fasta -o custom.fasta \
  -p 'mafft --thread {thread} --auto {input} > {output}'
```

The original pathway may test an external command during parameter validation and fail if the selected tool is unavailable or its template is invalid. Command templates are shell-executed; only use trusted paths and arguments.

### Set reference / center sequences (`-c`) and preserve coordinates

The original workflow can accept a reference/center FASTA:

```bash
./build/halign4 \
  -i test/data/covid-test.fasta.gz \
  -c test/data/covid-ref.fasta.gz \
  -o covid_reference_aligned.fasta \
  -t 8
```

The original sample `covid-ref.fasta.gz` contains a reference set including the Wuhan SARS-CoV-2 reference; `covid-test.fasta.gz` contains example query sequences. Paths should be checked in the current checkout.

When the workflow supports `--keep-length`, it removes columns that would introduce insertions relative to the supplied reference sequences:

```bash
./build/halign4 \
  -i test/data/covid-test.fasta.gz \
  -c test/data/covid-ref.fasta.gz \
  -o covid_keep_length.fasta \
  --keep-length -t 8
```

**Important:** `--keep-length` is about the coordinate system of the reference sequence(s) supplied with `-c`. It can **discard columns**, including query insertions. Therefore, raw query-DNA reconstruction is not an appropriate unconditional validation rule for these outputs; report the length-preservation/column-filtering policy. Without `--keep-length`, gaps may be added to the reference to represent insertions.

### Understanding `--keep-length` with an example

Suppose the center FASTA (`-c`) contains two 6-base reference sequences, and the query has a one-base insertion:

```text
Reference 1: ACGTAC
Reference 2: ACGCAC
Query:       ACGTTAC
```

One possible MSA without reference-length preservation is:

```text
Reference 1: ACGT-AC
Reference 2: ACGC-AC
Query:       ACGTTAC
```

Here all rows have seven columns, with a gap in both references to represent a query insertion. With `--keep-length`, that insertion column can be discarded:

```text
Reference 1: ACGTAC
Reference 2: ACGCAC
Query:       ACGTAC
```

This keeps the references free of inserted-gap columns but **removes one query base from the reported alignment**. The toy alignment is illustrative, not the guaranteed output for these exact sequences; the method's selected backend and scoring model determine actual alignment columns. In a biological analysis, do not use this option if the omitted query-insertion columns are themselves the target of study.

### Work directories and intermediate files

```bash
./build/halign4 \
  -i test/data/mt1x.fasta.gz \
  -o short_with_workdir.fasta \
  -w short_workdir \
  --save-workdir -t 8
```

When `-w` is omitted, an automatically generated `./tmp-<random>` directory is typically used. The original workflow may create `data/`, `temp/`, or `result/` beneath its working directory. Use a **new or empty directory** for each run; some original configurations refuse to reuse non-empty directories. Without `--save-workdir`, the original path normally removes temporary files after successful completion. These original workdir flags are **not accepted** by `--ultralong-stream` in the consolidated dispatcher.

### Original CLI parameter reference

| Flag | Role / documented default |
| --- | --- |
| `-i, --input` | Required nucleotide FASTA path |
| `-o, --output` | Required aligned FASTA output path |
| `-v, --version`, `-h, --help` | Version/help |
| `-t, --thread` | Thread count; the recorded consolidated `--help` shows default `8` (historical distributions may differ); accepted CLI range `1..100000` |
| `-w, --workdir` | Intermediate working directory (automatically created when omitted) |
| `--save-workdir` | Preserve intermediate files rather than removing them after completion |
| `-p, --msa-cmd` | External alignment method or custom template (see above) |
| `-c, --center-path` | Explicit center/reference FASTA |
| `--keep-length` | Preserve reference coordinate-length rules by dropping incompatible columns |
| `--kmer-size` | Minimizer k-mer size (recorded default `15`, range `4..31`) |
| `--kmer-window` | Minimizer window size (recorded default `10` k-mers) |
| `--cons-n` | Number of sequences selected for the consensus stage (recorded default `1000`) |
| `--sketch-size` | Mash/MinHash sketch size (recorded default `2000`) |
| `--mode` | `legacy` (default), `direct`, or eligible bounded `auto` routing; check current CLI limits |

Original-compatible examples in this branch use both the published `test/data/mt1x.fasta.gz` input and the paired `test/data/covid-ref.fasta.gz` / `test/data/covid-test.fasta.gz` reference workflow. Check that these files exist in your checkout; packaged installations may not include example datasets.

Some separate opt-in diagnostics/routing features such as `--homology-plan`, `--homology-extract`, `--anchored-insertions`, `--native-center` and `--soft-anchors` may emit **reports instead of a complete MSA** and have strict size limits. Consult the compiled `--help`; do not assume these are part of the original default or native ultralong benchmark.

## Native ultralong-DNA workflow

`--ultralong-stream` explicitly selects native out-of-core/index-backed processing **before** the original workdir/preprocessing/external-backend dispatch. This route uses 64-bit FASTA access, reference/query window planning, local homology evidence, in-process alignment with the linked abPOA library and global MSA assembly. It targets **few, very long** DNA sequences rather than the original many-short-sequence regime.

### Basic native command

```bash
mkdir -p results
./build/halign4 \
  --ultralong-stream \
  -t 8 \
  -i ultralong.fasta \
  -o results/ultralong_msa.fasta \
  --ultralong-report results/blocks.tsv
```

Do not combine `--ultralong-stream` with original-workflow `-p`, `-c`, `--keep-length`, `-w`, `--mode direct/auto` or other mutually exclusive diagnostic paths. In the current consolidated dispatcher, such combinations are rejected rather than silently routed through the original aligner.

### Advanced native configuration

The following opt-ins expose conservative local rescue, macrosegment/context planning, local consolidation, multiway recruitment and an SP report:

```bash
mkdir -p results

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
    -t 8 \
    -i ultralong.fasta \
    -o results/ultralong_advanced.fasta \
    --ultralong-report results/advanced_blocks.tsv
```

| Option / variable | Function |
| --- | --- |
| `--ultralong-stream` | Indexed/windowed native multiple-alignment route |
| `--ultralong-stream-rescue` | Conservative opt-in recovery of unresolved local homology |
| `--ultralong-rescue-work-cells` | Estimated local computational-work budget, **not** a physical RAM cap |
| `--ultralong-max-local-bases` | Local bases-per-sequence budget |
| `--ultralong-min-identity` | Minimum observed local reference/query identity |
| `--ultralong-max-total-bases` | Mode-dependent input limit; the streamed route has a separate default from the bounded route |
| `HALIGN4_MACROSEGMENTS=1` | Macrosegment context/planning |
| `HALIGN4_VIRTUAL_MACROS=1` | Virtual overlapping macrocontexts |
| `HALIGN4_MACRO_BLOCK_FEEDBACK=1` | Block-evidence feedback |
| `HALIGN4_LOCAL_CONSOLIDATE=1` | Local consolidation |
| `HALIGN4_MULTIWAY_LOCAL_RECRUIT=1` | Multiway local recruitment |
| `HALIGN4_SP_REPORT=1` | Produce SP-related JSON output |
| `--ultralong-report` | Block-level TSV report path |

The separate `--ultralong` option is a bounded, memory-resident native route, **not a synonym** for `--ultralong-stream`. Check the locally compiled `--help` for exact bounds and dependencies.

### Divergent ultralong DNA and optional rescue

For divergent datasets, first run the native `--ultralong-stream` and conservatively enable `--ultralong-stream-rescue` when attempting to recover unsupported regions. The C++ source also includes an **additional, separately opted-in divergence-rescue** mechanism:

```bash
env HALIGN4_5D4E_DIVERGENCE_RESCUE=1 \
  ./build/halign4 \
    --ultralong-stream \
    --ultralong-stream-rescue \
    -t 8 -i divergent_ultralong.fasta \
    -o results/divergent_rescue.fasta
```

This second mechanism is **not enabled by default** and is not established as universally more biologically accurate. Evaluate it as a distinct benchmark configuration, reporting coverage **and** reference-based accuracy where available. It is called through the main C++ executable; no separate shell launcher is required.

### Native output files

| File | Role |
| --- | --- |
| `aligned.fasta` | Final, rectangular MSA (primary scientific result) |
| Path given by `--ultralong-report` | Block-level evidence/diagnostic TSV |
| `aligned.fasta.sp.json` | SP-related JSON sidecar when requested |
| Additional optional TSV reports | Macrosegment/context diagnostics, depending on enabled features |

A single native alignment run does **not** compute all three-run benchmark means, physical memory for the whole process tree, or reference F1. Use an independent benchmark runner for those measurements.

## Metrics, interpretation and validation

For **both original and ultralong modes**, report processing time, peak RSS, mean SP, pairwise aligned-residue coverage, optional reference-based precision/recall/F1 and the final FASTA plus alignment-column count. Report the scoring scheme and normalization with SP. Reference agreement against another aligner measures **agreement**, not necessarily biological truth.

Before accepting any benchmark output, validate the expected IDs and a rectangular MSA. When the mode should retain all input bases, remove gaps and compare against the effective input DNA. For original `--keep-length` runs, account for deliberately dropped insertion columns. Hashes can be retained internally for provenance, but are **not** user-facing quality metrics. See [test.md](test.md) for the original test suite and the shared evaluation protocol.

## Troubleshooting

- **External MSA self-test fails in original mode:** verify `command -v abpoa` (or MAFFT/Clustal Omega), inspect the command template and ensure tools run in the same Linux/WSL environment as HAlign-4.
- **Input or output collision:** provide a new path and a clean work directory for each run; preserve previous outputs.
- **Missing abPOA Git submodule during native build:** see [install.md](install.md). A standalone `abpoa` executable cannot replace the pinned C++ library.
- **Very long input runs out of memory under the original backend:** switch to `--ultralong-stream` rather than feeding multi-megabase FASTA to external abPOA.
- **`--keep-length` loses query insertions:** expected possible consequence of the reference-length policy, not necessarily a broken FASTA.
- **Unresolved divergent regions:** compare SP and coverage; only classify reference-based accuracy where biological homology truth exists.
