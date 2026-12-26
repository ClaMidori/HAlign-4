# HAlign-4 usage: original multiple-sequence alignment and ultralong DNA

The same `halign4` executable supports **the original HAlign-4 workflow for large collections of shorter nucleotide sequences** and **an opt-in, native C++ workflow for a small number of ultralong DNA sequences**. These workflows have different backend, memory and parameter semantics. The original workflow remains available; using HAlign-4 for ultralong DNA does not require removing or replacing it.

Always consult the exact source build with `./build/halign4 --help` and `./build/halign4 --version`; some options differ from packaged upstream releases.

<!-- V37-RELEASE:BEGIN -->
## V37 native global 31-mer offsets

V37 adds global 31-mer offset candidate generation to the native ultralong
window planner. The change is in the native `--ultralong-stream` path and does
not replace the original many-short-sequence workflow.

When both `--ultralong-stream` and `--ultralong-stream-rescue` are selected,
global 31-mer offsets are **enabled by default**:

```bash
mkdir -p results

./build/halign4 \
  --ultralong-stream \
  --ultralong-stream-rescue \
  -t 8 \
  -i input.fasta \
  -o results/v37_aligned.fasta
```

The environment override is:

```bash
# Reproduce the V36 behavior with global offsets disabled
env HALIGN4_GLOBAL_OFFSETS_OPT_IN=0 ./build/halign4 \
  --ultralong-stream --ultralong-stream-rescue \
  -t 8 -i input.fasta -o results/v37_go31_off.fasta

# Explicitly enable global offsets in the rescue-enabled native route
env HALIGN4_GLOBAL_OFFSETS_OPT_IN=1 ./build/halign4 \
  --ultralong-stream --ultralong-stream-rescue \
  -t 8 -i input.fasta -o results/v37_go31_on.fasta
```

Without `--ultralong-stream-rescue`, the previous native behavior is preserved.
`HALIGN4_GLOBAL_OFFSETS_OPT_IN=0` is useful for controlled V36-versus-V37
comparisons; `=1` makes the intended setting explicit.

**What the 31-mer offsets mean:** exact global 31-mer matches are used to
propose candidate coordinate offsets for the window planner. They are
candidate evidence only. A seed or offset is not proof of homology, and the
downstream window/local-alignment checks remain necessary. Reverse-complement
hits are diagnostic only; the current linear MSA does not directly represent
inversions.

### V36-S1 refinement profile (optional)

The V36-S1 refinement remains available as a separately selected profile. In
V37, the following command combines V34 star realignment, V35 gate A and the
V36 S1 selector with the V37 GO31 default:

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
    -o results/v37_v36s1_go31.fasta
```

To reproduce the same V34/V35/V36 profile **without** the new GO31 behavior,
add `HALIGN4_GLOBAL_OFFSETS_OPT_IN=0` before the command. Do not overwrite
earlier benchmark outputs.

**Input policy:** the verified HAlign-4 biological pilot accepts `A/C/G/T/N`;
unsupported IUPAC ambiguity symbols in the original *E. coli* file required an
explicit IUPAC-to-`N` normalized input. Disclose the transformation and its
SHA-256; do not describe the original and normalized inputs as identical.

**What is scored:** a common post-hoc linear SP convention gives +1 for an
exact residue match, -1 for a mismatch, -1 for a residue-gap pair and 0 for
double gaps. This scorer is distinct from FMAlign2's native cost convention.
Pairwise-link agreement calculated in ungapped sequence coordinates measures
agreement **between aligners**, not true evolutionary homology.

The V37 release target is commit
`e6cc44c9c1a08240782bd51a70436b96215f41ae`.
A newly compiled binary is not automatically bit-identical to the frozen
benchmark executable: record its SHA-256 and rerun the relevant acceptance
checks before attributing archived results to it.
<!-- V37-RELEASE:END -->

## Choose your mode

| Input / purpose | Command route | Notes |
| --- | --- | --- |
| Many shorter, relatively similar DNA/RNA sequences | `halign4 -i ... -o ...` | Original HAlign-4 center/hierarchical alignment, with configurable external MSA backend |
| Shorter sequences with an explicit reference set | `-c reference.fasta`, optionally `--keep-length` | Original reference-aware workflow |
| Shorter sequences using a specific MSA backend | `-p abpoa`, `-p mafft`, `-p clustalo` or custom template | Backend applies to appropriate stages of the original workflow |
| Short DNA fitting a separately bounded direct route | `--mode direct` (or `auto`, when eligible) | Optional routing; not the ultralong stream route |
| A small set of multi-megabase DNA sequences | `--ultralong-stream` | Native 64-bit indexed/window-based alignment |
| Ultralong sequences with locally unresolved homology | `--ultralong-stream --ultralong-stream-rescue` | Conservative rescue; V37 global 31-mer offset candidates are enabled by default and can be disabled with `HALIGN4_GLOBAL_OFFSETS_OPT_IN=0` |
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

The **default external MSA backend** for the original/hierarchical pipeline in this `release/ultralong` source is the executable `abpoa`. The command configured in `include/config.hpp` is:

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

When `-w` is omitted, an automatically generated `./tmp-<random>` directory is typically used. The original workflow may create `data/`, `temp/`, or `result/` beneath its working directory. Use a **new or empty directory** for each run; some original configurations refuse to reuse non-empty directories. Without `--save-workdir`, the original path normally removes temporary files after successful completion. These original workdir flags are **not accepted** by `--ultralong-stream` in the `release/ultralong` dispatcher.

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

In V37, when `--ultralong-stream-rescue` is also selected, the planner
automatically uses global exact 31-mer matches to generate candidate coordinate
offsets. Set `HALIGN4_GLOBAL_OFFSETS_OPT_IN=0` to disable this addition or
`=1` to explicitly enable it. Without the rescue flag, the previous native
behavior is retained. These offsets guide candidate-window discovery; they do
not establish biological homology.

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

Do not combine `--ultralong-stream` with original-workflow `-p`, `-c`, `--keep-length`, `-w`, `--mode direct/auto` or other mutually exclusive diagnostic paths. In the current `release/ultralong` dispatcher, such combinations are rejected rather than silently routed through the original aligner.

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
| `HALIGN4_GLOBAL_OFFSETS_OPT_IN=0` | Disable V37 global 31-mer offset candidates in the rescue-enabled native stream route |
| `HALIGN4_GLOBAL_OFFSETS_OPT_IN=1` | Explicitly enable V37 global 31-mer offset candidates in the rescue-enabled native stream route |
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

### Global 31-mer offset candidates (V37)

This mechanism is separate from `HALIGN4_5D4E_DIVERGENCE_RESCUE`. It uses
global exact 31-mer matches to propose offsets for window planning; it does
not itself certify a homologous block or perform an inversion-aware alignment.
It is enabled by default only in the rescue-enabled native stream route.
For a controlled ablation, compare otherwise identical runs with
`HALIGN4_GLOBAL_OFFSETS_OPT_IN=0` and with the variable unset (default on).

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

<!-- DIVERGENT-BENCHMARK-2026-12-23 -->
## Experimental divergent rescue: reproducibility and limitations (2026-12)

For source builds of `release/ultralong` containing the 5D4E diagnostic, the conservative divergence-rescue experiment is **opt-in**, requires `--ultralong-stream-rescue`, and is **not** the default original or native ultralong workflow:

```bash
env HALIGN4_5D4E_DIVERGENCE_RESCUE=1 ./build/halign4 \
  --ultralong-stream --ultralong-stream-rescue \
  -t 4 -i divergent_input.fasta -o divergent_5d4e.aligned.fasta
```

Use a **new output path** for each run. The environment variable applies only to that process. For the consolidated baseline, leave `HALIGN4_5D4E_DIVERGENCE_RESCUE` unset. This mode has encouraging primate results, but poor agreement with Cactus on five highly divergent mammals; it is not universally validated for homology reconstruction.

**Multiway warning:** on this release code, activating `HALIGN4_MULTIWAY_LOCAL_RECRUIT=1` can lose previously accepted links even when no new proposal is accepted (observed 113,268 -> 20,126 on five-mammal data). A candidate-preservation fix exists **only** in the separate experimental worktree, and is **not merged here**. Do not treat the experimental Multiway configuration as a validated production workflow. Multi-reference MSA assembly reaching 12.14% F1 was performed **outside** the native executable and must not be advertised as a supported CLI option.

See [divergent benchmark evidence](benchmarks/halign4_divergent_benchmarks_2026-12-23.md), including limitations of the Cactus/minimap2 comparison.
