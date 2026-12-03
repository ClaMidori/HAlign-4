# HAlign-4 usage (CLI)

This guide covers the command-line interface **as compiled from `feat/ultralong-consolidated`**. It separates the original HAlign-4 workflow from the opt-in native ultralong stream workflow validated in RC1.

```bash
./build/halign4 --help
./build/halign4 --version
```

Both `-i/--input` (a local FASTA file) and `-o/--output` are required for a normal alignment. Use a **new output path** for each run; in particular, experimental sidecars may reject pre-existing files.

## 1. Quick start: native ultralong stream

```bash
mkdir -p results
./build/halign4 \
  --ultralong-stream \
  -i input.fasta \
  -o results/aligned.fasta \
  --ultralong-report results/blocks.tsv
```

`--ultralong-stream` is an **experimental opt-in**, index-backed native MSA path that operates on local windows instead of requiring the entire input to be handled as one in-memory MSA. It is **not** activated by the default `halign4 -i ... -o ...` command.

## 2. Reproduce the RC1 Stage 4B advanced configuration

The validated 5 × 2 Mb and 5 × 5 Mb synthetic results used the following native options and environment variables. This **does not enable** the separate divergence-rescue experiment.

```bash
mkdir -p results

env \
  -u HALIGN4_5D4E_DIVERGENCE_RESCUE \
  -u HALIGN4_5D4R_LOCAL_ENABLE \
  -u HALIGN4_MACRO_FEEDBACK \
  -u HALIGN4_5D4Q_LOCAL_AUDIT \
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
    -i input.fasta \
    -o results/msa.fasta \
    --ultralong-report results/blocks.tsv
```

These variables are intentionally **independent opt-ins**, with configuration dependencies enforced by the native implementation. The additional mechanisms include:

| Switch / environment variable | Role |
| --- | --- |
| `--ultralong-stream` | Sparse-FASTA, window-native alignment path |
| `--ultralong-stream-rescue` | Conservative rescue of unresolved window/query homology |
| `--ultralong-rescue-work-cells 100000000` | Budget for estimated local alignment work; not a RAM limit |
| `HALIGN4_MACROSEGMENTS=1` | Macrosegment planning/diagnostics |
| `HALIGN4_VIRTUAL_MACROS=1` | Virtual, overlapping macrocontext planning |
| `HALIGN4_MACRO_BLOCK_FEEDBACK=1` | Block-level candidate recruitment based on accepted context evidence |
| `HALIGN4_LOCAL_CONSOLIDATE=1` | Stage 3 local consolidation |
| `HALIGN4_MULTIWAY_LOCAL_RECRUIT=1` | Stage 4B multiway local recruitment |
| `HALIGN4_SP_REPORT=1` | Opt-in native SP-quality JSON report |

Do not treat virtual macrocontexts as fixed physical 100-kb cuts. They provide adaptable overlapping planning context; the local native alignment remains bounded.

The RC1 runs used an external **6 GiB virtual-address-space limit** at execution time as an additional safeguard; this is **not** the same as the `--ultralong-rescue-work-cells` setting and is not an intrinsic guaranteed peak-RAM figure. See [tests](test.md).

### Generated files

With `-o results/msa.fasta`, `--ultralong-report results/blocks.tsv`, and the above environment, the validated runs produced:

| File | Content |
| --- | --- |
| `results/msa.fasta` | Aligned FASTA |
| `results/blocks.tsv` | Confidence/block report from `--ultralong-report` |
| `results/msa.fasta.sp.json` | Native SP report |
| `results/msa.fasta.macro.tsv` | Macrosegment report |
| `results/msa.fasta.virtual-macros.tsv` | Virtual macrocontext report |

Sidecar generation depends on enabled options. A successful run does **not** itself prove that all aligned columns represent correct biological homology.

## 3. Main CLI options

| Argument | Description / current contract |
| --- | --- |
| `-i, --input` | Required existing local FASTA input |
| `-o, --output` | Required output destination |
| `-w, --workdir` | Optional intermediate directory; default is a generated `./tmp-<random>` path |
| `--save-workdir` | Retain intermediate working files after successful completion |
| `-t, --thread` | Number of threads; default **8**, accepted range 1–100000 |
| `-c, --center-path` | Optional center/reference FASTA for applicable workflows |
| `-p, --msa-cmd` | `native`, `abpoa`, `mafft`, `clustalo`, or external command template |
| `--mode` | `legacy` (default), `direct`, or `auto` |
| `--keep-length` | Preserve the reference-length rule for applicable reference workflows; may remove columns |
| `--kmer-size` | Default 15, range 4–31 |
| `--kmer-window` | Default 10, in k-mers |
| `--cons-n` | Default 1000 |
| `--sketch-size` | Default 2000 |
| `--ultralong` | Separate experimental bounded native path, **not** the stream path |
| `--ultralong-stream` | Experimental index-backed window-native MSA |
| `--ultralong-stream-rescue` | Opt-in conservative rescue |
| `--ultralong-rescue-work-cells` | Estimated local work budget (0 disables the cap) |
| `--ultralong-report` | TSV block report; default is `<output>.blocks.tsv` |
| `--ultralong-max-local-bases` | Bounds local bases per sequence (1–12000) |
| `--ultralong-max-total-bases` | Bound described by the current CLI for the separate bounded mode; do not assume this defines the stream-mode dataset limit |
| `--ultralong-min-identity` | Minimum observed local reference/query identity, range 0–1 |

For exact constraints and newly added flags, consult the locally built `--help` output rather than relying on an older Conda package.

## 4. Legacy and other experimental paths

The historical HAlign-4 path remains the default:

```bash
./build/halign4 -i input.fasta -o legacy-aligned.fasta
```

Its behavior and external-tool requirements may differ from the stream workflow. To select an MSA backend where supported, use `-p` with a recognized keyword (such as `mafft`) or a custom external template containing `{input}` and `{output}` (and optionally `{thread}`). Custom commands are shell-executed, so use trusted inputs.

Other explicitly experimental CLI routes include `--homology-plan`, `--homology-extract`, `--homology-block-align`, `--anchored-insertions`, `--native-center`, `--soft-anchors`, and `--soft-anchor-recruit`. Some write diagnostic TSVs or directories rather than a global MSA; read `--help` for their individual prerequisites and limits. They were **not** part of the 5 × 2 Mb / 5 × 5 Mb RC1 reproduction tests.

### Divergence rescue is not part of the validated configuration

The auxiliary `halign4-divergence` launcher in this branch is a **temporary experimental facade**, not a general installation entry point. Its current source contains a fixed `build-stage4b/halign4` path. Do not assume that it will work with the normal `build/halign4` layout. The corresponding divergence-rescue path was **not validated** in the reported RC1 runs; leave it disabled when reproducing those results.

## 5. Interpreting results responsibly

The RC1 was reproduced **byte for byte** on two synthetic five-sequence cases, including MSA and sidecars. The 5 × 2 Mb output has 2,007,904 columns; the 5 × 5 Mb output has 5,016,118. Mean SP values of 38,982 and 86,757 respectively are FMAlign2-compatible *scoring conventions*, **not** measurements of FMAlign2 running on those inputs. Lower SP is better under that convention, but SP alone is insufficient to establish evolutionary homology.

The origin audit recorded **1,168** cross-origin pairs for the 2 Mb case and **4,252** for the 5 Mb case. The RC1 carries an explicit `CROSS_ORIGIN_MATCHES_REVIEW` limitation. Testing on real biological sequences and independent aligner baselines is still needed.

For concrete checksums, regression commands, and test status, see [test.md](test.md).
