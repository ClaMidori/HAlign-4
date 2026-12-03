# Testing and validating HAlign-4

This document describes the **tests actually performed for the native ultralong consolidated RC1**, rather than implying that a unit-test suite is currently registered in CTest.

## 1. Current automated-test status

The consolidated top-level CMake build successfully compiled `halign4` in Release mode. However, the configuration used for RC1 reproduction reported:

```text
ctest --test-dir build -N
Total Tests: 0
```

Consequently, **a successful `ctest` invocation is not evidence that the native ultralong path was tested**. The earlier project documentation mentioned `test/run_tests.sh` and doctest; that is historical guidance, and its availability/execution has **not** been verified for this consolidated branch. Do not report those tests as passing without running them separately.

## 2. Build verification

```bash
git submodule update --init --recursive
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 2 --target halign4
./build/halign4 --help
ctest --test-dir build -N
```

The critical native dependency for the reproduced experiments is the forked abPOA revision `68d136426752d2988247362fa4c8edb77853b36b`. Confirm it using `git submodule status`.

## 3. What was validated

The frozen RC1 and the freshly compiled `feat/ultralong-consolidated` binary were compared in separate runs:

1. A small synthetic five-sequence smoke test (~6 kb each) using `--ultralong-stream` verified equal MSA row lengths, exact recovery of input DNA after gap removal, and **byte-identical MSA**.
2. The same small input was run with the complete Stage 4B advanced environment; its aligned FASTA was **byte-identical** between the two binaries.
3. The historical synthetic **5 × 2 Mb** and **5 × 5 Mb** input FASTAs were checksum-verified and rerun with the consolidated binary, the recorded RC1 options, and a separate output directory.
4. The new MSA FASTAs and all four associated output files (`blocks.tsv`, SP JSON, macro TSV, virtual macros TSV) were **byte-identical** to their RC1 reference outputs for **both** cases.

No changes to the implementation source or tests were necessary to obtain this parity. The Git working tree was clean after the checks.

## 4. Exact RC1 regression configuration

The validated advanced alignment command used the following native options:

```text
--ultralong-stream
--ultralong-stream-rescue
--ultralong-rescue-work-cells 100000000
```

With these environment variables set to `1`:

```text
HALIGN4_MACROSEGMENTS
HALIGN4_VIRTUAL_MACROS
HALIGN4_MACRO_BLOCK_FEEDBACK
HALIGN4_LOCAL_CONSOLIDATE
HALIGN4_MULTIWAY_LOCAL_RECRUIT
HALIGN4_SP_REPORT
```

The following separate opt-ins were **unset**, not evaluated:

```text
HALIGN4_5D4E_DIVERGENCE_RESCUE
HALIGN4_5D4R_LOCAL_ENABLE
HALIGN4_MACRO_FEEDBACK
HALIGN4_5D4Q_LOCAL_AUDIT
```

The historical runner also enforced a **6 GiB virtual-address-space ceiling** using `ulimit -v 6291456`. This is a run limit, not an established peak RSS for the complete process tree.

## 5. Reference inputs, outputs, and metrics

The full FASTAs are **not included** in the Git source checkout. To reproduce the benchmark, obtain the exact historical input files separately and compare their SHA-256 values before running. Never replace a reference result in place.

| Case | Input FASTA SHA-256 | Expected aligned FASTA SHA-256 |
| --- | --- | --- |
| `D_5x2M` | `8391ad6331304eddec3a82dbbb317b05d58a86209ac6d3015b9c36bd9a5e2bad` | `399cbff86c11b7a48616ec69945694b89c4693873a1e9367a6f8b830899713d1` |
| `E_5x5M` | `d1e0254fb1b44eefb9e4342e680d4a2c602e82894446c00c1de9c9418e07e6f7` | `897dbbb64aa029ecac637784a5e28e42a6392b5682b016b8836205692b6e0eea` |

| Historical RC1 metric | `D_5x2M` | `E_5x5M` |
| --- | ---: | ---: |
| Source length per sequence | 2,000,000 | 5,000,000 |
| MSA sequences | 5 | 5 |
| MSA columns | 2,007,904 | 5,016,118 |
| FMAlign2-compatible mean SP | 38,982 | 86,757 |
| Normalized SP | 0.0194142747860455 | 0.0172956457563399 |
| Paired residue pairs | 19,965,215 | 49,928,998 |
| Minimum pairwise coverage | 0.996611359546954 | 0.997648869431042 |
| Cross-origin aligned pairs | 1,168 | 4,252 |
| DNA integrity in original validation | PASS | PASS |

The original synthetic-ground-truth validation and independent scorer generated those metrics. Because the consolidated outputs are byte-identical, **output-derived metrics are reproduced**; the separate ground-truth validator was not rerun as part of the new branch test described here.

### Example regression run (existing reference files required)

From the repository root, set `CASE` to `D_5x2M` and rerun with `E_5x5M` after the first run has succeeded. This example uses the layout of the local validation archive; change `ROOT` if your external data are stored elsewhere.

```bash
set -euo pipefail
CASE=D_5x2M
ROOT="$HOME/halign4_megabase_scale"
INPUT="$ROOT/inputs/$CASE/input.fasta"
BASELINE="$ROOT/runs/$CASE"
BIN="$PWD/build/halign4"
RUN="$(mktemp -d "$HOME/halign4_regression_${CASE}.XXXXXX")"

case "$CASE" in
  D_5x2M)
    EXPECTED_INPUT="8391ad6331304eddec3a82dbbb317b05d58a86209ac6d3015b9c36bd9a5e2bad"
    EXPECTED_MSA="399cbff86c11b7a48616ec69945694b89c4693873a1e9367a6f8b830899713d1" ;;
  E_5x5M)
    EXPECTED_INPUT="d1e0254fb1b44eefb9e4342e680d4a2c602e82894446c00c1de9c9418e07e6f7"
    EXPECTED_MSA="897dbbb64aa029ecac637784a5e28e42a6392b5682b016b8836205692b6e0eea" ;;
  *) echo "Unknown case: $CASE" >&2; exit 1 ;;
esac

printf '%s  %s\n' "$EXPECTED_INPUT" "$INPUT" | sha256sum -c -

(
  ulimit -v 6291456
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
    "$BIN" \
      --ultralong-stream \
      --ultralong-stream-rescue \
      --ultralong-rescue-work-cells 100000000 \
      -i "$INPUT" \
      -o "$RUN/msa.fasta" \
      --ultralong-report "$RUN/blocks.tsv"
) > "$RUN/native.stdout" 2> "$RUN/native.stderr"

printf '%s  %s\n' "$EXPECTED_MSA" "$RUN/msa.fasta" | sha256sum -c -
cmp "$BASELINE/msa.fasta" "$RUN/msa.fasta"
cmp "$BASELINE/blocks.tsv" "$RUN/blocks.tsv"
cmp "$BASELINE/msa.fasta.sp.json" "$RUN/msa.fasta.sp.json"
cmp "$BASELINE/msa.fasta.macro.tsv" "$RUN/msa.fasta.macro.tsv"
cmp "$BASELINE/msa.fasta.virtual-macros.tsv" "$RUN/msa.fasta.virtual-macros.tsv"
echo "REGRESSION_PARITY=PASS CASE=$CASE RESULT=$RUN"
```

The command explicitly checks the case-specific SHA-256 for both input and output before reporting parity. The `cmp` checks require access to the original RC1 sidecars; the source checkout does not supply them. For portable regression evidence, archive the command configuration, input hashes, and result hashes with the run, without committing multi-megabase FASTAs to source control.

## 6. What these tests do not prove

- The experiment is **synthetic**. Real biological sequences, repeats, rearrangements, and unknown ancestral homology have not been independently validated at the same scale.
- The RC1 origin audit reports `CROSS_ORIGIN_MATCHES_REVIEW`: 1,168 and 4,252 cross-origin matches in the 2 Mb and 5 Mb cases respectively. Most of the 5 Mb events were near indels, but **31 were outside that category**. These findings remain open for biological review.
- SP scoring uses a convention compatible with FMAlign2; the reported SP numbers are **not** external FMAlign2 runtime/quality comparisons.
- The experimental divergence-rescue mode and unrelated legacy/other experimental CLI routes are **not covered** by the demonstrated parity checks.
- Historical timing and reported RSS require scope-aware measurement of the entire process tree before publication as performance benchmarks.
- `CTest` registration is not yet integrated for this native RC1 build. Continuous automated regression testing remains future work.

For usage details, see [usage.md](usage.md). For source setup, see [install.md](install.md).
