# HAlign-4

[![Downloads](https://anaconda.org/malab/halign4/badges/downloads.svg)](https://anaconda.org/malab/halign4)
[![License](https://anaconda.org/malab/halign4/badges/license.svg)](https://anaconda.org/malab/halign4)
[![Platforms](https://anaconda.org/malab/halign4/badges/platforms.svg)](https://anaconda.org/malab/halign4)

**HAlign-4** is a multiple sequence alignment (MSA) project. The original HAlign-4 method is described in [*HAlign 4: a new strategy for rapidly aligning millions of sequences*](https://doi.org/10.1093/bioinformatics/btae718) (*Bioinformatics*, 2024).

This repository's **`feat/ultralong-consolidated`** branch additionally contains an **experimental native C++ alignment path for a small number of ultralong DNA sequences**. It uses sparse, index-backed FASTA access, bounded local alignment, homology-block assembly, optional virtual macrocontexts, local consolidation, and multiway recruitment. These features are opt-in; the existing legacy path remains available.

> **Status: RC1 reproduced, not a general production release.** On the validated Linux/WSL2 environment, the consolidated source built successfully and reproduced the frozen RC1's *exact* MSA and associated reports for synthetic inputs of **5 × 2 Mb** and **5 × 5 Mb**. This does not establish optimal biological homology, universal input compatibility, or performance on real genomes. The divergence-rescue experiment was not part of these validations.

## Documentation

- [Installation and source build](docs/install.md)
- [CLI usage and ultralong configuration](docs/usage.md)
- [Validation and regression tests](docs/test.md)

## Build the consolidated native version

Requirements: Linux or WSL2, CMake, a C++20 compiler, OpenMP, and Git. The version-pinned abPOA dependency is supplied as a submodule through the project's fork.

```bash
git clone --branch feat/ultralong-consolidated --recurse-submodules \
  https://github.com/ClaMidori/HAlign-4.git
cd HAlign-4
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 2 --target halign4
./build/halign4 --help
```

If you already cloned the repository, use `git submodule update --init --recursive` after switching to this branch. See [installation](docs/install.md) for troubleshooting.

### Quick start: native ultralong stream mode

Provide a **local multi-record DNA FASTA** as `input.fasta` and create a new output directory:

```bash
mkdir -p results
./build/halign4 \
  --ultralong-stream \
  -i input.fasta \
  -o results/aligned.fasta \
  --ultralong-report results/blocks.tsv
```

The RC1-validated *advanced* configuration additionally enables stream rescue, macrocontexts, Stage 3 local consolidation, multiway recruitment, and an SP report. The full, exact command is in [usage](docs/usage.md). These options are not enabled by default.

For the original/legacy workflow, omit `--ultralong-stream`. The `-p/--msa-cmd` option accepts `native`, `abpoa`, `mafft`, `clustalo`, or an external command template in this branch. External MSA tools are not required for the validated in-process native ultralong command.

**Conda note:** `conda install -c malab halign4` is an installation route for the published HAlign-4 distribution; it is **not** a substitute for building this experimental branch and does not establish the presence of its ultralong features.

## Reproduced RC1 results

The consolidated binary reproduced the historical RC1 alignment outputs **byte for byte**, including `blocks.tsv`, the native SP JSON, macrosegment TSV, and virtual-macrocontext TSV for each case.

| Synthetic case | MSA columns | FMAlign2-compatible average SP (lower is better) | Minimum pairwise aligned-residue coverage | MSA SHA-256 |
| --- | ---: | ---: | ---: | --- |
| 5 × 2 Mb | 2,007,904 | 38,982 | 99.661% | `399cbff86c11b7a48616ec69945694b89c4693873a1e9367a6f8b830899713d1` |
| 5 × 5 Mb | 5,016,118 | 86,757 | 99.765% | `897dbbb64aa029ecac637784a5e28e42a6392b5682b016b8836205692b6e0eea` |

The recorded synthetic-ground-truth audit still flagged **1,168** cross-origin aligned pairs in the 2 Mb case and **4,252** in the 5 Mb case (of which **4,221** were near indels). Reproducing the RC1 also reproduces these limitations. The SP measure alone does not prove orthology or correct evolutionary homology.

The original input FASTAs, full alignment outputs, and independent scoring/ground-truth pipeline are **not bundled** with this source branch. See [tests](docs/test.md) for the exact input checksums, configuration, and reproducibility requirements. Timing and peak RSS measurements from the historical experiments should not be treated as verified end-to-end process-tree measurements.

## Scope and limitations

- **Validated scope:** five synthetic DNA sequences at 2 and 5 Mb per sequence, using the specified Stage 4B configuration on Linux/WSL2. Other sizes, counts, divergence patterns, biological datasets, and systems require independent evaluation.
- **Experimental opt-ins:** `--ultralong-stream`, the rescue work-cell budget, virtual macrocontext planning, macro block feedback, local consolidation, and multiway local recruitment.
- **Not covered:** proof of biologically optimal homology, real-genome benchmarking, an independent head-to-head FMAlign2 benchmark, or validation of the separate divergence-rescue path.
- **Tests:** this consolidated CMake build currently registers **zero CTest tests**; the successful validations were externally executed end-to-end regression runs, not CTest results.

## Citation

If your work uses the original HAlign-4 method, cite:

*HAlign 4: a new strategy for rapidly aligning millions of sequences.* *Bioinformatics* **40**(12), btae718 (2024). https://doi.org/10.1093/bioinformatics/btae718

Describe and identify the experimental ultralong branch separately when reporting results obtained with this implementation.
