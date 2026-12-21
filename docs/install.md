# Installing HAlign-4: original and ultralong workflows

HAlign-4 provides **the original many-short-sequence alignment workflow** and, in the `release/ultralong` source branch, **a native C++ ultralong-DNA extension**. This guide covers the original installation route, a combined source build, the original workflow's optional external aligners, and the native extension's build dependencies.

<!-- V37-RELEASE:BEGIN -->
## V37 release branch and reproducible build

The current native-ultralong release target is the source branch
`release/ultralong`, at commit
`e6cc44c9c1a08240782bd51a70436b96215f41ae`.
Build from this exact source branch with its pinned submodules; the published
Conda package is a separate distribution and does not include this fork's
native ultralong additions.

```bash
git clone --branch release/ultralong --recurse-submodules \
  https://github.com/ClaMidori/HAlign-4.git
cd HAlign-4

git submodule sync --recursive
git submodule update --init --recursive
git rev-parse HEAD
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DHALIGN4_WITH_CURL=OFF
cmake --build build --parallel 2 --target halign4
./build/halign4 --help
sha256sum ./build/halign4
```

The V37 commit adds native global 31-mer offset candidate generation to the
ultralong window planner. When both `--ultralong-stream` and
`--ultralong-stream-rescue` are used, this feature is enabled by default.
Set `HALIGN4_GLOBAL_OFFSETS_OPT_IN=0` to disable it, or `=1` to explicitly
enable it. Without `--ultralong-stream-rescue`, the prior native behavior is
preserved. The offsets are candidate evidence for window planning, not
biological truth or a guarantee that a proposed region is homologous.

The V36-S1 refinement profile remains independently selectable with
`HALIGN4_V34_STAR_REALIGN=1`, `HALIGN4_V35_GATE_MODE=A` and
`HALIGN4_V36_RC0=1`; see [usage](usage.md). In V37, GO31 is on by default
within the rescue-enabled native stream route unless explicitly disabled.

The frozen V36-S1 binary SHA-256
`f84d5665c7a24d33a62974f38d2ac32b6c4dcb37a44a0b41a4526fafcf2fc78e`
is retained as a historical comparison reference, not as the expected hash
of a V37 build. The V37 validation was performed against commit
`e6cc44c9c1a08240782bd51a70436b96215f41ae`.
<!-- V37-RELEASE:END -->

## 1. Choose an installation

| Goal | Recommended installation | Capabilities |
| --- | --- | --- |
| Run the published original HAlign-4 distribution | Conda package | Original HAlign-4 functionality; package version determines exact CLI/backend |
| Run the original workflow **and** native ultralong DNA in one executable | Build `release/ultralong` from source | Both dispatch paths in this branch |

### Original HAlign-4 via Conda

```bash
conda install -c malab halign4
halign4 --version
halign4 -h
```

This command installs the published packaged distribution; **do not assume it contains the additions from this fork**. In particular, the new `--ultralong-stream` route must be verified via `--help` and normally requires the branch build below. The packaged distribution may use a **different default external MSA backend** from the `release/ultralong` source.

## 2. Build the combined C++ version (Linux / WSL2)

### Prerequisites

- Git and a build system (Make or Ninja).
- A C++20 compiler (GCC or Clang).
- **CMake 3.18+**, as declared in the archived `CMakeLists.txt` for the `release/ultralong` source. Use the version required by your exact checked-out revision if it differs.
- OpenMP and the corresponding compiler runtime/development files.
- Git submodules, including the branch-pinned **abPOA** native dependency and wavefront-alignment dependency.
- Optional, depending on build flags: zlib for compressed FASTA and libcurl for network input. Local FASTA is recommended for reproducible ultralong comparisons.

Typical Ubuntu / Debian prerequisites:

```bash
sudo apt-get update
sudo apt-get install -y \
  git build-essential cmake ninja-build zlib1g-dev
```

When enabling curl support, install the corresponding libcurl development package. Clang builds may need a separate OpenMP development package.

### Clone the release branch

```bash
git clone --branch release/ultralong --recurse-submodules \
  https://github.com/ClaMidori/HAlign-4.git
cd HAlign-4

git submodule status
```

If the repository is already cloned:

```bash
cd /path/to/HAlign-4
git branch --show-current
git submodule sync --recursive
git submodule update --init --recursive
git submodule status
```

Use the **Git-pinned abPOA fork/revision**, rather than replacing it with the latest upstream release. The consolidated development snapshot used the custom abPOA revision `68d136426752d2988247362fa4c8edb77853b36b`; verify the commit actually recorded by the branch you build. A different library revision can change compilation and alignment behavior.

### Configure and compile

```bash
cmake -S . -B build \
  -DCMAKE_BUILD_TYPE=Release \
  -DHALIGN4_WITH_CURL=OFF

cmake --build build --parallel 2 --target halign4

./build/halign4 --version
./build/halign4 --help
```

The binary is `build/halign4`. `--help` should display both original options (`-p`, `-c`, `--keep-length`, etc.) and the native `--ultralong-stream` flags. Verify the correct executable is being invoked, especially if a separate Conda package is installed in the same environment.

## 3. External MSA backends for the original HAlign-4 workflow

The **original** HAlign-4 workflow uses an external aligner to construct alignments of consensus/insertion sequences in applicable stages. These commands must be installed in the **same Linux or WSL2 environment** as the selected `halign4` binary.

### Default: external abPOA in this source branch

The `release/ultralong` branch maps its default legacy backend and `-p abpoa` to:

```text
abpoa {input} -r 1 > {output}
```

Install the abPOA **command-line executable** if absent. An example Conda installation is:

```bash
conda install -c conda-forge -c bioconda abpoa
```

Or use the package manager appropriate to your system. Verify:

```bash
command -v abpoa
abpoa -h
```

The `-p minipoa` keyword is kept in this source branch as a **compatibility alias mapped to external `abpoa`**, not a requirement to install a separate `minipoa` executable. Historical upstream versions may instead use the actual `minipoa` command by default; check `--help` and the version's backend template before comparing outputs or reproducing older studies.

**Behavioral distinction:** the previous Python fixed-10-kb-slicing wrapper has been removed. The external `abpoa` command now receives the complete FASTA passed to that MSA stage. This is suitable for the original shorter-sequence workflow subject to external abPOA resource limits, **not** a recommended method for whole multi-megabase ultralong inputs.

### Historical minipoa backend in the published original version

The **original published HAlign-4 installation instructions** also described `minipoa` as an external MSA program and documented its installation independently of MAFFT and Clustal Omega:

- Project: https://github.com/NCl3-lhd/minipoa
- Historical Conda-based installation, when the package is available in your channels:

```bash
conda install -c malab -c conda-forge -c bioconda minipoa
minipoa -h
```

- Alternatively, obtain and compile minipoa from its own repository, then add its executable directory to `PATH`.

**Important difference:** in **this `release/ultralong` branch**, `-p minipoa` is retained as a backward-compatible **keyword**, but it now resolves to the external **`abpoa`** command, not the `minipoa` executable. If you need the historical minipoa algorithm specifically, use an appropriate original HAlign-4 build or an explicitly verified external custom template. Historical minipoa timings and MSAs cannot automatically be attributed to the new abPOA backend.

### Optional MAFFT

```bash
conda install -c conda-forge -c bioconda mafft
mafft --version
```

Example selection: `-p mafft`.

### Optional Clustal Omega

```bash
conda install -c conda-forge -c bioconda clustalo
clustalo --version
```

Example selection: `-p clustalo`.

The original interface also supports trusted custom templates containing `{input}`, `{output}`, and optionally `{thread}`. External template commands may be executed via a shell. Do not pass untrusted paths or command fragments.

## 4. Native ultralong dependencies are separate

The **native `--ultralong-stream` route** uses the linked C++ abPOA library/submodule and does **not** call the external `abpoa`, MAFFT, Clustal Omega or Python chunking scripts.

This distinction matters for reproducibility:

| Dependency | Original workflow | Native ultralong workflow |
| --- | --- | --- |
| Main `halign4` C++ binary | Required | Required |
| Git-pinned abPOA library for this source build | Linked as part of project build | Used for bounded in-process local alignment |
| External `abpoa` executable | Required for this branch's **default** original backend | **Not required** |
| MAFFT / Clustal Omega | Optional, when selected via `-p` | Not used by the stream route |
| External Python chunking script | Not used in this branch | Not used |

The V37 native global 31-mer offset candidate generator is also compiled into
the same executable. It adds no external dependency or launcher. It is active
by default when `--ultralong-stream-rescue` is selected and can be disabled
with `HALIGN4_GLOBAL_OFFSETS_OPT_IN=0`. This candidate-generation mechanism is
distinct from the separately opted-in divergence-rescue flag described below.

The additional C++ divergence-rescue mechanism is compiled into the same native executable; it has no separate Bash launcher. Its environment flag is off by default and should only be used as a clearly labeled benchmark variant.

## 5. Original unit tests after installation

The original HAlign-4 source includes its own `test/` subproject with doctest/CTest and a `run_tests.sh` helper. Keep this path working in the combined repository:

```bash
cd test
./run_tests.sh -t Release -j 8
```

For optional performance tests and custom build directories, see [test.md](test.md). A top-level `ctest --test-dir build` reporting zero tests is *not* an original-suite pass.

## 6. Verify both workflows after installation

### Original short-sequence smoke test

```bash
test -f test/data/mt1x.fasta.gz
command -v abpoa
./build/halign4 -i test/data/mt1x.fasta.gz -o original_smoke.fasta -t 8
```

This must be run **after the backend-template migration** to establish that the original end-to-end workflow remains operational. A standalone `abpoa` smoke test by itself does not prove that the complete original HAlign-4 route works.

### Native ultralong smoke tests

Basic native route:

```bash
./build/halign4 --ultralong-stream \
  -i /path/to/small_multi_sequence_dna.fasta \
  -o native_smoke.fasta -t 8
```

V37 rescue-enabled route with global 31-mer offsets active by default:

```bash
./build/halign4 --ultralong-stream --ultralong-stream-rescue \
  -i /path/to/small_multi_sequence_dna.fasta \
  -o native_v37_go31_smoke.fasta -t 8
```

For the ablation, set `HALIGN4_GLOBAL_OFFSETS_OPT_IN=0` on the second command.

Use an actual FASTA path, a fresh output path, and validate the output. A successful build is not sufficient on its own. For the original doctest/CTest infrastructure and benchmark procedure, see [test.md](test.md).

## 7. Troubleshooting

**`build/` does not exist:** configure with `cmake -S . -B build -DCMAKE_BUILD_TYPE=Release` before calling `cmake --build build ...`.

**Submodule missing at CMake configuration:** run `git submodule sync --recursive` and `git submodule update --init --recursive`. Do not silently replace the pinned abPOA revision.

**External `msa_cmd template test failed` in original mode:** check `command -v abpoa` or the selected MAFFT/Clustal Omega command, required template placeholders, and permissions. The native stream path bypasses this external backend validation.

**Conda-installed `halign4` does not recognize ultralong flags:** verify you are calling `./build/halign4` from the `release/ultralong` checkout, not the packaged upstream binary.

**Global 31-mer offsets are not active:** they require the native
`--ultralong-stream --ultralong-stream-rescue` route. Check that
`HALIGN4_GLOBAL_OFFSETS_OPT_IN` is not set to `0`; use `=1` to explicitly
enable the candidate generator in the rescue-enabled route.

**Compressed example FASTA cannot be read:** verify zlib support in the build or decompress an input copy with `gzip -dc ... > input.fasta` and rerun with the decompressed file.

**No tests detected by `ctest --test-dir build`:** the original doctest/CTest suite may need to be configured under `test/`. Zero tests is not a passing suite. See [test.md](test.md).

**Insufficient memory on an ultralong input using original mode:** use `--ultralong-stream` instead. The original external backend and native ultralong workflow have different memory models.

## Next steps

- [Original and ultralong CLI examples](usage.md)
- [Unit tests, regressions and benchmark metrics](test.md)
- [Project overview](../README.md)
