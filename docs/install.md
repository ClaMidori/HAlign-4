# Install HAlign-4

This guide distinguishes the **published HAlign-4 distribution** from the **native ultralong research implementation** in `feat/ultralong-consolidated`. For the latter, **build this branch from source**.

## 1. Prerequisites (Linux / WSL2)

The top-level `CMakeLists.txt` requires **CMake 3.18 or later**, **C++20**, and **OpenMP**. The RC1 regression environment used CMake **3.28.3**, GCC **13.3.0**, and Linux/WSL2; that is a tested toolchain, not a universal minimum-version promise.

On Ubuntu/Debian, a typical setup is:

```bash
sudo apt-get update
sudo apt-get install -y \
  git build-essential cmake ninja-build \
  zlib1g-dev
```

- **Zlib:** discovered optionally by CMake; install it for compressed-input support where enabled.
- **libcurl:** optional (`HALIGN4_WITH_CURL=OFF` by default). When not linked, network downloads may rely on external `curl`/`wget`; **local FASTA input** is preferred for reproducible ultralong runs.
- **OpenMP:** required by CMake. GCC installations commonly supply it; for Clang, you may need the corresponding OpenMP development package.
- **Bundled native dependencies:** WFA2 and the Git-pinned abPOA submodule; the latter must be initialized.

## 2. Clone the consolidated branch and submodule

```bash
git clone --branch feat/ultralong-consolidated --recurse-submodules \
  https://github.com/ClaMidori/HAlign-4.git
cd HAlign-4

git submodule status
```

The committed `.gitmodules` points to `https://github.com/ClaMidori/abPOA.git`. The validated native dependency is the custom abPOA commit:

```text
68d136426752d2988247362fa4c8edb77853b36b
```

If a checkout was made without submodules, or after changing branches:

```bash
git submodule sync --recursive
git submodule update --init --recursive
```

Do **not** replace the pinned abPOA revision with upstream's latest commit during RC1 reproduction; its seven-line downstream change is part of the tested implementation.

## 3. Configure and compile

```bash
cmake -S . -B build \
  -DCMAKE_BUILD_TYPE=Release \
  -DHALIGN4_WITH_CURL=OFF

cmake --build build --parallel 2 --target halign4

./build/halign4 --version
./build/halign4 --help
```

`build/halign4` is the main executable. The project also exposes some independent native utility targets; building `halign4` alone is sufficient for the CLI examples in this documentation.

For a different compiler, provide `-DCMAKE_CXX_COMPILER=...` when configuring a **fresh** build directory. `HALIGN4_NATIVE_ARCH` is an optional tuning flag, **OFF by default**. Avoid machine-specific tuning when seeking portable binaries.

## 4. Running without an external MSA executable

The validated `--ultralong-stream` path uses local, in-process native alignment (with abPOA integrated through CMake). **MAFFT, Clustal Omega, and other external aligners are not prerequisites for the RC1 reproduction command.**

The older HAlign-4 workflow may use `-p/--msa-cmd`. In the current CLI, recognized keywords are:

```text
native | abpoa | mafft | clustalo
```

A custom command template requires `{input}` and `{output}`, with optional `{thread}`. The older documentation named `minipoa` as a built-in keyword, but it is **not listed in the current compiled CLI help**; do not rely on that mapping for this branch. When using external tools, install them in the same Linux/WSL environment as HAlign-4.

## 5. Common installation problems

**`abPOA submodule missing` at CMake configuration**

```bash
git submodule sync --recursive
git submodule update --init --recursive
```

Confirm the working tree is on `feat/ultralong-consolidated` and that `git submodule status` reports the pinned `68d1364...` commit without a leading `-`.

**`not our ref 68d1364...` when fetching abPOA**

This can happen if the checkout still uses the upstream abPOA remote rather than the consolidated branch's fork. Check `.gitmodules`, run `git submodule sync --recursive`, and retry the submodule update. Do not silently use another SHA.

**CMake cannot find OpenMP**

Install the matching OpenMP runtime/development package for your compiler, then reconfigure.

**`-p/--msa-cmd` cannot run its external tool**

Check that the command exists in the same environment and that a custom template uses the supported placeholders. This is normally irrelevant to the native `--ultralong-stream` workflow.

**No CTest tests are listed**

This is expected for the validated top-level configuration; see [validation and tests](test.md). A successful build does not itself demonstrate alignment correctness.

## 6. Next steps

- [Native ultralong and legacy usage](usage.md)
- [Validated regression methodology](test.md)
- [Project overview](../README.md)

> **Conda:** `conda install -c malab halign4` may install the published HAlign-4 distribution, but it should not be assumed to contain this fork's experimental native ultralong implementation.
