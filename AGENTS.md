# Agent Guide: VITESS

## Build & Installation
- All core simulation logic is in `SRC/`.
- Build (Linux/MacOS): `cd SRC && make && make install`.
- Module binaries in `MODULES/` are git-ignored; build before running tests.
- C/C++ style: `.clang-format` (LLVM-based, 2-space indent, 120 columns).

## Testing & Verification
- Run a single module test: `./tests/test_modules.sh tests/module_tests/<name>`.
- Set `NO_DIFF=1` to skip the reference diff while iterating on a test.
- See `tests/README.md` for test structure, failure handling, and test development.

## Change guidelines
- Reuse existing code instead of duplicating it. When reviewing, flag added logic that duplicates something already present.
- A module addition or parameter change should be reflected in `WWW/`, `GUI/`, and `yaml/`. When reviewing, check whether the diff touches a module or its parameters and whether those directories were updated accordingly (match parameters by command-line prefix, names can differ).
- Small changes should match the surrounding code style; big changes and refactors should follow `.editorconfig` and `.clang-format`. When reviewing, judge formatting of large changes against these files rather than local inconsistency.

## Architecture & Execution
- A VITESS simulation is a sequential chain of modules: Source -> Component A -> Component B -> Detector.
- The root `Vitess` script starts the Tcl/Tk GUI (in `GUI/`); it is not the simulation engine. See `GUI/AGENTS.md` for GUI-specific guidance.
- The actual simulation is performed by individual module binaries located in `MODULES/`.
- Modules are orchestrated either by the GUI or via shell scripts.

## Simulation Scripts
- Simulation pipelines are shell scripts (e.g., in `tests/examples/` or `tests/module_tests/`).
- They chain module binaries from `MODULES/` together using the shell pipe `|`.
- Binaries in `MODULES/` often have platform-specific suffixes (e.g., `_Linux_x86_64`).
- Scripts typically aggregate temporary logs (`L*`) into a `result.txt` file in the experiment directory (`P`).

## Key Directories
- `SRC/`: core C/C++ source code.
- `SRC/ncrystal/` and `SRC/libkdsource/`: external projects. Do not modify them; read them only when working on interfaces to those projects.
- `MODULES/`: compiled binaries.
- `FILES/`: shared data files (moderators, sample files) used by examples and tests.
- `FILES/EXAMPLES/`: example instrument configurations.
- `WWW/`: web-based documentation and resources.

## Directories to ignore
- `GUI-Qt/`: Do not read or mention.

## YAML Module Definitions
- `yaml/` contains machine-readable definitions of the modules, organized by VITESS version.
- See `yaml/AGENTS.md` for YAML-specific guidance.

## Documentation Style
- Most markdown files (except `AGENTS.md`) are read by humans, so agents should not overuse formatting (e.g., excessive bolding, headings, or emphasis). Keep markdown plain and readable.
