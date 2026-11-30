# Agent Guide: VITESS

## Build & Installation
- **Core Build**: All core simulation logic is in `SRC`.
  - Linux/MacOS: `cd SRC && make && make install`
- **Dependencies**: Requires `Tcl/Tk 8.6` for the GUI and `LibGD 2.3` for live plotting.

## Testing & Verification
- **Example Tests**: Run `./tests/test_examples.sh` to verify end-to-end simulation pipelines.
- **Module Tests**: Run `./tests/test_modules.sh` to verify individual components.
- **Test Structure**: 
  - Tests are defined as `.sh` scripts (pipelines) within `tests/examples` or `tests/module_tests`.
  - Results are checked against `*_out-ref.dat` files; test scripts automatically handle diffing and error checking (e.g., searching for `ERROR:` or zero flux in `result.txt`).
- **Guide**: See `tests/README.md` for detailed instructions on handling test failures and developing new tests.

## Architecture & Execution
- **Pipeline Concept**: VITESS simulations are a sequential chain of modules (Source $\rightarrow$ Component A $\rightarrow$ Component B $\rightarrow$ Detector).
- **Execution**: 
  - The `Vitess` script at the root is the entry point for the **Tcl/Tk GUI**, not the simulation engine itself.
  - The actual simulation is performed by individual **module binaries** located in `/MODULES`.
  - These modules are orchestrated either by the GUI or via shell scripts.

## Simulation Scripts
- **Structure**: Simulation pipelines are implemented as shell scripts (e.g., in `tests/examples/` or `tests/module_tests/`).
- **Mechanism**: They chain module binaries from `/MODULES` together using the shell pipe `|`.
- **Binaries**: Binaries in `/MODULES` often have platform-specific suffixes (e.g., `_Linux_x86_64`).
- **Environment Variables**:
  - `V`: Path to the directory containing module binaries (defaults to `/tmp/vitess/MODULES` in many scripts).
  - `P`: Path to the experiment/instrument configuration directory.
  - `L`: Prefix for temporary log files used to pass data between modules and collect final results.
- **Results**: Scripts typically aggregate temporary logs (`L*`) into a `result.txt` file located in the experiment directory (`P`).

## GUI Implementations
- **Tcl/Tk**: Located in `/GUI`. The primary graphical user interface.
- **Python**: A separate Python package exists (external to this repo) as an alternative to the GUIs.

## Key Directories
- `/SRC`: Core C/C++ source code.
  - *Note*: Subdirectories under `/SRC` (e.g., `ncrystal`, `libkdsource`) contain external projects. Do not modify them; only read them when working on interfaces to those projects.
- `/MODULES`: Compiled binaries.
- `/tests`: Validation suites (examples and unit-like module tests).
- `/TOOLS`: Scripts for installation and maintenance.
- `/FILES/EXAMPLES`: Example instrument configurations.
- `/WWW`: Web-based documentation and resources.
