# Automated Tests

This directory contains tools to verify the correctness of the VITESS simulation engine.

## Module Tests

The `test_modules.sh` script verifies individual simulation components. Each test case is located in a subdirectory within `tests/module_tests/`.

### Execution Flow
For each test case, the script performs the following steps:
1. Execution: Runs every executable shell script (`*.sh`) in the subdirectory.
2. Exit Code: Verifies that the script exits with a status code of 0.
3. Log Inspection: Checks the pipeline log for errors.
4. Output Validation: For tests not using the compare module:
   - It looks for reference files ending in `_out-ref.dat`.
   - It compares these against the corresponding output files ending in `_out.dat`.

### Handling Test Failures
These tests are designed to detect changes in module behavior. If a test fails, determine if it is due to a regression (bug) or an intentional change in physics/logic.
- If it is a bug: Fix the code.
- If the change is intentional: Update the reference file (`_out-ref.dat`) to reflect the new correct behavior.

### Floating Point Differences
Differences in floating-point optimizations across different CPU architectures can sometimes cause tests to fail. To minimize this, use a debug build:
```sh
cd SRC
make clean
make install DEBUG=2
```

## Developing Module Tests

To maintain a clean repository:
- Commit: Add all files required to run the tests and any scripts used to generate input data to Git.
- Ignore: Do not commit raw output files to Git.
- Naming: Output files should end with `_out.dat` or be explicitly listed in `.gitignore`.

### Updating to the New Test Format (Compare Module)
The shell scripts are already using the new compare module where applicable.
Many `.gui` files are not updated, because that is a manual process.
If you are updating an old test to use the compare module:
1. Run the test case to verify current behavior.
2. Recreate the reference file in exponential format.
3. Rename the reference file so it is no longer picked up by the `test_modules.sh` automated diff (avoid the `_out-ref.dat` suffix).
4. Add the Compare module in the GUI (recommended max relative error: 1e-5).
5. Change the Writeout module format to exponential to facilitate manual analysis of failures.

## Example Tests

The `test_examples.sh` script executes full instrument pipelines found in the `FILES/EXAMPLES` directory.

- Pipelines: The execution commands are located in `tests/examples/run_<name>.sh`, where <name> matches a subdirectory in `FILES/EXAMPLES`.
- Validation: After the pipeline runs, the script executes `tests/examples/check_<name>.sh` to verify the results.
- Guidelines: When adding new examples:
  - Disable visualization.
  - Ensure the pipeline completes in a reasonable amount of time.
  - Ensure the exported shell script is executable.

## YAML Format Validation

The `test_yaml_format.py` script ensures that YAML configuration files are well-formed and that all referenced executables exist.
