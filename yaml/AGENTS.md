# Agent Guide: YAML Module Definitions

Module yaml files contain machine-readable definitions of the modules, organized by VITESS version.
See `yaml/README.md` for the full parameter spec (parameter types, mapping/enum/array fields, views, help text, anchor semantics).

## Versioning

- Use the version directory matching the current VITESS version, defined as `VITESS_VERSION` in `SRC/Makefile`.
- Older directories (e.g., `3.4`, `3.6`, `3.7`) exist only for backward compatibility and migrations.

## Layout

- `yaml/<version>/enums.yaml`: shared enum definitions (module IDs, materials, formats) with command-line values and display labels.
- `yaml/<version>/modules/`: one file per module describing the executable, category, and each parameter (type, label, unit, default, command-line flag).
- `yaml/<version>/definitions/`: reusable parameter blocks shared across modules (e.g., `monitor.yaml`, `source.yaml`).
- `yaml/<version>/migrations/`: rules for upgrading/downgrading parameter names and values between versions.

## Conventions

- Parameter names can differ between the source code, the yaml files, and the GUI. Identify parameters by their command-line prefix.
- Modifications to yaml files must happen as text edits. Never dump yaml directly into a module yaml file.

## Verification

- Verify after edits: `python3 tests/test_yaml_format.py` fails on malformed yaml; executable/yaml inconsistencies are reported but only fail the run with `--strict` (the consistency check needs `MODULES/` built).

## Harness

- Module YAML files use shared blocks and anchors, which must be loaded before the module.
- To load the content of a module file in python use the harness below.

```py
import os
import yaml
base_dir = "<checkout>/yaml/<version>"

definitions = None


def read_module_yaml(module):
    global definitions
    if definitions is None:
        definitions = open(base_dir + "/enums.yaml", "r").read()
        for f in sorted(os.listdir(base_dir + "/definitions")):
            if f.startswith("."):
                continue
            definitions += open(base_dir + "/definitions/" + f, "r").read()
    return {module: yaml.safe_load(definitions + open(base_dir + "/modules/" + module + ".yaml", "r").read())[module]}
```
