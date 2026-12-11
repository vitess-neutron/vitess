## Module definition files

For every module `<module name>` exists a definition file `<vitess_version>/modules/<module name>.yaml`. The definition file describes how the module is displayed in the GUI and how the executable is invoked:

```yaml
<module name>:
  executable: "<executable>"
  category: "<category name>"
  label: "<pretty module name>"
  deprecated: false
  parameters:
  - name: "<parameter1>"
    type: "<parameter type>"
    label: "<pretty name>"
    prefix: "<prefix>"
    unit: "<unit>"
    ...
  - name: "<parameter2>"
    type: "mapping"
    label: "<pretty name>"
    commandline:
      NOT_SET: 0
      Y_DIRECTION: 1
      Z_DIRECTION: 2
    display:
      NOT_SET: "not set"
      Y_DIRECTION: "Y direction"
      Z_DIRECTION: "Z direction"
    ...
  - name: "<parameter3>"
    type: "array"
    min: 1
    max: 3
    parameters:
    - name: "<sub parameter 1>"
      type: "<parameter type>"
      ...
```

If a "category" is given, the GUI automatically create submenus for each category, e.g. monitors, sources.

There can be multiple module definition files for an executable. In that case, there are "hidden" parameters that are fixed and not visible to the user. That allows to create more "specialized" user interfaces.

Modules can be marked as deprecated. Deprecated modules will not show in the GUI, but can still be used in instrument yaml files.

### Parameter definitions

Parameter definitions are used to validate parameters and to convert their values between the three representations (i.e. instrument yaml file, user interface and command line). Parameter definitions have the following common fields:

| Name        | Type                      | Description                             |
| -------     | ------------------------- | --------------------------------------- |
| name        | string                    | the parameter name                      |
| type        | string                    | the type of the parameter, see below    |
| label       | string                    | description, shown in labels in the GUI |
| tooltip     | optional string           | tooltip for the GUI                     |
| column      | optional int, 0-2         | column in the GUI, default 0            |
| prefix      | optional string           | prefix of the command parameter         |
| default     | optional, depends on type | default value                           |
| hidden      | optional boolean          | hidden from the GUI, command line only  |
| required    | optional boolean          | parameter must be set (default false)   |

Possible values for **type**:
- **file**: a string parameter representing a filename
- **string**: a string parameter
- **float**: a floating point parameter
- **int**: an integer parameter
- **bool**: a boolean parameter (checkbox)
- **enum**: an enum from *defines.h* (combo box)
- **mapping**: an integer parameter that is presented as string options (combo box)
- **array**: a set of parameters that can be repeated multiple times
- **title**: a title in the GUI

In the GUI, the order of the parameters and their "column" field determine the layout.

The default value is mostly used in the GUI, when a new module is created. When an instrument file is loaded, empty values stay empty. On the command line, only parameters which have values are passed to the executable.


#### File

- **GUI presentation** : a text input with buttons.
- **format in instrument yaml**: string.
- **command line format**: string.

Additional fields:

| Name      | Type                         | Description          |
| --------- | ---------------------------- | -------------------- |
| plottable | optional boolean             | add a "Plot" button  |
| editable  | optional boolean             | add an "Edit" button |

By default, there are a "Browse" (opens a file browser) button. "Edit" and "Plot" buttons are optional (opens a text editor or plot window).


#### String

- **GUI presentation** : text input.
- **format in instrument yaml**: string.
- **command line format**: string.
Additional fields:

| Name        | Type             | Description          |
| ----------- | ---------------- | -------------------- |
| allow_empty | optional boolean | allow empty string (default false)  |

#### Float

- **GUI presentation** : text input allowing only floating point.
- **format in instrument yaml**: float.
- **command line format**: floating point format that is readable by `atof`.

Additional fields:

| Name | Type            | Description           |
| ---- | --------------- | --------------------- |
| min  | optional float  | minimum allowed value |
| max  | optional float  | maximum allowed value | 
| unit | optional string | unit                 |

#### Int

- **GUI presentation** : text input allowing only integer values.
- **format in instrument yaml**: int.
- **command line format**: integer value.

Additional fields:

| Name | Type         | Description           |
| ---- | ------------ | --------------------- |
| min  | optional int | minimum allowed value |
| max  | optional int | maximum allowed value |


#### Bool

- **GUI presentation** : checkbox.
- **format in instrument yaml**: false | true.
- **command line format**: 0 | 1.


#### Mapping

Maps display strings to arbitrary types on the command line. Yaml values are simple strings. 

- **GUI presentation** : ComboBox with string values
- **format in instrument yaml**: string
- **command line format**: specified by the format field

Additional fields:

| Name        | Type                      | Description                                |
| ----------- | ------------------------- | ------------------------------------------ |
| format      | "int", "string" or "char" | format on the command line (default int)   |
| display     | map(string -> string)     | relation of yaml values to display strings |
| commandline | map(string -> \<format\>) | relation of yaml values to command line strings |
| default     | optional string           | initially selected item                    |
| options     | optional list of strings  | change the order of options                |

```yaml
parameters:
- name: "<parameter2>"
  type: "mapping"
  label: "<pretty name>"
  commandline:
    NOT_SET: 0
    Y_DIRECTION: 1
    Z_DIRECTION: 2
  display:
    NOT_SET: "not set"
    Y_DIRECTION: "Y direction"
    Z_DIRECTION: "Z direction"
```

#### Enum

Same as mapping, but represents an enum from defines.h.

- **GUI presentation** : ComboBox.
- **format in instrument yaml**: string from the enum definition in defines.h.
- **command line format**: value of the corresponding *enum*.

Additional fields:

| Name     | Type                      | Description             |
| -------- | ------------------------- | ----------------------- |
| default  | optional string           | initially selected item |
| options  | optional list of strings  | limit the shown options |

The other fields are populated automatically with the help of yaml anchors (see below) and do not need to be specified explicitly:

| Name        | Type                      | Description                                  |
| ----------- | ------------------------- | -------------------------------------------- |
| format      | "int", "string" or "char" | format on the command line (default int)     |
| display     | map(string -> string)     | relation of enum IDs to display strings      |
| commandline | map(string -> \<format\>) | relation of enum IDs to command line strings |

Enums are used via YAML anchors. This populates it with the default values, which then can be overridden:

```yaml
mod:
  parameters:
  - name: "axis"
    <<: *VtAxis
  - name: "orient"
    <<: *VtOrient
    label: "orientation of the ..."
    options: ["HORIZONTAL", "VERTICAL"]
    default: "HORIZONTAL"
```
Note: the yaml anchors are read from "enums.yaml", which originate from "defines.h"

#### Array

- **GUI presentation** : A button which opens a window. The repeating sets of parameters can be edited, more repetitions can be added or removed.
- **format in instrument yaml**: list of parameter->value maps.
- **command line format**: parameters, prefixed with a number.

Additional fields:

| Name        | Type   | Description                   |
| ----------- | ------ | ----------------------------- |
| label       | str    | pretty name for the UI        |
| parameters  | list   | list of parameter definitions |
| min         | int    | Minimum number of repetitions |
| max         | int    | Maximum number of repetitions |

Create multiple instances of the same set of parameters, e.g. multiple windows in a chopper disc. The format is the same as the parameters of a module. Command line parameters are prefixed with a number, e.g. if the parameter file defines a parameter `-c`, it becomes `-0c`, `-1c`, etc.

Many array parameter definitions are defined in `<vitess_version>/definitions/` and can be used with yaml anchors (`<<:`):

```yaml
  parameters:
  - name: "wChopWnd"
    label: "chopper window"
    <<: *chopper_wnd
```
This will insert the following fields (defined in `definitions/chopper_wnd.yaml`):
```yaml
  type: "array"
  max: 10
  label: "Chopper Window"
  parameters:
  - name: "WndPos"
    ...
```


#### Title

- **GUI presentation** : a bold text spanning a whole row.
- **format in instrument yaml**: none.
- **command line format**: none.

This is not a parameter, but a separator in the GUI. Its `label` field is rendered in bold.


## Help text

Modules can have a help text. The `summary` describes the module in a few sentences. A longer text can be given in html or markdown form. The generated help page will contain the brief summary, a list of parameters, and the long text.

```yaml
<module name>:
  executable: "<executable>"
  parameters:
    - name: "<parameter1>"
  ...
  help:
    summary: "Brief description of the module"
    html: |
      <h1>HTML doc</h1>
      This module does something
    markdown: |
      # Markdown doc
      only one kind of long documentation should be used
```

## Views

Views define which parameters are shown under which conditions. For example: show width and height if a rectangular shape is chosen, or show radius for a circle.

```yaml
<module name>:
  executable: ...
  parameters:
    - name: ...
  ...
  views:
    <condition parameter name>:
      <value 1>:
        enable:
        - <parameter 1>
        - <parameter 2>
        disable:
        - <parameter 3>
      <value 2>:
        enable:
        - <parameter 3>
        disable:
        - <parameter 1>
        - <parameter 2>
    # example:
    eModShape:
      VT_MOD_SQUARE:
        enable:
        - "ModWidth"
        - "ModHeight"
        disable:
        - "ModDiam"
      VT_MOD_CIRCLE:
        enable:
        - "ModDiam"
        disable:
        - "ModWidth"
        - "ModHeight"

```
