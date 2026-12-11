# Agent Guide: GUI (Xcontrol front end, Tcl/Tk)

This file covers the Tcl/Tk front end only, and what was learned working on it headless.
It names procs and files rather than line numbers: offsets drift, names are one grep away.

## Layout

    ../Vitess     sets configuration variables, starts the GUI
    vitess.tcl    module catalogue, the *ESET parameter tables
    comexe.tcl    check/execute, generateVitessCommand, script export
    ldstore.tcl   save/load instrument, command -> instrument parsing
    check.tcl     variable checks
    entries.tcl   data entry widgets
    control.tcl   construct main window, menubar
    show.tcl show_plain.tcl show_blt.tcl  plotting
    tools.tcl     general utility functions
    help.tcl      help related functions
    menu.tcl      menu widgets
    windows.tcl   container widgets
    digest.tcl md5x.tcl   instrument digest formulas; pure-Tcl md5 fallback


## Working headless without a display

This is the single most effective technique for this directory: the data layer, the
catalogue and the command generator run in plain `tclsh`. No Tk, no X, no build needed.

    set GUIDir <checkout>/GUI
    set ExeDirectory <checkout>/MODULES
    set VisState 0
    set buffersize 10000
    set maxModule 100
    set ExeSuffix ""
    set DummyEntry "--inactive--"
    set Protfile ""
    set random_seed_ 1
    set random_gen_ mt19937
    set modfiles {tools check help ldstore vitess comexe digest entries}
    foreach srcfile $modfiles { source [file join $GUIDir $srcfile.tcl] }
    # Stubs for procedures that rely on the GUI. These have to come after the loop.
    proc showText {args} {puts $args}
    proc confirmedCommand {args} { return 1 }

- Use `source`, not `eval [read ...]`.
- Do not use single-letter variable names in your driver script: the top level of
  vitess.tcl creates globals `a b c d e f i m n p s t` which conflict with these names.
- A module can be installed without widgets by filling its entries with ESET defaults:

      proc addMod {i type} {
        gSet mod$i $type
        foreach l [globVal ${type}ESET] {
          if {[llength $l] < 3} continue   ;# skip {text header} markers and blank lines
          gSet [lindex $l 0]_$i [lindex $l 2]
        }
      }

  Then `generateVitessCommand kstate|sh|bat|tcl|pl|py|grd` returns the full pipeline or
  batch script, including executable mapping.


## Module data structures

- `AvailableSET` (vitess.tcl): `{category {module...} {helpitem...}}`,
  defines modules and its category. Uncategorized modules appear as `{module {} {helpitem}}`.
- `<module>ESET`: list of parameter lines:
  `{name type default {label longhelp showproc option-prefix} ...type specific...}`.
  Not every element is a parameter: separator lines are `{title header}`, two items,
  and some lists contain empty lines, so filter with `[llength $l] < 3`.
  ESET names are resolved by naming convention at the point of use, so a module works with just an
  AvailableSET row plus its ESET.


## Verification approach that worked

`tests/` covers the simulation engine and the yaml definitions only; nothing in it tests this directory.

Ranked by usefulness on this code base:

1. `tclsh` scratch scripts in a temp dir. Behaviour questions here are cheap to settle and
   expensive to guess; the list of Tcl pitfalls below came out of them.
2. Extracting a self-contained piece into a scratch file and running it alone, e.g.
   `sed -n '/proc makeModuleSets/,/^}/p' vitess.tcl > /tmp/mms.tcl`, then printing the
   generated table. Best way to understand a generator.
3. `grep` for consumers before trusting a data structure.


## Tcl pitfalls hit while writing probe scripts

- A literal `{` inside a double-quoted string inside a `proc` body breaks the body scanner.
  Build the brace at runtime, e.g. `set ob [format %c 123]`.
- `[]` inside double quotes is a command substitution: `puts $f "  parameters: []"` writes
  an empty value. Write `puts $f {  parameters: []}`.
- A multi list `foreach` does not stop with the shorter list, it pads the rest with empty
  strings, so `foreach a {1 2 3} b {x}` runs three times. `makeModuleSets` depends on this.
- `foreach` does not iterate over elements appended to the list variable during the loop.
- Top level `global x` creates no variable, so a probe cannot predeclare its way out of the
  single-letter globals of vitess.tcl.
- The body of `if` or `foreach` is one braced word. `if {a} puts x` is an error, and the
  message, `extra words after "else" clause in "if" command`, does not say what is wrong.
- `string first needle $s` is 0 for a match at the start of the string, so
  `if {[string first edit $type] > 0}` misses exactly `editablefile`. Use `string match "*edit*"`.
- A backslash-newline followed by an empty line terminates the command.
- `switch` without `-exact` does not do prefix matching.
- `lappend` returns the new list, and `append x " [set m $y]"` is used deliberately in this
  code base to assign a variable as a side effect (vitess.tcl, in `makeModuleSets`).
- `optVal` expects real pipeline spacing (`" -k3"`, not `"--k3"`).

## Known quirks (already investigated, do not re-derive)

- `runtime` is listed under evaluation but `runtimeESET` exists nowhere, because the module takes no parameters.
- `pol_mirror` and `sm_ensemble` appear in two AvailableSET categories.
- `source_const_wave/ILL/FRM2/HMI/short_pulsed/JPARC/IPNS/CSNS` ESETs are generated by the
  loops of vitess.tcl, which also define `source_*CheckErr`; grep for the literal name
  finds no definition.
- The information in `yaml/<version>/modules/*.yaml` (3.8 for the current VITESS_VERSION)
  differs slightly from the GUI, so when working on the GUI use the Tcl tables as the
  primary source of information. This does not relax the repo rule that a module or
  parameter change must be reflected in `WWW/`, `GUI/`, and `yaml/` (root AGENTS.md).

## Environment limits

- No X display and no Xvfb: `wish` does not start. Do not try to verify
  GUI appearance; verify with the tclsh harness above.
