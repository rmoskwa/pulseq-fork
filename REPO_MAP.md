# Pulseq repository map

Discovery layer for AI assistants working with the documented Pulseq tree. Authoritative per-function detail lives in the structured help block
at the top of each `.m` file, not here.

## What Pulseq is

Pulseq is an open, vendor-neutral framework for programming MRI pulse
sequences. The MATLAB package `+mr` builds a sequence as a chain of blocks
(each holding at most one RF pulse, one gradient per axis, one ADC, plus
extensions), validates its timing, and writes a `.seq` text file that
interpreter software runs on real scanners (Siemens, GE, etc.).

## Repository layout

| Path | Contents |
|---|---|
| `matlab/+mr/` | The core package: event constructors, utilities, analysis. All public functions carry structured help blocks. |
| `matlab/+mr/@Sequence/` | The `mr.Sequence` handle class: block assembly, timing checks, `.seq` I/O, plotting, k-space analysis. Class header + 13 key methods documented. |
| `matlab/+mr/@EventLibrary/` | Internal event de-duplication store (not documented; not needed for sequence writing). |
| `matlab/+mr/@TransformFOV/` | FOV rotation/translation/scaling applied to a whole sequence (not documented). |
| `matlab/+mr/+aux/` | Internal helpers: `version`, `SeqPlot` (plot backend), `InputParserCompat`, `+quat` quaternion math, `isOctave`, etc. |
| `matlab/+mr/+Siemens/` | `readasc` - Siemens ASC protocol file reader. |
| `matlab/demoSeq/` | ~40 complete, runnable example sequences. The best source of idiomatic usage patterns. |
| `matlab/demoRecon/` | Image reconstruction examples for the demo sequences. |
| `matlab/demoUnsorted/` | Miscellaneous demos (RF simulation, tools). |
| `tests/` | Per-function MATLAB unit tests (`testMakeAdc.m`, ...). Useful to cross-check behavior claims. |
| `src/`, `doc/` | C++ sources and Doxygen config (not relevant to MATLAB sequence writing). |


## Unit and timing conventions (CRITICAL)

Pulseq's biggest source of bugs is unit confusion. Internally everything is
in "gamma-normalized" units:

| Quantity | Internal unit | Notes |
|---|---|---|
| Gradient amplitude | Hz/m | NOT mT/m. `mr.opts`/`mr.convert` translate vendor units. |
| Slew rate | Hz/m/s | NOT T/m/s. |
| RF amplitude | Hz | NOT uT. |
| Time (all of it) | seconds | durations, delays, raster times. |
| Phase / angles | radians | including RF shim phases in `.seq` files. |
| Frequency offsets | Hz | plus ppm variants (`freqPPM`, `phasePPM`). |
| k-space | 1/m | `deltak = 1/fov`. |
| gamma | Hz/T | default 42576000 (1H); configurable in `mr.opts`. |

## Function index: `+mr` package

Every function below has a structured help block (see "Help block template"
at the end). One-liners are the H1 lines.

### System definition and units

- `mr.opts` - Set gradient limits and other system properties of the MR system.
- `mr.convert` - Convert numeric values between MR unit conventions.
- `mr.getSupportedLabels` - Return the list of recognised Pulseq label names.
- `mr.getSupportedRfUse` - Return the list of recognised Pulseq RF-use tags.

### RF pulse constructors

- `mr.makeBlockPulse` - Create a block (rectangular, hard) RF pulse.
- `mr.makeSincPulse` - Create a slice-selective sinc RF pulse.
- `mr.makeGaussPulse` - Create a Gauss RF pulse, optionally slice-selective.
- `mr.makeSLRpulse` - Create an RF pulse using the SLR algorithm, optionally slice-selective (requires Python + sigpy).
- `mr.makeAdiabaticPulse` - Create an adiabatic inversion RF pulse, optionally slice-selective (requires Python + sigpy).
- `mr.makeArbitraryRf` - Create an RF pulse with the given pulse shape.
- `mr.makeRfShim` - Create an RF shimming event.

### Gradient constructors

- `mr.makeTrapezoid` - Create a trapezoid gradient event.
- `mr.makeArbitraryGrad` - Create a gradient event with an arbitrary waveform.
- `mr.makeExtendedTrapezoid` - Create an extended trapezoid gradient event (piecewise-linear corners).
- `mr.makeExtendedTrapezoidArea` - Make the shortest possible extended trapezoid for a given area and edge values.
- `mr.makeHexagonGradientArea` - Make the shortest possible hexagonal gradient for a given area and edge values.

### ADC, delays and control events

- `mr.makeAdc` - Create an ADC readout event.
- `mr.makeDelay` - Create a delay event.
- `mr.makeSoftDelay` - Create a soft delay extension event (scanner-adjustable timing).
- `mr.makeTrigger` - Create a trigger halt (input sync) event.
- `mr.makeDigitalOutputPulse` - Create a digital output pulse event a.k.a. trigger.
- `mr.makeLabel` - Create a Pulseq label event (counters/flags such as LIN, SLC, AVG).
- `mr.addCustomLabel` - Register a new custom data label.
- `mr.makeRotation` - Create a rotation extension object (rotates block gradients at evaluation time).

### Gradient manipulation

- `mr.addGradients` - Superposition of several gradients on a single axis.
- `mr.addRamps` - Prepend and append ramp segments to a k-space trajectory.
- `mr.align` - Set alignment of events within a block by adjusting their delays.
- `mr.rotate` - Rotate gradient events about one of the axes x, y or z.
- `mr.rotate3D` - Rotate gradient events by a 3D rotation (matrix, quaternion or angles).
- `mr.scaleGrad` - Scale a gradient event by a scalar.
- `mr.splitGradient` - Split a trapezoidal gradient into ramp-up, flat top and ramp-down.
- `mr.splitGradientAt` - Split a gradient event at a given time point into two parts.

### Calculation and analysis

- `mr.calcDuration` - Calculate the duration of an event, set of events, or block.
- `mr.checkTiming` - Check whether event timing is aligned to the corresponding raster (function form; see also the `seq.checkTiming` method).
- `mr.calcAdcSeg` - Split a long ADC into raster-aligned segments.
- `mr.calcRamp` - Join two points in 3D k-space in minimal time within gradient limits.
- `mr.calcRfBandwidth` - Compute the bandwidth and spectrum of an RF pulse.
- `mr.calcRfCenter` - Calculate the effective center time of an RF pulse.
- `mr.calcRfPower` - Compute relative energy, peak power, and RMS amplitude of an RF pulse.
- `mr.simRf` - Simulate an RF pulse with the given pulse shape (Bloch simulation, slice profiles).
- `mr.traj2grad` - Convert a k-space trajectory to gradient waveform and slew rate.
- `mr.pts2waveform` - Resample piecewise-linear control points onto a uniform raster.

### Shape encoding and low-level utilities

- `mr.compressShape` / `mr.decompressShape` - Run-length compression used by the `.seq` format.
- `mr.block2events` - Convert a block struct or wrapped event list into a flat cell array.
- `mr.restoreAdditionalShapeSamples` - Restore raster-edge samples of a gradient shape (internal helper of waveform export).
- `mr.compressShape_mat`, `mr.md5`, `compile_mex` - internal/build files.

## `mr.Sequence` class methods

The class header in `matlab/+mr/@Sequence/Sequence.m` carries the full
grouped method map (8 groups) - read it first. Methods with their own
structured help blocks:

- constructor `mr.Sequence(sys)` - create an empty sequence bound to system limits.
- `addBlock` - append events as a new block (the central assembly call; carries the shared block-semantics documentation).
- `setBlock` - write a block at a given index (refers back to addBlock for shared rules).
- `getBlock` - reconstruct a block's events from the internal libraries.
- `checkTiming` - validate all blocks against raster/duration rules.
- `duration` - total duration (plus block count and per-block durations).
- `setDefinition` / `getDefinition` - key-value metadata written into the `.seq` header (FOV, Name, ...).
- `write` - export to a `.seq` file.
- `read` - load a `.seq` file into the object.
- `plot` - interactive sequence diagram (returns an mr.aux.SeqPlot object).
- `calculateKspacePP` - k-space trajectory and ADC sample positions via piecewise polynomials.
- `evalLabels` - evaluate label counter/flag evolution over blocks.

Not yet individually documented (summarized in the class header only):
`applySoftDelay`, `testReport`, `waveforms_and_times`, `findBlockByTime`,
`modGradAxis` / `flipGradAxis`, `paperPlot`, `sound`, the `register*Event`
family and extension-ID plumbing (internal).

## Demo sequences (`matlab/demoSeq/`)

Grouped by technique (names are descriptive; consult files directly for
detail). These are the idiom source for the help-block EXAMPLEs.

- **Gradient echo (GRE):** `writeGradientEcho`, `writeGradientEcho3D`,
  `writeGradientEcho_grappa`, `writeGradientEcho_label`,
  `writeGRE_multiEcho_label`, `writeGRE_rfShim` (RF shimming),
  `writeGRE_live_demo` / `_step0` (tutorial build-up),
  `writeCineGradientEcho` (triggered CINE), `writeTrufi` (balanced SSFP).
- **Radial / non-Cartesian:** `writeRadialGradientEcho` (+`_rotExt`),
  `writeFastRadialGradientEcho` (+`_rot3D`, `_rotExt`), `writeSpiral`,
  `writeUTE`, `writeUTE_rs`, `writeZTE_Petra` (+`_sodium`).
- **EPI:** `writeEpi`, `writeEpiRS` (ramp sampling; +`_label`,
  `_label_softdelay`, `_label_trans`), `writeEpi_label`,
  `writeEpiSpinEcho`, `writeEpiSpinEchoRS`, `writeEpiDiffusionRS`
  (+`_PMC` motion correction).
- **Spin echo family:** `writeSpinEcho_softdelay`, `writeTSE`,
  `writeTSEprop`, `writeHASTE`.
- **3D T1w:** `writeMPRAGE` (+`_4ge`, `_grappa`).
- **Spectroscopy:** `writeFid`, `writePRESS`, `writeSemiLaser`.
- **Special:** `writeSelectiveRf` (2D spatially-selective excitation),
  `write_demo_automatic_TRID_labels`.

## Cross-cutting gotchas

Per-function detail is in each NOTES section; these patterns recur:

1. **Units.** Gradient/RF amplitudes are Hz/m and Hz internally. Passing
   mT/m values without `'GradUnit'`/`mr.convert` produces silently wrong
   sequences.
2. **The `'use'` raw-storage pitfall (RF).** Most constructors validate the
   `'use'` parameter case-insensitively by prefix but store the raw string;
   downstream consumers compare exactly. Non-exact spellings (e.g. `'ref'`)
   are silently downgraded or change behavior (`makeSLRpulse` even switches
   pulse design). Always pass the exact full tag from `mr.getSupportedRfUse`.
   Same family: `seq.evalLabels` `'evolution'` and `seq.plot` `'timeDisp'`.
3. **Silent value bumps.** Constructors silently raise delays to dead times
   (`rfDeadTime`, `adcDeadTime`) and round durations up to raster times.
   Never assume the requested delay/duration was stored verbatim.
4. **addBlock silently replaces.** A second RF or ADC event passed to the
   same `addBlock` call silently replaces the first (only gradients have a
   one-per-axis check).
5. **Handle-class copies.** `mr.Sequence` is a handle class, but events are
   copied into internal libraries by `addBlock`; mutating a local event
   struct afterwards does NOT change blocks already added.
6. **getBlock round-trip asymmetry.** Blocks read back via `getBlock` differ
   from what was added (trapezoid first/last samples, recomputed areas,
   field orders). Modify-and-setBlock workflows must use fresh `getBlock`
   output (not the `addIDs` variant).
7. **`sys` is effectively required** in some constructors
   (`makeExtendedTrapezoidArea`, `makeHexagonGradientArea` crash without
   it) and strongly recommended everywhere; the parameterless default is
   the 1.5 T standard system, not your scanner.
8. **Struct field order matters for docs/tests:** OUTPUT sections list
   fields in exact `fieldnames()` order, which is assignment order at
   runtime, not source-reading order.