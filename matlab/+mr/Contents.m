% MR MATLAB Package for MR sequence generation and reading/writing files.
%
% A sequence is built by creating events with the make* functions below,
% assembling them into blocks with mr.Sequence/addBlock, validating with
% mr.Sequence/checkTiming and exporting with mr.Sequence/write. System
% limits are defined once with mr.opts and passed to all constructors.
%
% System definition and units
%   opts                          - Set gradient limits and other system properties of the MR system.
%   convert                       - Convert numeric values between MR unit conventions.
%   getSupportedLabels            - Return the list of recognised Pulseq label names.
%   getSupportedRfUse             - Return the list of recognised Pulseq RF-use tags.
%
% RF pulse constructors
%   makeBlockPulse                - Create a block (rectangular, hard) RF pulse.
%   makeSincPulse                 - Create a slice-selective sinc RF pulse.
%   makeGaussPulse                - Create a Gauss RF pulse, optionally slice-selective.
%   makeSLRpulse                  - Create an RF pulse using the SLR algorithm, optionally slice-selective.
%   makeAdiabaticPulse            - Create an adiabatic inversion RF pulse, optionally slice-selective.
%   makeArbitraryRf               - Create an RF pulse with the given pulse shape.
%   makeRfShim                    - Create an RF shimming event.
%
% Gradient constructors
%   makeTrapezoid                 - Create a trapezoid gradient event.
%   makeArbitraryGrad             - Create a gradient event with an arbitrary waveform.
%   makeExtendedTrapezoid         - Create an extended trapezoid gradient event.
%   makeExtendedTrapezoidArea     - Shortest extended trapezoid for a given area and edge values.
%   makeHexagonGradientArea       - Shortest hexagonal gradient for a given area and edge values.
%
% ADC, delays and control events
%   makeAdc                       - Create an ADC readout event.
%   makeDelay                     - Create a delay event.
%   makeSoftDelay                 - Create a soft delay extension event.
%   makeTrigger                   - Create a trigger halt (input sync) event.
%   makeDigitalOutputPulse        - Create a digital output pulse event a.k.a. trigger.
%   makeLabel                     - Create a Pulseq label event.
%   addCustomLabel                - Register a new custom data label.
%   makeRotation                  - Create a rotation extension object.
%
% Gradient manipulation
%   addGradients                  - Superposition of several gradients on a single axis.
%   addRamps                      - Prepend and append ramp segments to a k-space trajectory.
%   align                         - Set alignment of events within a block by adjusting their delays.
%   rotate                        - Rotate gradient events about one of the axes x, y or z.
%   rotate3D                      - Rotate gradient events by a 3D rotation (matrix, quaternion or angles).
%   scaleGrad                     - Scale a gradient event by a scalar.
%   splitGradient                 - Split a trapezoidal gradient into ramp-up, flat top and ramp-down.
%   splitGradientAt               - Split a gradient event at a given time point into two parts.
%
% Calculation and analysis
%   calcDuration                  - Calculate the duration of an event, set of events, or block.
%   checkTiming                   - Check whether event timing is aligned to the corresponding raster.
%   calcAdcSeg                    - Split a long ADC into raster-aligned segments.
%   calcRamp                      - Join two points in 3D k-space in minimal time within gradient limits.
%   calcRfBandwidth               - Compute the bandwidth and spectrum of an RF pulse.
%   calcRfCenter                  - Calculate the effective center time of an RF pulse.
%   calcRfPower                   - Compute relative energy, peak power, and RMS amplitude of an RF pulse.
%   simRf                         - Simulate an RF pulse with the given pulse shape.
%   traj2grad                     - Convert a k-space trajectory to gradient waveform and slew rate.
%   pts2waveform                  - Resample piecewise-linear control points onto a uniform raster.
%
% Shape encoding and low-level utilities
%   compressShape                 - Compress a gradient or pulse shape.
%   decompressShape               - Decompress a gradient or pulse shape.
%   block2events                  - Convert a block struct or wrapped event list into a flat cell array.
%   restoreAdditionalShapeSamples - Restore raster-edge samples of a gradient shape and simplify it.
%
% Classes
%   Sequence                      - Generate sequences and read/write sequence files.
%   EventLibrary                  - Maintain a list of events (internal).
%   TransformFOV                  - Apply rotation/translation/scaling of the FOV to a sequence.
%
% Internal and build files
%   compressShape_mat             - Plain MATLAB implementation of compressShape (mex fallback).
%   md5                           - MD5 message digest (internal helper).
%   compile_mex                   - Compile mex files from MATLAB source.
