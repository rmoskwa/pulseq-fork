function [rf, delay] = makeBlockPulse(flip,varargin)
%makeBlockPulse Create a block (rectangular, hard) RF pulse.
%
%   PURPOSE
%     Build a constant-amplitude ("hard") RF pulse struct with a given flip
%     angle and a duration specified directly or derived from a bandwidth.
%     The returned struct is consumed by mr.Sequence/addBlock to add the
%     pulse to a sequence. Despite the parser accepting slice parameters,
%     this function does NOT create a slice-select gradient (see NOTES);
%     for slice-selective excitation use mr.makeSincPulse or
%     mr.makeGaussPulse.
%
%   SIGNATURES
%     rf = mr.makeBlockPulse(flipAngle, 'Duration', d, 'use', u)
%     rf = mr.makeBlockPulse(flipAngle, 'Bandwidth', bw, 'use', u)
%     rf = mr.makeBlockPulse(flipAngle, 'Bandwidth', bw, 'timeBwProduct', tbw, 'use', u)
%     rf = mr.makeBlockPulse(flipAngle, system, ...)            % system as 2nd positional arg
%     rf = mr.makeBlockPulse(flipAngle, ..., 'system', system)  % system as name/value
%     [rf, rfDelay] = mr.makeBlockPulse(...)                    % + ringdown delay event
%
%     One of 'Duration' or 'Bandwidth' must be supplied. A nonzero
%     'Duration' wins and 'Bandwidth'/'timeBwProduct' are ignored;
%     otherwise duration = timeBwProduct/bandwidth if both are > 0,
%     else duration = 1/(4*bandwidth).
%     If system is omitted, mr.opts() is used.
%     The 'use' parameter is effectively mandatory since Pulseq v1.5.0
%     (see NOTES). Parameter names are case-insensitive.
%
%   INPUTS
%     flipAngle         [required]    double, flip angle, radians
%     system            [optional]    struct from mr.opts; defaults to mr.opts() if omitted
%     'Duration'        [name/value]  double, pulse duration, seconds, default 0
%                                     (0 means: derive from bandwidth). Rounded to the
%                                     nearest system.rfRasterTime (see NOTES).
%     'freqOffset'      [name/value]  double, RF frequency offset, Hz, default 0
%     'phaseOffset'     [name/value]  double, RF phase offset, radians, default 0
%     'freqPPM'         [name/value]  double, frequency offset in PPM of the Larmor
%                                     frequency (proportional to system B0 and gamma),
%                                     default 0. Combines with 'freqOffset'.
%     'phasePPM'        [name/value]  double, phase offset in PPM, default 0
%     'timeBwProduct'   [name/value]  double, time-bandwidth product, dimensionless,
%                                     default 0. When > 0 (and 'Duration' is 0),
%                                     duration = timeBwProduct/bandwidth; requires
%                                     'Bandwidth' > 0.
%     'Bandwidth'       [name/value]  double, pulse bandwidth, Hz, default 0. Used only
%                                     when 'Duration' is 0/omitted.
%     'maxGrad'         [name/value]  accepted but IGNORED (see NOTES)
%     'maxSlew'         [name/value]  accepted but IGNORED (see NOTES)
%     'sliceThickness'  [name/value]  accepted but IGNORED (see NOTES)
%     'delay'           [name/value]  double, delay before the pulse, seconds, default 0.
%                                     Silently bumped to system.rfDeadTime if smaller
%                                     (see NOTES).
%     'use'             [name/value]  char, intended pulse use, one of
%                                     mr.getSupportedRfUse(): 'excitation', 'refocusing',
%                                     'inversion', 'saturation', 'preparation', 'other',
%                                     'undefined'. Default 'u'. Pass the exact lowercase
%                                     tag (see NOTES on validation pitfalls).
%
%   OUTPUT
%     rf  struct with fields (in order returned by fieldnames):
%       .type          char,   always 'rf'
%       .signal        2x1 double, constant RF amplitude, Hz (gamma*B1),
%                              = flipAngle/(2*pi)/shape_dur at both samples,
%                              so the achieved flip angle is exact
%       .t             2x1 double, sample times [0; shape_dur], seconds
%       .shape_dur     double, pulse duration rounded to the nearest
%                              system.rfRasterTime, seconds
%       .freqOffset    double, Hz
%       .phaseOffset   double, radians
%       .freqPPM       double, PPM
%       .phasePPM      double, PPM
%       .deadTime      double, copy of system.rfDeadTime, seconds
%       .ringdownTime  double, copy of system.rfRingdownTime, seconds
%       .delay         double, delay before the pulse, seconds
%                              (>= system.rfDeadTime; see NOTES)
%       .center        double, time of the pulse center relative to the shape
%                              start, = shape_dur/2, seconds
%       .use           char,   the 'use' value exactly as passed, default 'u'
%                              (stored raw, not normalized; see NOTES)
%
%     rfDelay  (optional 2nd output) delay event from mr.makeDelay with
%              .delay = mr.calcDuration(rf), seconds, i.e.
%              rf.delay + rf.shape_dur + rf.ringdownTime: a delay covering
%              the whole pulse including the ringdown time.
%
%   ERRORS
%     - 'Either bandwidth or duration must be defined': 'Duration' and
%       'Bandwidth' are both 0/omitted ('timeBwProduct' alone does not
%       count: it requires 'Bandwidth').
%     - 'Duration is too short: it rounds to zero RF raster intervals': the
%       requested or derived duration is below half of system.rfRasterTime.
%     - MATLAB:unrecognizedStringChoice ('The value of 'use' is invalid...'):
%       'use' does not case-insensitively prefix-match any supported tag.
%     - MATLAB:InputParser:ArgumentFailedValidation: non-numeric value for a
%       numeric parameter, or non-struct for system.
%
%   NOTES
%     - The duration is rounded to the nearest system.rfRasterTime and the
%       amplitude is computed from the rounded duration, so the achieved
%       flip angle is exact; for off-raster requests shape_dur differs
%       from the requested duration.
%     - 'maxGrad', 'maxSlew' and 'sliceThickness' are registered by the
%       parser but never used: no slice-select gradient is created and the
%       rf struct is identical with or without them ("slice selectiveness"
%       from the old help text is not implemented).
%     - The 'use' validator accepts case-insensitive prefixes ('Excitation',
%       'exc'), but rf.use stores the raw string unmodified. At addBlock /
%       registration time, mr.Sequence only recognizes the exact lowercase
%       full tags; anything else (including the default 'u' and prefix or
%       case variants) triggers an 'Unknown or undefined RF pulse intended
%       use' warning and is serialized as 'undefined'. Always pass the
%       exact lowercase tag from mr.getSupportedRfUse().
%     - The .delay field is silently increased to system.rfDeadTime if the
%       requested delay is smaller.
%     - If the amplitude exceeds system.maxB1, a warning 'WARNING: system
%       maximum RF amplitude exceeded (...%)' is printed but the struct is
%       still returned. With the default maxB1 (20 uT, approx. 851.5 Hz)
%       this fires e.g. for a 180-degree pulse shorter than approx. 587 us.
%     - Caches an inputParser in a persistent variable for performance;
%       no other global state.
%
%   EXAMPLE
%     sys = mr.opts('MaxGrad', 30, 'GradUnit', 'mT/m', ...
%                   'MaxSlew', 170, 'SlewUnit', 'T/m/s', ...
%                   'rfRingdownTime', 20e-6, 'rfDeadTime', 100e-6);
%     % 90-degree hard excitation pulse, 0.3 ms (FID-style)
%     rf = mr.makeBlockPulse(pi/2, sys, 'Duration', 0.3e-3, 'use', 'excitation');
%     % low-flip-angle excitation with the ringdown delay event (3D GRE style)
%     [rf2, rfDelay] = mr.makeBlockPulse(8*pi/180, sys, 'Duration', 0.2e-3, ...
%                                        'use', 'excitation');
%
%   SEE ALSO
%     mr.makeSincPulse, mr.makeGaussPulse, mr.makeArbitraryRf, mr.makeDelay,
%     mr.getSupportedRfUse, mr.opts, mr.calcDuration, mr.Sequence/addBlock

validPulseUses = mr.getSupportedRfUse();

persistent parser
if isempty(parser)
    parser = mr.aux.InputParserCompat;
    parser.FunctionName = 'makeBlockPulse';
    
    % RF params
    addRequired(parser, 'flipAngle', @isnumeric);
    addOptional(parser, 'system', [], @isstruct); % for slice grad
    addParamValue(parser, 'duration', 0, @isnumeric);
    addParamValue(parser, 'freqOffset', 0, @isnumeric);
    addParamValue(parser, 'phaseOffset', 0, @isnumeric);
    addParamValue(parser, 'freqPPM', 0, @isnumeric);
    addParamValue(parser, 'phasePPM', 0, @isnumeric);
    addParamValue(parser, 'timeBwProduct', 0, @isnumeric);
    addParamValue(parser, 'bandwidth', 0, @isnumeric);
    % Slice params
    addParamValue(parser, 'maxGrad', 0, @isnumeric);
    addParamValue(parser, 'maxSlew', 0, @isnumeric);
    addParamValue(parser, 'sliceThickness', 0, @isnumeric);
    % Delay
    addParamValue(parser, 'delay', 0, @isnumeric);
    % whether it is a refocusing pulse (for k-space calculation)
    addParamValue(parser, 'use', 'u', @(x) any(validatestring(x,validPulseUses)));
end
parse(parser, flip, varargin{:});
opt = parser.Results;

if isempty(opt.system)
    system=mr.opts();
else
    system=opt.system;
end

if opt.duration == 0
    if opt.timeBwProduct > 0
        opt.duration = opt.timeBwProduct/opt.bandwidth;
    elseif opt.bandwidth > 0
        opt.duration = 1/(4*opt.bandwidth);
    else
        error('Either bandwidth or duration must be defined');
    end
end

BW = 1/(4*opt.duration);
N = round(opt.duration/system.rfRasterTime);
t = [0; N]*system.rfRasterTime; % CHECKME whether we start at 0 or at 0.5 or at 1 
signal = opt.flipAngle/(2*pi)/opt.duration*ones(size(t));

rf.type = 'rf';
rf.signal = signal;
rf.t = t;
rf.shape_dur=t(end);
rf.freqOffset = opt.freqOffset;
rf.phaseOffset = opt.phaseOffset;
rf.freqPPM = opt.freqPPM;
rf.phasePPM = opt.phasePPM;
rf.deadTime = system.rfDeadTime;
rf.ringdownTime = system.rfRingdownTime;
rf.delay = opt.delay;
rf.center = rf.shape_dur/2;
if ~isempty(opt.use)
    rf.use=opt.use;
end
if rf.deadTime > rf.delay
    rf.delay = rf.deadTime;
end

% v1.4 finally eliminates RF zerofilling
% if rf.ringdownTime > 0
%     tFill = (1:round(rf.ringdownTime/1e-6))*1e-6;  % Round to microsecond
%     rf.t = [rf.t rf.t(end)+tFill];
%     rf.signal = [rf.signal, zeros(size(tFill))];
% end
if rf.ringdownTime > 0 && nargout > 1
    delay=mr.makeDelay(mr.calcDuration(rf)+rf.ringdownTime);
end

% RF amplitude check
rf_amplitude=max(abs(rf.signal));
if rf_amplitude>system.maxB1
    warning('WARNING: system maximum RF amplitude exceeded (%.01f%%)', rf_amplitude/system.maxB1*100);
end
