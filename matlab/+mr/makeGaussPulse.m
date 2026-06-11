function [rf, gz, gzr, delay] = makeGaussPulse(flip,varargin)
%makeGaussPulse Create a Gauss RF pulse, optionally slice-selective.
%
%   PURPOSE
%     Build a Gaussian RF pulse struct with a given flip angle and duration
%     and, optionally, the matching slice-selection and slice-refocusing
%     trapezoid gradients. The returned structs are consumed by
%     mr.Sequence/addBlock to add the pulse to a sequence. The pulse
%     amplitude is normalized after sampling, so the achieved flip angle is
%     exact for any apodization and duration. Common use is a non-selective 
%     fat-saturation pulse with the bandwidth set to the fat-water frequency 
%     shift (see EXAMPLE).
%
%   SIGNATURES
%     rf = mr.makeGaussPulse(flipAngle, 'Duration', d, 'use', u)
%     rf = mr.makeGaussPulse(flipAngle, system, ...)                % system as 2nd positional arg
%     rf = mr.makeGaussPulse(flipAngle, ..., 'system', system)      % system as name/value
%     [rf, gz] = mr.makeGaussPulse(..., 'SliceThickness', st)       % + slice-select gradient
%     [rf, gz, gzr] = mr.makeGaussPulse(..., 'SliceThickness', st)  % + slice-refocus gradient
%     [rf, gz, gzr, rfDelay] = mr.makeGaussPulse(...)               % + ringdown delay event
%
%     'Duration' is effectively required: with the default 0 the function
%     silently returns a degenerate pulse with empty signal instead of
%     raising an error (see NOTES). 'SliceThickness' is required as soon as
%     more than one output is requested. If system is omitted, mr.opts() is
%     used. The 'use' parameter is effectively mandatory since Pulseq
%     v1.5.0 (see NOTES). Parameter names are case-insensitive.
%
%   INPUTS
%     flipAngle         [required]    double, flip angle, radians
%     system            [optional]    struct from mr.opts; defaults to mr.opts() if omitted
%     'Duration'        [name/value]  double, pulse duration, seconds, default 0
%                                     (0 produces an empty pulse, see NOTES). The
%                                     shape is sampled with N = round(Duration/dwell)
%                                     points (see NOTES on off-raster durations).
%     'freqOffset'      [name/value]  double, RF frequency offset, Hz, default 0
%     'phaseOffset'     [name/value]  double, RF phase offset, radians, default 0
%     'freqPPM'         [name/value]  double, frequency offset in PPM of the Larmor
%                                     frequency (proportional to system B0 and gamma),
%                                     default 0, e.g. -3.45 for fat saturation.
%                                     Combines with 'freqOffset'.
%     'phasePPM'        [name/value]  double, phase offset in PPM, default 0
%     'timeBwProduct'   [name/value]  double, time-bandwidth product, dimensionless,
%                                     default 3. Used only when 'bandwidth' is 0:
%                                     sets the pulse bandwidth
%                                     BW = timeBwProduct/Duration, Hz.
%     'bandwidth'       [name/value]  double, pulse bandwidth BW, Hz, default 0
%                                     (0: derive BW from 'timeBwProduct'). A nonzero
%                                     value overrides 'timeBwProduct'. Commonly set
%                                     to the fat-water shift for fat saturation
%                                     (see EXAMPLE).
%     'apodization'     [name/value]  double, apodization strength a, dimensionless,
%                                     default 0 (plain Gaussian). The Gaussian is
%                                     multiplied by the window
%                                     (1-a) + a*cos(2*pi*tt/Duration); a = 0.5 gives
%                                     a Hann window, a = 0.46 a Hamming window.
%     'centerpos'       [name/value]  double, position of the Gaussian peak as a
%                                     fraction of Duration, default 0.5 (symmetric
%                                     pulse); 1 puts the peak at the end of the
%                                     pulse. Sets rf.center and the gzr area.
%     'maxGrad'         [name/value]  double, gradient amplitude limit override, Hz/m,
%                                     default 0 (0: use system.maxGrad). Only used
%                                     when building gz/gzr (see NOTES).
%     'maxSlew'         [name/value]  double, gradient slew rate limit override, Hz/m/s,
%                                     default 0 (0: use system.maxSlew). Only used
%                                     when building gz/gzr (see NOTES).
%     'sliceThickness'  [name/value]  double, slice thickness, meters, default 0.
%                                     Required (> 0) when more than one output is
%                                     requested; sets the slice gradient amplitude
%                                     BW/sliceThickness, Hz/m.
%     'delay'           [name/value]  double, delay before the pulse, seconds, default 0.
%                                     Silently bumped to system.rfDeadTime and aligned
%                                     with the slice gradient (see NOTES).
%     'dwell'           [name/value]  double, RF sample spacing, seconds, default 0
%                                     (0: use system.rfRasterTime)
%     'use'             [name/value]  char, intended pulse use, one of
%                                     mr.getSupportedRfUse(): 'excitation', 'refocusing',
%                                     'inversion', 'saturation', 'preparation', 'other',
%                                     'undefined'. Default 'u'. Pass the exact lowercase
%                                     tag (see NOTES on validation pitfalls).
%
%   OUTPUT
%     rf  struct with fields (in order returned by fieldnames):
%       .type          char,   always 'rf'
%       .signal        1xN double (row), RF amplitude samples, Hz (gamma*B1):
%                              windowed Gaussian gauss(BW*tt) = exp(-pi*(BW*tt).^2)
%                              with tt = t - Duration*centerpos, scaled so that
%                              sum(signal)*dwell*2*pi equals flipAngle exactly
%       .t             1xN double (row), sample times (i-0.5)*dwell, i.e. mid-dwell
%                              sample positions, seconds
%       .shape_dur     double, sampled shape duration N*dwell with
%                              N = round(Duration/dwell), seconds
%       .freqOffset    double, Hz
%       .phaseOffset   double, radians
%       .freqPPM       double, PPM
%       .phasePPM      double, PPM
%       .deadTime      double, copy of system.rfDeadTime, seconds
%       .ringdownTime  double, copy of system.rfRingdownTime, seconds
%       .delay         double, delay before the shape, seconds
%                              (>= system.rfDeadTime; see NOTES)
%       .use           char,   the 'use' value exactly as passed, default 'u'
%                              (stored raw, not normalized; see NOTES)
%       .center        double, time of the Gaussian peak relative to the shape
%                              start, = Duration*centerpos, seconds
%
%     gz   (optional 2nd output) slice-selection trapezoid on the 'z'
%          channel from mr.makeTrapezoid: amplitude = BW/sliceThickness
%          (Hz/m) with BW as defined above (Hz), flat time = Duration
%          (seconds), flat area = amplitude*Duration (1/m). Its .delay is
%          set so the flat top starts together with the RF shape (see
%          NOTES).
%
%     gzr  (optional 3rd output) slice-refocusing trapezoid on the 'z'
%          channel from mr.makeTrapezoid with
%          area = -flatArea*(1-centerpos) - 0.5*(gz.area - flatArea) (1/m),
%          i.e. it rephases the slice-gradient area accumulated from the
%          pulse center (rf.center) to the end of the ramp-down.
%
%     rfDelay  (optional 4th output) delay event from mr.makeDelay with
%              .delay = mr.calcDuration(rf), seconds, i.e.
%              rf.delay + rf.shape_dur + rf.ringdownTime: a delay covering
%              the whole pulse including the ringdown time.
%
%   ERRORS
%     - 'SliceThickness must be provided': more than one output requested
%       with 'sliceThickness' omitted or <= 0.
%     - MATLAB:unrecognizedStringChoice ('The value of 'use' is invalid...'):
%       'use' does not case-insensitively prefix-match any supported tag.
%     - MATLAB:InputParser:ArgumentFailedValidation: non-numeric value for a
%       numeric parameter, or non-struct for system.
%
%   NOTES
%     - The signal is renormalized after sampling, so the achieved flip
%       angle is exact for any apodization, centerpos and off-raster
%       duration. For a Duration that is not a multiple of dwell, the
%       sampled shape (shape_dur = round(Duration/dwell)*dwell) differs
%       from the request, while rf.center remains Duration*centerpos.
%     - Unlike mr.makeSincPulse, a zero or omitted 'Duration' does not
%       raise an error: the function silently returns a degenerate pulse
%       with empty (1x0) .signal and .t, shape_dur 0 and center 0.
%     - rf.signal and rf.t are 1xN row vectors, whereas mr.makeSincPulse
%       returns Nx1 column vectors.
%     - The .delay field is silently increased to system.rfDeadTime if the
%       requested delay is smaller. When gradients are requested, gz.delay
%       and rf.delay are further adjusted (on the gradient raster) so that
%       the gradient flat top and the RF shape start together, i.e.
%       rf.delay = gz.delay + gz.riseTime on return.
%     - 'maxGrad'/'maxSlew' override system.maxGrad/system.maxSlew only for
%       the construction of gz and gzr; they do not affect the RF shape.
%       Values are in Hz/m and Hz/m/s (use mr.convert for T/m units). If
%       BW/sliceThickness exceeds the gradient limit, the error
%       makeTrapezoid:invalidAmplitude ('Amplitude violation') propagates
%       from mr.makeTrapezoid.
%     - The 'use' validator accepts case-insensitive prefixes ('Excitation',
%       'exc'), but rf.use stores the raw string unmodified. At addBlock /
%       registration time, mr.Sequence only recognizes the exact lowercase
%       full tags; anything else (including the default 'u' and prefix or
%       case variants) triggers an 'Unknown or undefined RF pulse intended
%       use' warning and is serialized as 'undefined'. Always pass the
%       exact lowercase tag from mr.getSupportedRfUse().
%     - If the peak amplitude exceeds system.maxB1, a warning 'WARNING:
%       system maximum RF amplitude exceeded (...%)' is printed but the
%       structs are still returned.
%     - Caches an inputParser in a persistent variable for performance;
%       no other global state.
%
%   EXAMPLE
%     sys = mr.opts('MaxGrad', 28, 'GradUnit', 'mT/m', ...
%                   'MaxSlew', 150, 'SlewUnit', 'T/m/s', 'B0', 2.89);
%     % fat-saturation pulse (EPI/spiral style): 8 ms Gauss at -3.45 ppm
%     sat_ppm = -3.45;
%     rf_fs = mr.makeGaussPulse(110*pi/180, sys, 'Duration', 8e-3, ...
%         'bandwidth', abs(sat_ppm*1e-6*sys.B0*sys.gamma), ...
%         'freqPPM', sat_ppm, 'use', 'saturation');
%     % compensate for the frequency-offset induced phase
%     rf_fs.phasePPM = -2*pi*rf_fs.freqPPM*rf_fs.center;
%
%   SEE ALSO
%     mr.makeSincPulse, mr.makeBlockPulse, mr.makeArbitraryRf, mr.makeSLRpulse,
%     mr.makeTrapezoid, mr.makeDelay, mr.getSupportedRfUse, mr.opts,
%     mr.calcDuration, mr.Sequence/addBlock

validPulseUses = mr.getSupportedRfUse();

persistent parser
if isempty(parser)
    parser = mr.aux.InputParserCompat;
    parser.FunctionName = 'makeGaussPulse';
    
    % RF params
    addRequired(parser, 'flipAngle', @isnumeric);
    addOptional(parser, 'system', [], @isstruct);
    addParamValue(parser, 'duration', 0, @isnumeric);
    addParamValue(parser, 'freqOffset', 0, @isnumeric);
    addParamValue(parser, 'phaseOffset', 0, @isnumeric);
    addParamValue(parser, 'freqPPM', 0, @isnumeric);
    addParamValue(parser, 'phasePPM', 0, @isnumeric);
    addParamValue(parser, 'timeBwProduct', 3, @isnumeric);
    addParamValue(parser, 'bandwidth', 0, @isnumeric);
    addParamValue(parser, 'apodization', 0, @isnumeric);
    addParamValue(parser, 'centerpos', 0.5, @isnumeric);
    % Slice params
    addParamValue(parser, 'maxGrad', 0, @isnumeric);
    addParamValue(parser, 'maxSlew', 0, @isnumeric);
    addParamValue(parser, 'sliceThickness', 0, @isnumeric);
    addParamValue(parser, 'delay', 0, @isnumeric);
    addParamValue(parser, 'dwell', 0, @isnumeric); % dummy default value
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

if opt.dwell==0
    opt.dwell=system.rfRasterTime;
end

if opt.bandwidth == 0
    BW = opt.timeBwProduct/opt.duration;
else
    BW = opt.bandwidth;
end
alpha = opt.apodization;
N = round(opt.duration/opt.dwell);
t = ((1:N)-0.5)*opt.dwell;
tt = t - opt.duration*opt.centerpos;
window = (1.0-alpha+alpha*cos(2*pi*tt/opt.duration));
signal = window.*gauss(BW*tt);
flip = sum(signal)*opt.dwell*2*pi;
signal = signal*opt.flipAngle/flip;

rf.type = 'rf';
rf.signal = signal;
rf.t = t;
rf.shape_dur=N*opt.dwell;
rf.freqOffset = opt.freqOffset;
rf.phaseOffset = opt.phaseOffset;
rf.freqPPM = opt.freqPPM;
rf.phasePPM = opt.phasePPM;
rf.deadTime = system.rfDeadTime;
rf.ringdownTime = system.rfRingdownTime;
rf.delay = opt.delay;
if ~isempty(opt.use)
    rf.use=opt.use;
end
if rf.deadTime > rf.delay
    rf.delay = rf.deadTime;
end
rf.center=opt.duration*opt.centerpos;

if nargout > 1
    assert(opt.sliceThickness > 0,'SliceThickness must be provided');
    if opt.maxGrad > 0
        system.maxGrad = opt.maxGrad;
    end
    if opt.maxSlew > 0
        system.maxSlew = opt.maxSlew;
    end
    
    amplitude = BW/opt.sliceThickness;
    area = amplitude*opt.duration;
    gz = mr.makeTrapezoid('z', system, 'flatTime', opt.duration, ...
                          'flatArea', area);
    gzr= mr.makeTrapezoid('z', system, 'Area', -area*(1-opt.centerpos)-0.5*(gz.area-area));
    if rf.delay > gz.riseTime
        gz.delay = ceil((rf.delay - gz.riseTime)/system.gradRasterTime)*system.gradRasterTime; % round-up to gradient raster
    end
    if rf.delay < (gz.riseTime+gz.delay)
        rf.delay = gz.riseTime+gz.delay; % these are on the grad raster already which is coarser 
    end
end

% v1.4 finally eliminates RF zerofilling
% if rf.ringdownTime > 0
%     tFill = (1:round(rf.ringdownTime/1e-6))*1e-6;  % Round to microsecond
%     rf.t = [rf.t rf.t(end)+tFill];
%     rf.signal = [rf.signal, zeros(size(tFill))];
% end
if rf.ringdownTime > 0 && nargout > 3
    delay=mr.makeDelay(mr.calcDuration(rf)+rf.ringdownTime);
end

% RF amplitude check
rf_amplitude=max(abs(rf.signal));
if rf_amplitude>system.maxB1
    warning('WARNING: system maximum RF amplitude exceeded (%.01f%%)', rf_amplitude/system.maxB1*100);
end

function y = gauss(x)
    % gauss Calculate the Gaussian function:
    %   gauss(x) = exp(-pi*x^2)
    %
    % This is a useful helper function for those without the signal 
    % processing toolbox 
    
    y = exp(-pi*x.^2);
end

end