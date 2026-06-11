function [rf, gz, gzr, delay] = makeArbitraryRf(signal,flip,varargin)
%makeArbitraryRf Create an RF pulse with the given pulse shape.
%
%   PURPOSE
%     Build an RF pulse event from a user-supplied waveform, e.g. a 2D
%     spatially-selective pulse or an externally designed shape that the
%     parametric constructors (mr.makeSincPulse, mr.makeGaussPulse, ...)
%     cannot produce. The waveform samples are taken as-is at the 'dwell'
%     spacing and rescaled so that the requested flip angle is realized
%     exactly. Optionally builds the matching slice-selection and slice-
%     refocusing trapezoid gradients when the pulse bandwidth is provided.
%     The returned structs are consumed by mr.Sequence/addBlock to add the
%     pulse to a sequence.
%
%   SIGNATURES
%     rf = mr.makeArbitraryRf(signal, flip, 'use', u)
%     rf = mr.makeArbitraryRf(signal, flip, system, ...)    % system as 3rd positional arg
%     rf = mr.makeArbitraryRf(..., 'system', system)        % system as name/value
%     rf = mr.makeArbitraryRf(..., 'freqOffset', f, 'phaseOffset', p)
%     [rf, gz] = mr.makeArbitraryRf(..., 'bandwidth', bw, ...
%                                   'sliceThickness', st)   % + slice-select gradient
%     [rf, gz, gzr] = mr.makeArbitraryRf(...)               % + slice-refocus gradient
%     [rf, gz, gzr, rfDelay] = mr.makeArbitraryRf(...)      % + ringdown delay event
%
%     signal sets the pulse shape only: its scale is irrelevant, the
%     amplitude is renormalized to the requested flip angle. 'bandwidth'
%     (or 'timeBwProduct') and 'sliceThickness' are required as soon as
%     more than one output is requested. If system is omitted, mr.opts()
%     is used. The 'use' parameter is effectively mandatory since Pulseq
%     v1.5.0 (see NOTES). Parameter names are case-insensitive.
%
%   INPUTS
%     signal            [required]    double vector, real or complex RF waveform
%                                     shape, arbitrary units; one sample per
%                                     'dwell'. Internally rescaled (see NOTES);
%                                     the stored samples are in Hz (gamma*B1).
%     flip              [required]    double, flip angle realized by the pulse
%                                     (on resonance), radians
%     system            [optional]    struct from mr.opts; defaults to mr.opts() if omitted
%     'freqOffset'      [name/value]  double, RF frequency offset, Hz, default 0
%     'phaseOffset'     [name/value]  double, RF phase offset, radians, default 0
%     'freqPPM'         [name/value]  double, frequency offset in PPM of the Larmor
%                                     frequency (proportional to system B0 and gamma),
%                                     default 0. Combines with 'freqOffset'.
%     'phasePPM'        [name/value]  double, phase offset in PPM, default 0
%     'timeBwProduct'   [name/value]  double, time-bandwidth product of the supplied
%                                     shape, dimensionless, default 0 (unset). When
%                                     > 0 it sets the pulse bandwidth
%                                     BW = timeBwProduct/shape_dur, Hz; mutually
%                                     exclusive with 'bandwidth'.
%     'bandwidth'       [name/value]  double, bandwidth of the supplied shape, Hz,
%                                     default 0 (unset). Must be supplied by the
%                                     caller (it is not computed from the shape);
%                                     sets the slice gradient amplitude. Can be
%                                     cross-checked with mr.calcRfBandwidth.
%     'center'          [name/value]  double, position of the effective rotation
%                                     center relative to the shape start, seconds,
%                                     silently clamped to [0, shape_dur]. Default
%                                     NaN: auto-detected with mr.calcRfCenter.
%                                     Sets rf.center and the gzr area.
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
%       .signal        Nx1 double (complex if the input is), RF amplitude
%                              samples, Hz (gamma*B1): the input waveform
%                              scaled so that abs(sum(signal))*dwell*2*pi
%                              equals flip exactly. Always a column vector
%                              with N = length(input signal).
%       .t             Nx1 double, sample times (i-0.5)*dwell, i.e. mid-dwell
%                              sample positions, seconds
%       .shape_dur     double, shape duration N*dwell, seconds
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
%       .center        double, time of the effective rotation center relative
%                              to the shape start, seconds: the clamped
%                              'center' input, or mr.calcRfCenter(rf) if
%                              'center' was not given
%
%     gz   (optional 2nd output) slice-selection trapezoid on the 'z'
%          channel from mr.makeTrapezoid: amplitude = BW/sliceThickness
%          (Hz/m) with BW = bandwidth or timeBwProduct/shape_dur (Hz),
%          flat time = shape_dur (seconds, used as-is, see NOTES), flat
%          area = amplitude*shape_dur (1/m). Its .delay is set so the flat
%          top starts together with the RF shape (see NOTES).
%
%     gzr  (optional 3rd output) slice-refocusing trapezoid on the 'z'
%          channel from mr.makeTrapezoid with
%          area = -flatArea*(1-rf.center/rf.shape_dur) - 0.5*(gz.area - flatArea)
%          (1/m), i.e. it rephases the slice-gradient area accumulated from
%          the pulse center (rf.center) to the end of the ramp-down.
%
%     rfDelay  (optional 4th output) delay event from mr.makeDelay with
%              .delay = mr.calcDuration(rf), seconds, i.e.
%              rf.delay + rf.shape_dur + rf.ringdownTime: a delay covering
%              the whole pulse including the ringdown time.
%
%   ERRORS
%     - 'Both 'bandwidth' and 'timeBwProduct' cannot be specified at the
%       same time': both parameters passed with values > 0.
%     - 'SliceThickness must be provided': more than one output requested
%       with 'sliceThickness' omitted or <= 0.
%     - 'Bandwidth or BW-time-product of the pulse must be provided': more
%       than one output requested with neither 'bandwidth' nor
%       'timeBwProduct' > 0.
%     - MATLAB:unrecognizedStringChoice ('The value of 'use' is invalid...'):
%       'use' does not case-insensitively prefix-match any supported tag.
%     - MATLAB:InputParser:ArgumentFailedValidation: non-numeric value for a
%       numeric parameter, or non-struct for system.
%
%   NOTES
%     - Only the shape of signal matters: the waveform is rescaled so that
%       abs(sum(signal))*dwell*2*pi (the on-resonance rotation, including
%       any phase modulation of a complex waveform) equals flip exactly.
%     - rf.signal and rf.t are always returned as Nx1 column vectors, also
%       for a row-vector input.
%     - The .delay field is silently increased to system.rfDeadTime if the
%       requested delay is smaller. When gradients are requested, gz.delay
%       and rf.delay are further adjusted (on the gradient raster) so that
%       the gradient flat top and the RF shape start together, i.e.
%       rf.delay = gz.delay + gz.riseTime on return.
%     - gz.flatTime is set to shape_dur as-is, without rounding to the
%       gradient raster: keep length(signal)*dwell a multiple of
%       system.gradRasterTime when requesting gradient outputs.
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
%     % 2D spatially-selective excitation along an inward spiral k-space
%     % trajectory (simplified from demoSeq/writeSelectiveRf.m)
%     sys = mr.opts('MaxGrad', 30, 'GradUnit', 'mT/m', ...
%                   'MaxSlew', 170, 'SlewUnit', 'T/m/s', ...
%                   'rfRingdownTime', 20e-6, 'rfDeadTime', 100e-6);
%     fov = 220e-3; T = 8e-3; n = 10;  % excitation FOV, pulse duration, spiral turns
%     targetWidth = 22.5e-3;           % diameter of the excited region
%     kMax = (2*n)/fov/2;              % spiral border of k-space, 1/m
%     tk = 0:sys.gradRasterTime:T-sys.gradRasterTime;
%     kx = kMax*(1-tk/T).*cos(2*pi*n*tk/T);
%     ky = kMax*(1-tk/T).*sin(2*pi*n*tk/T);
%     tr = 0:sys.rfRasterTime:T-sys.rfRasterTime;
%     beta = 2*pi*kMax*targetWidth/2/sqrt(2);  % Gaussian width in k-space
%     signal = exp(-beta^2*(1-tr/T).^2).*sqrt((2*pi*n*(1-tr/T)).^2+1);
%     [kx, ky, signal] = mr.addRamps({kx, ky}, 'rf', signal, 'system', sys);
%     rf = mr.makeArbitraryRf(signal, 20*pi/180, 'system', sys, 'use', 'excitation');
%     gxRf = mr.makeArbitraryGrad('x', mr.traj2grad(kx), 'system', sys, ...
%                                 'first', 0, 'last', 0);
%     gyRf = mr.makeArbitraryGrad('y', mr.traj2grad(ky), 'system', sys, ...
%                                 'first', 0, 'last', 0);
%
%   SEE ALSO
%     mr.makeSincPulse, mr.makeGaussPulse, mr.makeBlockPulse, mr.makeSLRpulse,
%     mr.makeArbitraryGrad, mr.addRamps, mr.traj2grad, mr.calcRfBandwidth,
%     mr.calcRfCenter, mr.makeTrapezoid, mr.makeDelay, mr.getSupportedRfUse,
%     mr.opts, mr.calcDuration, mr.Sequence/addBlock

validPulseUses = mr.getSupportedRfUse();

persistent parser
if isempty(parser)
    parser = mr.aux.InputParserCompat;
    parser.FunctionName = 'makeArbitraryRf';
    
    % RF params
    addRequired(parser, 'signal', @isnumeric);
    addRequired(parser, 'flipAngle', @isnumeric);
    addOptional(parser, 'system', [], @isstruct);
    addParamValue(parser, 'freqOffset', 0, @isnumeric);
    addParamValue(parser, 'phaseOffset', 0, @isnumeric);
    addParamValue(parser, 'freqPPM', 0, @isnumeric);
    addParamValue(parser, 'phasePPM', 0, @isnumeric);
    addParamValue(parser, 'timeBwProduct', 0, @isnumeric);
    addParamValue(parser, 'bandwidth', 0, @isnumeric);
    addParamValue(parser, 'center', NaN, @isnumeric);
    % Slice params
    addParamValue(parser, 'maxGrad', 0, @isnumeric);
    addParamValue(parser, 'maxSlew', 0, @isnumeric);
    addParamValue(parser, 'sliceThickness', 0, @isnumeric);
    % Delay
    addParamValue(parser, 'delay', 0, @isnumeric);
    addParamValue(parser, 'dwell', 0, @isnumeric); % dummy default value
    % whether it is a refocusing pulse (for k-space calculation)
    addParamValue(parser, 'use', 'u', @(x) any(validatestring(x,validPulseUses)));
end
parse(parser, signal, flip,varargin{:});
opt = parser.Results;

if isempty(opt.system)
    system=mr.opts();
else
    system=opt.system;
end

if opt.dwell==0
    opt.dwell=system.rfRasterTime;
end

signal = signal./abs(sum(signal.*opt.dwell))*flip/(2*pi);

if size(signal,1)>size(signal,2)
    signal=signal.';
end

N=  length(signal);
duration = N*opt.dwell;
t = ((1:N)'-0.5)*opt.dwell;

rf.type = 'rf';
rf.signal = signal(:);
rf.t = t;
rf.shape_dur=duration;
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

if isfinite(opt.center)
    rf.center=opt.center;
    if rf.center < 0, rf.center = 0; end
    if rf.center > rf.shape_dur, rf.center = rf.shape_dur; end
else
    rf.center = mr.calcRfCenter(rf);
end

if opt.timeBwProduct>0
    if opt.bandwidth > 0
        error('Both ''bandwidth'' and ''timeBwProduct'' cannot be specified at the same time');
    else
        opt.bandwidth=opt.timeBwProduct/duration; % QL
    end
end

if nargout>1
    assert(opt.sliceThickness > 0, 'SliceThickness must be provided');
    assert(opt.bandwidth > 0 || opt.timeBwProduct > 0, 'Bandwidth or BW-time-product of the pulse must be provided');
    if opt.maxGrad > 0
        system.maxGrad = opt.maxGrad;
    end
    if opt.maxSlew > 0
        system.maxSlew = opt.maxSlew;
    end
    
    BW = opt.bandwidth;
    if opt.timeBwProduct > 0
        BW = opt.timeBwProduct/duration;
    end

    amplitude = BW/opt.sliceThickness;
    area = amplitude*duration;
    gz = mr.makeTrapezoid('z', system, 'flatTime', duration, ...
                          'flatArea', area);
    
    if rf.delay > gz.riseTime
        gz.delay = ceil((rf.delay - gz.riseTime)/system.gradRasterTime)*system.gradRasterTime; % round-up to gradient raster
    end
    if rf.delay < (gz.riseTime+gz.delay)
        rf.delay = gz.riseTime+gz.delay; % these are on the grad raster already which is coarser 
    end
    
    if nargout > 2
        gzr= mr.makeTrapezoid('z', system, 'Area', -area*(1-rf.center)/rf.shape_dur-0.5*(gz.area-area));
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

end
