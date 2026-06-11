function [rf, gz, gzr, delay] = makeAdiabaticPulse(type,varargin)
%makeAdiabaticPulse Create an adiabatic inversion RF pulse, optionally slice-selective.
%
%   PURPOSE
%     Build an adiabatic inversion RF pulse struct of the 'hypsec'
%     (hyperbolic secant) or 'wurst' (wideband, uniform rate, smooth
%     truncation) type and, optionally, the matching slice-selection and
%     slice-refocusing trapezoid gradients. The returned structs are
%     consumed by mr.Sequence/addBlock to add the pulse to a sequence.
%     The AM and FM waveforms are designed by the Python library SigPy
%     (sigpy.mri.rf), which is run in an external Python process: a Python
%     installation with the sigpy package (e.g. "pip install sigpy") must
%     be reachable from MATLAB. Unlike the other RF constructors there is
%     no flip angle parameter: the pulse amplitude is set by the adiabatic
%     condition through the 'adiabaticity' parameter (see NOTES).
%
%   SIGNATURES
%     rf = mr.makeAdiabaticPulse(type)
%     rf = mr.makeAdiabaticPulse(type, system, ...)                 % system as 2nd positional arg
%     rf = mr.makeAdiabaticPulse(type, ..., 'system', system)       % system as name/value
%     [rf, gz] = mr.makeAdiabaticPulse(..., 'sliceThickness', st)   % + slice-select gradient
%     [rf, gz, gzr] = mr.makeAdiabaticPulse(..., 'sliceThickness', st) % + slice-refocus gradient
%     [rf, gz, gzr, rfDelay] = mr.makeAdiabaticPulse(...)           % + ringdown delay event
%
%     type must be the exact lowercase name 'hypsec' or 'wurst' (see NOTES
%     on the abbreviation pitfall). Some parameters only affect one pulse
%     type and are silently ignored for the other: 'beta' and 'mu' apply to
%     'hypsec' only, 'n_fac' and 'bandwidth' to 'wurst' only.
%     'sliceThickness' is required as soon as more than one output is
%     requested. If system is omitted, mr.opts() is used. The 'use'
%     parameter is effectively mandatory since Pulseq v1.5.0 (see NOTES).
%
%   INPUTS
%     type              [required]    char, pulse type, 'hypsec' or 'wurst'
%     system            [optional]    struct from mr.opts; defaults to mr.opts() if omitted
%     'duration'        [name/value]  double, pulse duration, seconds, default 10e-3.
%                                     The shape is sampled with
%                                     Nraw = round(duration/dwell) points (see NOTES
%                                     on the multiple-of-4 design grid).
%     'freqOffset'      [name/value]  double, RF frequency offset, Hz, default 0
%     'phaseOffset'     [name/value]  double, RF phase offset, radians, default 0
%     'freqPPM'         [name/value]  double, frequency offset in PPM of the Larmor
%                                     frequency (proportional to system B0 and gamma),
%                                     default 0. Combines with 'freqOffset'.
%     'phasePPM'        [name/value]  double, phase offset in PPM, default 0
%     'beta'            [name/value]  double, hypsec AM waveform parameter, 1/s,
%                                     default 800: AM = sech(beta*tt) with tt the
%                                     time from the pulse center. 'hypsec' only.
%     'mu'              [name/value]  double, dimensionless, default 4.9: mu*beta is
%                                     the amplitude of the hypsec frequency sweep
%                                     FM = -mu*beta*tanh(beta*tt), radians/s.
%                                     'hypsec' only.
%     'n_fac'           [name/value]  double (integer), power in the WURST AM term
%                                     1-abs(cos(pi*t/duration))^n_fac, dimensionless,
%                                     default 40; ~20 or greater is typical.
%                                     'wurst' only.
%     'bandwidth'       [name/value]  double, WURST frequency-sweep bandwidth, Hz,
%                                     default 40000. 'wurst' only: ignored for
%                                     'hypsec', where the sweep amplitude is
%                                     mu*beta instead.
%     'adiabaticity'    [name/value]  double, dimensionless, default 4. Sets the
%                                     peak amplitude via the adiabatic condition
%                                     (see OUTPUT .signal); the peak scales with
%                                     sqrt(adiabaticity).
%     'maxGrad'         [name/value]  double, gradient amplitude limit override, Hz/m,
%                                     default 0 (0: use system.maxGrad). Only used
%                                     when building gz/gzr.
%     'maxSlew'         [name/value]  double, gradient slew rate limit override, Hz/m/s,
%                                     default 0 (0: use system.maxSlew). Only used
%                                     when building gz/gzr.
%     'sliceThickness'  [name/value]  double, slice thickness, meters, default 0.
%                                     Required (> 0) when more than one output is
%                                     requested; sets the slice gradient amplitude
%                                     BW/sliceThickness, Hz/m (see gz below).
%     'delay'           [name/value]  double, delay before the pulse, seconds, default 0.
%                                     Silently bumped to system.rfDeadTime and aligned
%                                     with the slice gradient (see NOTES).
%     'dwell'           [name/value]  double, RF sample spacing, seconds, default 0
%                                     (0: use system.rfRasterTime)
%     'use'             [name/value]  char, intended pulse use, one of
%                                     mr.getSupportedRfUse(): 'excitation', 'refocusing',
%                                     'inversion', 'saturation', 'preparation', 'other',
%                                     'undefined'. Default 'u'. Pass 'inversion' (or
%                                     'refocusing') explicitly; see NOTES on
%                                     validation pitfalls.
%     'pythonCmd'       [name/value]  char or string, Python executable (command or
%                                     full path) to use, default '' (auto-detect: the
%                                     first of python3, python, py on the system path
%                                     that can import sigpy; see SIDE EFFECTS on
%                                     caching). When given, it is checked with
%                                     '--version' and 'import sigpy' before use.
%
%   OUTPUT
%     rf  struct with fields (in order returned by fieldnames):
%       .type          char,   always 'rf'
%       .signal        1xN complex double (row), RF samples AM(t)*exp(1i*phase(t)),
%                              Hz (gamma*B1). The FM waveform is realized as phase
%                              modulation, phase = cumsum(FM)*dwell, re-referenced
%                              to 0 at the FM zero crossing (pulse center). The
%                              relative AM waveform from SigPy is scaled by
%                              sqrt(adiabaticity*roc)/(2*pi*am0), where roc is
%                              |dFM/dt| at the pulse center (radians/s^2) and am0
%                              the relative AM value there; for hypsec the
%                              resulting peak is beta*sqrt(mu*adiabaticity)/(2*pi)
%                              Hz (563.7 Hz with the defaults).
%       .t             1xN double (row), sample times (i-0.5)*dwell, i.e. mid-dwell
%                              sample positions, seconds
%       .shape_dur     double, sampled shape duration Nraw*dwell with
%                              Nraw = round(duration/dwell), seconds
%       .freqOffset    double, Hz
%       .phaseOffset   double, radians
%       .freqPPM       double, PPM
%       .phasePPM      double, PPM
%       .deadTime      double, copy of system.rfDeadTime, seconds
%       .ringdownTime  double, copy of system.rfRingdownTime, seconds
%       .delay         double, delay before the shape, seconds
%                              (>= system.rfDeadTime; see NOTES)
%       .center        double, effective rotation center from mr.calcRfCenter,
%                              relative to the shape start, seconds; for these AM
%                              shapes the position of the AM peak, near the middle
%                              of the pulse
%       .use           char,   the 'use' value exactly as passed, default 'u'
%                              (stored raw, not normalized; see NOTES)
%
%     gz   (optional 2nd output) slice-selection trapezoid on the 'z'
%          channel from mr.makeTrapezoid: amplitude = BW/sliceThickness
%          (Hz/m), flat time = duration (seconds), flat area =
%          amplitude*duration (1/m). BW (Hz) is mr.calcRfBandwidth(rf, 0.1)
%          for 'hypsec' and the 'bandwidth' parameter for 'wurst'. Its
%          .delay is set so the flat top starts together with the RF shape
%          (see NOTES).
%
%     gzr  (optional 3rd output) slice-refocusing trapezoid on the 'z'
%          channel from mr.makeTrapezoid with area =
%          -flatArea*(1 - rf.center/rf.shape_dur) - 0.5*(gz.area - flatArea)
%          (1/m), i.e. it rephases the slice-gradient area accumulated from
%          the pulse center to the end of the ramp-down.
%
%     rfDelay  (optional 4th output) delay event from mr.makeDelay with
%              .delay = mr.calcDuration(rf), seconds, i.e.
%              rf.delay + rf.shape_dur + rf.ringdownTime: a delay covering
%              the whole pulse including the ringdown time.
%
%   ERRORS
%     - 'python executable with installed sigPy not found, please check your
%       system PATH settings and Python installation': auto-detection found
%       no Python executable that can import sigpy.
%     - 'provided python executable '...' returns an error on the version
%       check': 'pythonCmd' cannot be executed.
%     - 'provided python executable '...' returns an error on the sigPy
%       check': 'pythonCmd' runs but cannot import sigpy.
%     - 'executing python command failed': the SigPy design call returned a
%       nonzero exit status.
%     - 'could not find usable data in the response of the Python command':
%       the Python output did not contain the expected AM/FM vectors.
%     - 'unsupported adiabatic pulse type': type passed as an abbreviation or
%       with different case ('w', 'HYPSEC'): accepted by the validator but
%       not by the type dispatch (see NOTES).
%     - 'SliceThickness must be provided': more than one output requested
%       with 'sliceThickness' omitted or <= 0.
%     - MATLAB:unrecognizedStringChoice ('The value of 'type' is invalid...'):
%       type or 'use' does not case-insensitively prefix-match any valid
%       value.
%     - MATLAB:InputParser:ArgumentFailedValidation: non-numeric value for a
%       numeric parameter, or non-struct for system.
%
%   SIDE EFFECTS
%     - Runs Python in an external process via system() on every call (plus
%       two extra check calls when 'pythonCmd' is given).
%     - The auto-detected Python executable is cached for the MATLAB session
%       in a persistent variable inside mr.aux.isSigPyAvailable; use 'clear
%       functions' to force re-detection.
%     - Caches an inputParser in a persistent variable for performance.
%
%   NOTES
%     - The type validator accepts case-insensitive prefixes ('w', 'HYPSEC'),
%       but the type dispatch compares the raw string against the exact
%       lowercase names, so any abbreviation or case variant fails with
%       'unsupported adiabatic pulse type' (after the Python checks). Always
%       pass 'hypsec' or 'wurst' verbatim.
%     - The number of design samples is floor(Nraw/4)*4 with
%       Nraw = round(duration/dwell): SigPy requires a multiple of 4. If Nraw
%       is not a multiple of 4, the designed shape is zero-padded back to
%       Nraw samples (split between start and end, one extra zero at the
%       start for odd pad lengths); shape_dur is always Nraw*dwell.
%     - With the default duration 10e-3 and dwell (rfRasterTime 1e-6) the
%       pulse has 10000 samples; the SigPy defaults quoted in its own
%       documentation (n=512, dur 0.012 or 0.002) do not apply here.
%     - If the peak amplitude exceeds system.maxB1, a warning 'WARNING:
%       system maximum RF amplitude exceeded (...%)' is printed but the
%       structs are still returned. Note that 'wurst' pulses with typical
%       parameters exceed the default maxB1 of 851.52 Hz (20 uT): e.g. a
%       6 kHz bandwidth over 4.6 ms gives a 911 Hz peak.
%     - The .delay field is silently increased to system.rfDeadTime if the
%       requested delay is smaller. When gradients are requested, gz.delay
%       and rf.delay are further adjusted (on the gradient raster) so that
%       the gradient flat top and the RF shape start together, i.e.
%       rf.delay = gz.delay + gz.riseTime on return.
%     - The 'use' validator accepts case-insensitive prefixes, but rf.use
%       stores the raw string unmodified. At addBlock / registration time,
%       mr.Sequence only recognizes the exact lowercase full tags; anything
%       else (including the default 'u') triggers an 'Unknown or undefined
%       RF pulse intended use' warning and is serialized as 'undefined'.
%       Pass 'use', 'inversion' (or 'refocusing') explicitly.
%     - References: hypsec: Baum, J., Tycko, R. and Pines, A. (1985).
%       'Broadband and adiabatic inversion of a two-level system by
%       phase-modulated pulses'. Phys. Rev. A., 32:3435-3447. wurst:
%       Kupce, E. and Freeman, R. (1995). 'Stretched Adiabatic Pulses for
%       Broadband Spin Inversion'. J. Magn. Reson. Ser. A., 117:246-256.
%
%   EXAMPLE
%     sys = mr.opts('MaxGrad', 30, 'GradUnit', 'mT/m', ...
%                   'MaxSlew', 170, 'SlewUnit', 'T/m/s', ...
%                   'rfDeadTime', 100e-6, 'rfRingdownTime', 30e-6);
%     % non-selective adiabatic inversion for MPRAGE (writeMPRAGE.m)
%     rf180 = mr.makeAdiabaticPulse('hypsec', sys, 'Duration', 10.24e-3, ...
%         'dwell', 1e-5, 'use', 'inversion');
%
%   SEE ALSO
%     mr.makeBlockPulse, mr.makeSincPulse, mr.makeGaussPulse, mr.makeArbitraryRf,
%     mr.calcRfBandwidth, mr.calcRfCenter, mr.makeTrapezoid, mr.makeDelay,
%     mr.getSupportedRfUse, mr.opts, mr.Sequence/addBlock


validPulseTypes = {'hypsec','wurst'};
validPulseUses = mr.getSupportedRfUse();

persistent parser
if isempty(parser)
    parser = mr.aux.InputParserCompat;
    parser.FunctionName = 'makeAdiabaticPulse';

    % RF params
    addRequired(parser, 'type', @(x) any(validatestring(x,validPulseTypes)));
    addOptional(parser, 'system', [], @isstruct);
    addParamValue(parser, 'duration', 10e-3, @isnumeric);
    addParamValue(parser, 'freqOffset', 0, @isnumeric);
    addParamValue(parser, 'phaseOffset', 0, @isnumeric);
    addParamValue(parser, 'freqPPM', 0, @isnumeric);
    addParamValue(parser, 'phasePPM', 0, @isnumeric);
    addParamValue(parser, 'beta', 800, @isnumeric);
    addParamValue(parser, 'mu', 4.9, @isnumeric);
    addParamValue(parser, 'n_fac', 40, @isnumeric);
    addParamValue(parser, 'bandwidth', 40000, @isnumeric);
    addParamValue(parser, 'adiabaticity', 4, @isnumeric);
    % Slice params
    addParamValue(parser, 'maxGrad', 0, @isnumeric);
    addParamValue(parser, 'maxSlew', 0, @isnumeric);
    addParamValue(parser, 'sliceThickness', 0, @isnumeric);
    addParamValue(parser, 'delay', 0, @isnumeric);
    addParamValue(parser, 'dwell', 0, @isnumeric); % dummy default value
    % whether it is a refocusing pulse (for k-space calculation)
    addParamValue(parser, 'use', 'u', @(x) any(validatestring(x,validPulseUses)));
    % optional Python command
    addParamValue(parser, 'pythonCmd', '', @(x)isstring(x)||ischar(x));
end

parse(parser, type, varargin{:});
opt = parser.Results;

if isempty(opt.system)
    sys=mr.opts();
else
    sys=opt.system;
end

if opt.dwell==0
    opt.dwell=sys.rfRasterTime;
end

% find/check python
if ~isempty(opt.pythonCmd)
    [status, result]=system([opt.pythonCmd ' --version']);
    if status~=0
        error(['provided python executable ''' opt.pythonCmd ''' returns an error on the version check']);
    end
    if ispc
        [status, result] = system(sprintf('%s  -c "import sigpy" 2>nul',opt.pythonCmd));
    else
        [status, result] = system(sprintf('%s  -c "import sigpy" 2>/dev/null',opt.pythonCmd));
    end
    if status~=0
        error(['provided python executable ''' opt.pythonCmd ''' returns an error on the sigPy check']);
    end
    python=opt.pythonCmd;
else
    [avail, python]=mr.aux.isSigPyAvailable();
    if ~avail
        error('python executable with installed sigPy not found, please check your system PATH settings and Python installation');
    end
end
% add quotes in case Python install path contains spaces or alike characters
if python(1)~='"'
  python=['"' python '"'];
end

Nraw = round(opt.duration/opt.dwell+eps);
N = floor(Nraw/4)*4; % number of points must be divisible by four -- this is a requirement of the underlying library

if ispc()
    switch type
        case 'hypsec'
            cmd=[python ' -c "import sigpy.mri.rf;pulse=sigpy.mri.rf.hypsec(' ... % hypsec(n=512, beta=800, mu=4.9, dur=0.012)
                'n=' num2str(N) ',beta=' num2str(opt.beta) ',' ...
                'mu=' num2str(opt.mu) ',dur=' num2str(opt.duration) ...
                ');print(*pulse[0]);print(*pulse[1])"'];
        case 'wurst'
            cmd=[python ' -c "import sigpy.mri.rf;pulse=sigpy.mri.rf.wurst(' ... % wurst(n=512, n_fac=40, bw=40000.0, dur=0.002)
                'n=' num2str(N) ',n_fac=' num2str(opt.n_fac) ',' ...
                'bw=' num2str(opt.bandwidth) ',dur=' num2str(opt.duration) ...
                ');print(*pulse[0]);print(*pulse[1])"'];
        otherwise
            error('unsupported adiabatic pulse type');
    end
else
    switch type
        case 'hypsec'
            cmd=[python ' -c $''import sigpy.mri.rf\npulse=sigpy.mri.rf.hypsec(' ... % hypsec(n=512, beta=800, mu=4.9, dur=0.012)
                'n=' num2str(N) ',beta=' num2str(opt.beta) ',' ...
                'mu=' num2str(opt.mu) ',dur=' num2str(opt.duration) ...
                ')\nprint(*pulse[0])\nprint(*pulse[1])'''];
        case 'wurst'
            cmd=[python ' -c $''import sigpy.mri.rf\npulse=sigpy.mri.rf.wurst(' ... % wurst(n=512, n_fac=40, bw=40000.0, dur=0.002)
                'n=' num2str(N) ',n_fac=' num2str(opt.n_fac) ',' ...
                'bw=' num2str(opt.bandwidth) ',dur=' num2str(opt.duration) ...
                ')\nprint(*pulse[0])\nprint(*pulse[1])'''];
        otherwise
            error('unsupported adiabatic pulse type');
    end
end
%fprintf('cmd=%s\n',cmd);
[status, result]=system(cmd);

if status~=0
    error('executing python command failed');
end

lines = regexp(result,'\n','split'); % the response from the python call contains some garbage
% look for two usable result vectors
for i=1:length(lines)-1
    try
        am=str2num(lines{i});
        fm=str2num(lines{i+1});
        if length(am)==N && length(fm)==N
            break;
        end
    catch
        continue;
    end
end
if length(am)~=N || length(fm)~=N
    error('could not find usable data in the response of the Python command');
end

pm=cumsum(fm)*opt.dwell;

[dfm,ifm]=min(abs(fm)); % find the center of the pulse
% we will also use the ocasion to find the rate of change of the frequency
% at the center of the pulse
if dfm==0
    pm0=pm(ifm);
    am0=am(ifm);
    roc_fm0=abs(fm(ifm+1)-fm(ifm-1))/2/opt.dwell;
else
    % we need to bracket the zero-crossing
    if fm(ifm)*fm(ifm+1) < 0
        b=1;
    else
        b=-1;
    end
    pm0=(pm(ifm)*fm(ifm+b)-pm(ifm+b)*fm(ifm))/(fm(ifm+b)-fm(ifm));
    am0=(am(ifm)*fm(ifm+b)-am(ifm+b)*fm(ifm))/(fm(ifm+b)-fm(ifm));
    roc_fm0=abs(fm(ifm)-fm(ifm+b))/opt.dwell;
end
pm=pm-pm0;
a=(roc_fm0*opt.adiabaticity)^0.5/2/pi/am0;

signal = a*am.*exp(1i*pm);

if (N~=Nraw)
    % we need to pad the signal vector
    Npad=Nraw-N;
    signal=[zeros(1,Npad-floor(Npad/2)) signal zeros(1,floor(Npad/2))];
    N=Nraw;
end

%BW = opt.timeBwProduct/opt.duration;
t = ((1:N)-0.5)*opt.dwell;
%flip = abs(sum(signal))*opt.dwell*2*pi;

rf.type = 'rf';
rf.signal = signal;
rf.t = t;
rf.shape_dur=N*opt.dwell;
rf.freqOffset = opt.freqOffset;
rf.phaseOffset = opt.phaseOffset;
rf.freqPPM = opt.freqPPM;
rf.phasePPM = opt.phasePPM;
rf.deadTime = sys.rfDeadTime;
rf.ringdownTime = sys.rfRingdownTime;
rf.delay = opt.delay;
rf.center = mr.calcRfCenter(rf);
if ~isempty(opt.use)
    rf.use=opt.use;
else
    rf.use='inversion';
end
if rf.deadTime > rf.delay
    rf.delay = rf.deadTime;
end

if nargout > 1
    assert(opt.sliceThickness > 0,'SliceThickness must be provided');
    if opt.maxGrad > 0
        sys.maxGrad = opt.maxGrad;
    end
    if opt.maxSlew > 0
        sys.maxSlew = opt.maxSlew;
    end

    switch type
        case 'hypsec'
            BW=mr.calcRfBandwidth(rf,0.1);
        case 'wurst'
            BW=opt.bandwidth;
        otherwise
            error('unsupported pulse type')
    end

    amplitude = BW/opt.sliceThickness;
    area = amplitude*opt.duration;
    gz = mr.makeTrapezoid('z', sys, 'flatTime', opt.duration, ...
                          'flatArea', area);
    gzr= mr.makeTrapezoid('z', sys, 'Area', -area*(1-rf.center/rf.shape_dur)-0.5*(gz.area-area));
    if rf.delay > gz.riseTime
        gz.delay = ceil((rf.delay - gz.riseTime)/sys.gradRasterTime)*sys.gradRasterTime; % round-up to gradient raster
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
if rf_amplitude>sys.maxB1
    warning('WARNING: system maximum RF amplitude exceeded (%.01f%%)', rf_amplitude/sys.maxB1*100);
end

end
