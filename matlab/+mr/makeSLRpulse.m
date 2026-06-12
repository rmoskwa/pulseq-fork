function [rf, gz, gzr, delay] = makeSLRpulse(flip,varargin)
%makeSLRpulse Create an RF pulse using the SLR algorithm, optionally slice-selective.
%
%   PURPOSE
%     Build an RF pulse struct whose shape is designed with the
%     Shinnar-Le Roux (SLR) algorithm and, optionally, the matching
%     slice-selection and slice-refocusing trapezoid gradients. The
%     returned structs are consumed by mr.Sequence/addBlock to add the
%     pulse to a sequence. The shape is designed by the Python library
%     SigPy (sigpy.mri.rf.dzrf), which is run in an external Python
%     process: a Python installation with the sigpy package (e.g.
%     "pip install sigpy") must be reachable from MATLAB. The SLR design
%     type follows the 'use' parameter: small-tip or pi/2 excitation,
%     spin-echo refocusing, inversion, or saturation (see NOTES).
%
%   SIGNATURES
%     rf = mr.makeSLRpulse(flip)
%     rf = mr.makeSLRpulse(flip, system, ...)                 % system as 2nd positional arg
%     rf = mr.makeSLRpulse(flip, ..., 'system', system)       % system as name/value
%     [rf, gz] = mr.makeSLRpulse(flip, ..., 'sliceThickness', st)       % + slice-select gradient
%     [rf, gz, gzr] = mr.makeSLRpulse(flip, ..., 'sliceThickness', st)  % + slice-refocus gradient
%     [rf, gz, gzr, rfDelay] = mr.makeSLRpulse(...)           % + ringdown delay event
%
%     'sliceThickness' is required as soon as more than one output is
%     requested. If system is omitted, mr.opts() is used. The 'use'
%     parameter selects the SLR design type and must be spelled out in
%     full lowercase (see NOTES on the abbreviation pitfall).
%
%   INPUTS
%     flip              [required]    double, flip angle, radians. The designed
%                                     shape is rescaled so that the magnitude of
%                                     its integral equals flip exactly (see
%                                     OUTPUT .signal). For 'use', 'excitation'
%                                     it also selects the design: flip <= pi/6
%                                     gives a small-tip ('st') design, larger
%                                     flips a pi/2 excitation ('ex') design.
%     system            [optional]    struct from mr.opts; defaults to mr.opts()
%                                     if omitted
%     'duration'        [name/value]  double, pulse duration, seconds, default 1e-3.
%                                     The shape is sampled with
%                                     N = round(duration/dwell) points; also sets
%                                     the slice gradient flat time (see OUTPUT gz).
%     'freqOffset'      [name/value]  double, RF frequency offset, Hz, default 0
%     'phaseOffset'     [name/value]  double, RF phase offset, radians, default 0
%     'freqPPM'         [name/value]  double, frequency offset in PPM of the Larmor
%                                     frequency (proportional to system B0 and gamma),
%                                     default 0. Combines with 'freqOffset'.
%     'phasePPM'        [name/value]  double, phase offset in PPM, default 0
%     'timeBwProduct'   [name/value]  double, time-bandwidth product of the design,
%                                     dimensionless, default 4. The pulse bandwidth
%                                     is BW = timeBwProduct/duration, Hz. Non-integer
%                                     values work (e.g. 7.88 in writeSemiLaser.m)
%                                     although SigPy documents it as an integer.
%     'passbandRipple'  [name/value]  double, SigPy passband ripple parameter d1
%                                     (in M0^-1 per the SigPy documentation),
%                                     default 0.01. Ignored for filterType 'ms'
%                                     (see NOTES).
%     'stopbandRipple'  [name/value]  double, SigPy stopband ripple parameter d2
%                                     (in M0^-1 per the SigPy documentation),
%                                     default 0.01. Ignored for filterType 'ms'
%                                     (see NOTES).
%     'filterType'      [name/value]  char, SigPy filter design, default 'ms':
%                                     'ms' (Hamming-windowed sinc), 'pm'
%                                     (Parks-McClellan equal ripple), 'min'
%                                     (minimum phase), 'max' (maximum phase),
%                                     'ls' (least squares). Only ischar is
%                                     checked locally: an invalid value errors
%                                     from inside Python and a string ("ms")
%                                     fails the parser (see ERRORS).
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
%                                     mr.getSupportedRfUse(): 'excitation',
%                                     'refocusing', 'inversion', 'saturation',
%                                     'preparation', 'other', 'undefined'. Default
%                                     'excitation' (unlike the other RF
%                                     constructors, whose default is 'u'). Selects
%                                     the SLR design type: 'excitation' gives 'st'
%                                     or 'ex' (depending on flip), 'refocusing'
%                                     'se', 'inversion' 'inv', 'saturation' 'sat';
%                                     everything else, including abbreviations of
%                                     the above, silently gives 'st' (see NOTES).
%     'recenterOnSample' [name/value] logical, default false. Accepted but unused:
%                                     the value has no effect on the result.
%     'pythonCmd'       [name/value]  char or string, Python executable (command or
%                                     full path) to use, default '' (auto-detect: the
%                                     first of python3, python, py on the system path
%                                     that can import sigpy; see SIDE EFFECTS on
%                                     caching). When given, it is checked with
%                                     '--version' and 'import sigpy' before use;
%                                     a path containing spaces fails the check
%                                     (see NOTES).
%
%   OUTPUT
%     rf  struct with fields (in order returned by fieldnames):
%       .type          char,   always 'rf'
%       .signal        1xN double or complex double (row), RF samples, Hz
%                              (gamma*B1), N = round(duration/dwell). The raw
%                              SLR shape from sigpy.mri.rf.dzrf(N,
%                              timeBwProduct, ptype, d1, d2, filterType) is
%                              rescaled so that abs(sum(signal))*dwell*2*pi
%                              equals flip exactly. Real for small-tip designs
%                              with a linear-phase filter ('ms', 'pm', 'ls');
%                              complex for the 'ex', 'se', 'inv' and 'sat'
%                              designs and for the 'min'/'max' filters.
%       .t             1xN double (row), sample times (i-0.5)*dwell, i.e. mid-dwell
%                              sample positions, seconds
%       .shape_dur     double, sampled shape duration N*dwell, seconds; can
%                              differ from duration when duration is not a
%                              multiple of dwell
%       .freqOffset    double, Hz
%       .phaseOffset   double, radians
%       .freqPPM       double, PPM
%       .phasePPM      double, PPM
%       .deadTime      double, copy of system.rfDeadTime, seconds
%       .ringdownTime  double, copy of system.rfRingdownTime, seconds
%       .delay         double, delay before the shape, seconds
%                              (>= system.rfDeadTime; see NOTES)
%       .center        double, effective rotation center from mr.calcRfCenter,
%                              relative to the shape start, seconds: the position
%                              of the peak of abs(signal), near the middle of the
%                              pulse for linear-phase filters, off-center for
%                              'min'/'max'
%       .use           char,   the 'use' value exactly as passed, default
%                              'excitation' (stored raw, not normalized; see NOTES)
%
%     gz   (optional 2nd output) slice-selection trapezoid on the 'z'
%          channel from mr.makeTrapezoid: amplitude = BW/sliceThickness
%          (Hz/m) with BW = timeBwProduct/duration (Hz), flat time =
%          duration (seconds; the requested duration, not shape_dur), flat
%          area = amplitude*duration (1/m). Its .delay is set so the flat
%          top starts together with the RF shape (see NOTES).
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
%       check': 'pythonCmd' cannot be executed (including valid paths that
%       contain spaces; see NOTES).
%     - 'provided python executable '...' returns an error on the sigPy
%       check': 'pythonCmd' runs but cannot import sigpy.
%     - 'executing python command failed, error message was: ...': the SLR
%       design call returned a nonzero exit status; e.g. an unrecognized
%       'filterType' makes SigPy raise 'Filter type ("...") is not
%       recognized.'.
%     - 'could not find usable data in the response of the Python command':
%       the Python output did not contain the expected length-N vector.
%     - 'SliceThickness must be provided': more than one output requested
%       with 'sliceThickness' omitted or <= 0.
%     - makeTrapezoid:invalidAmplitude ('Amplitude violation (...%)'),
%       propagated from mr.makeTrapezoid when the slice gradient amplitude
%       BW/sliceThickness exceeds the gradient amplitude limit.
%     - MATLAB:unrecognizedStringChoice ('The value of 'use' is invalid...'):
%       'use' does not case-insensitively prefix-match any valid value.
%     - MATLAB:InputParser:ArgumentFailedValidation: non-numeric value for a
%       numeric parameter, non-struct for system, or a string ("ms") instead
%       of a char array for 'filterType' (the validator is isstr).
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
%     - The 'use' validator accepts case-insensitive prefixes ('ref', 'exc'),
%       but the design dispatch compares the raw string against the exact
%       names, and anything that does not match falls back SILENTLY to the
%       small-tip 'st' design: e.g. 'use', 'ref' returns a small-tip pulse
%       instead of a spin-echo refocusing pulse, with no warning. The raw
%       string is also stored in rf.use, where mr.Sequence only recognizes
%       the exact lowercase full tags at addBlock / registration time;
%       anything else triggers an 'Unknown or undefined RF pulse intended
%       use' warning and is serialized as 'undefined'. Always pass the full
%       lowercase name ('excitation', 'refocusing', ...).
%     - The 'preparation', 'other' and 'undefined' uses also produce the
%       small-tip 'st' design; only the four uses listed in INPUTS map to
%       dedicated SLR designs.
%     - With filterType 'ms' (the default) SigPy designs a Hamming-windowed
%       sinc and the ripple parameters 'passbandRipple'/'stopbandRipple' are
%       ignored; they only affect the 'pm', 'min', 'max' and 'ls' filters.
%     - If the peak amplitude exceeds system.maxB1, a warning 'WARNING:
%       system maximum RF amplitude exceeded (...%)' is printed but the
%       structs are still returned. Note that with the default duration of
%       1e-3 s even a pi/2 excitation peaks at about 122% of the default
%       maxB1 of 851.52 Hz (20 uT); use a longer duration for higher flip
%       angles.
%     - The .delay field is silently increased to system.rfDeadTime if the
%       requested delay is smaller. When gradients are requested, gz.delay
%       and rf.delay are further adjusted (on the gradient raster) so that
%       the gradient flat top and the RF shape start together, i.e.
%       rf.delay = gz.delay + gz.riseTime on return.
%     - The two 'pythonCmd' check commands do not quote the executable, so a
%       full path containing spaces fails the version check even when it is
%       valid; use a command name on the system path or a space-free path.
%       (The design command itself is quoted.)
%     - Works on both Windows and Linux (different shell syntax is used
%       internally); any Python 3 that can import sigpy is sufficient.
%     - Reference: Pauly, J., Le Roux, P., Nishimura, D. and Macovski, A.
%       (1991). 'Parameter Relations for the Shinnar-Le Roux Selective
%       Excitation Pulse Design Algorithm'. IEEE Trans. Med. Imaging,
%       10(1):53-65.
%
%   EXAMPLE
%     sys = mr.opts('MaxGrad', 15, 'GradUnit', 'mT/m', ...
%                   'MaxSlew', 100, 'SlewUnit', 'T/m/s', ...
%                   'rfRingdownTime', 20e-6, 'rfDeadTime', 100e-6, 'B0', 2.89);
%     % slice-selective 90 degree excitation for a PRESS voxel (writePRESS.m)
%     [rf_ex, g_ex, g_exReph] = mr.makeSLRpulse(pi/2, 'Duration', 3e-3, ...
%         'SliceThickness', 20e-3, 'timeBwProduct', 6, 'filterType', 'ms', ...
%         'system', sys, 'use', 'excitation');
%
%   SEE ALSO
%     mr.makeSincPulse, mr.makeGaussPulse, mr.makeBlockPulse,
%     mr.makeAdiabaticPulse, mr.makeArbitraryRf, mr.calcRfCenter,
%     mr.makeTrapezoid, mr.makeDelay, mr.getSupportedRfUse, mr.opts,
%     mr.Sequence/addBlock

validPulseUses = mr.getSupportedRfUse();

persistent parser
if isempty(parser)
    parser = mr.aux.InputParserCompat;
    parser.FunctionName = 'makeSLRpulse';

    % RF params
    addRequired(parser, 'flipAngle', @isnumeric);
    addOptional(parser, 'system', [], @isstruct);
    addParamValue(parser, 'duration', 1e-3, @isnumeric);
    addParamValue(parser, 'freqOffset', 0, @isnumeric);
    addParamValue(parser, 'phaseOffset', 0, @isnumeric);
    addParamValue(parser, 'freqPPM', 0, @isnumeric);
    addParamValue(parser, 'phasePPM', 0, @isnumeric);
    addParamValue(parser, 'timeBwProduct', 4, @isnumeric);
    addParamValue(parser, 'passbandRipple', 0.01, @isnumeric);
    addParamValue(parser, 'stopbandRipple', 0.01, @isnumeric);
    addParamValue(parser, 'filterType', 'ms', @isstr);
    %addParamValue(parser, 'apodization', 0, @isnumeric);
    %addParamValue(parser, 'centerpos', 0.5, @isnumeric);
    % Slice params
    addParamValue(parser, 'maxGrad', 0, @isnumeric);
    addParamValue(parser, 'maxSlew', 0, @isnumeric);
    addParamValue(parser, 'sliceThickness', 0, @isnumeric);
    addParamValue(parser, 'delay', 0, @isnumeric);
    addParamValue(parser, 'dwell', 0, @isnumeric); % dummy default value
    % whether it is a refocusing pulse (for k-space calculation)
    addParamValue(parser, 'use', 'excitation', @(x) any(validatestring(x,validPulseUses)));
    addParamValue(parser, 'recenterOnSample', false, @islogical);
    % optional Python command
    addParamValue(parser, 'pythonCmd', '', @(x)isstring(x)||ischar(x));
end
parse(parser, flip, varargin{:});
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

add_opt='';

switch opt.use
    case 'excitation'
        if opt.flipAngle <= pi/6
            ptype='st';
        else
            ptype='ex';
            %add_opt=',cancel_alpha_phs=True';
        end
    case 'refocusing'
        ptype='se';
    case 'inversion'
        ptype='inv';
    case 'saturation'
        ptype='sat';
    otherwise
        ptype='st';
end

N = round(opt.duration/opt.dwell);
% on Windows it looks like the $ and '' are not needed and ; can be used in place of \n
if ispc()
    cmd=[python ' -c "import sigpy.mri.rf;pulse=sigpy.mri.rf.dzrf(' num2str(N) ...
                ',' num2str(opt.timeBwProduct) ',ptype=''' ptype '''' ...
                ',d1=' num2str(opt.passbandRipple) ',d2=' num2str(opt.stopbandRipple) ...
                ',ftype=''' opt.filterType '''' add_opt ');print(*pulse)"'];
else
    cmd=[python ' -c $''import sigpy.mri.rf\npulse=sigpy.mri.rf.dzrf(' num2str(N) ...
                ',' num2str(opt.timeBwProduct) ',ptype=\''' ptype '\''' ...
                ',d1=' num2str(opt.passbandRipple) ',d2=' num2str(opt.stopbandRipple) ...
                ',ftype=\''' opt.filterType '\''' add_opt ')\nprint(*pulse)'''];
end
%fprintf('cmd=%s\n',cmd);
[status, result]=system(cmd);

if status~=0
    error('executing python command failed, error message was: %s', result);
end

lines = regexp(result,'\n','split'); % the response from the python call contains some garbage
% look for a usable result vector
for i=1:length(lines)
    try
        signal = str2num(lines{i});
        if length(signal)==N
            break;
        end
    catch
        continue;
    end
end
if length(signal)~=N
    error('could not find usable data in the response of the Python command');
end

BW = opt.timeBwProduct/opt.duration;
t = ((1:N)-0.5)*opt.dwell;
flip = abs(sum(signal))*opt.dwell*2*pi;
signal = signal*opt.flipAngle/flip;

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
