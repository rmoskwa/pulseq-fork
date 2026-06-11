function out=opts(varargin)
%OPTS Set gradient limits and other system properties of the MR system.
%
%   PURPOSE
%     Build the system description struct that defines hardware limits
%     (gradient amplitude, slew rate, B1 amplitude, frequency offset),
%     event raster times and physical constants (gamma, B0). The struct is
%     consumed by mr.Sequence and by nearly every event constructor
%     (mr.makeTrapezoid, mr.makeAdc, mr.makeSincPulse, ...); constructors
%     called without a system struct fall back to mr.opts() defaults.
%     Optionally stores the result as a session-wide default
%     ('setAsDefault') so that all subsequent mr.opts() calls, including
%     the implicit ones inside other mr functions, return it.
%
%   SIGNATURES
%     sys = mr.opts()                           % all default values
%     sys = mr.opts('Name', value, ...)         % override selected properties
%     sys = mr.opts(..., 'setAsDefault', true)  % also store as session default
%     mr.opts('resetDefault', true)             % clear the session default
%                                               % (request no output; see NOTES)
%
%     All parameters are name/value pairs; there are no positional
%     arguments. Parameter names are case-insensitive ('MaxGrad' and
%     'maxGrad' both work). maxGrad, maxSlew and maxB1 are interpreted in
%     gradUnit, slewUnit and b1Unit respectively and converted to Hz-based
%     units in the output.
%
%   INPUTS
%     'maxGrad'               [name/value]  double, maximum gradient amplitude in
%                                           gradUnit units; default 40 mT/m
%     'gradUnit'              [name/value]  char, unit of the maxGrad input: 'Hz/m'
%                                           (default), 'mT/m' or 'rad/ms/mm'
%     'maxSlew'               [name/value]  double, maximum gradient slew rate in
%                                           slewUnit units; default 170 T/m/s
%     'slewUnit'              [name/value]  char, unit of the maxSlew input: 'Hz/m/s'
%                                           (default), 'mT/m/ms', 'T/m/s' or
%                                           'rad/ms/mm/ms'
%     'maxB1'                 [name/value]  double, maximum RF amplitude in b1Unit
%                                           units; default 20 uT
%     'b1Unit'                [name/value]  char, unit of the maxB1 input: 'Hz'
%                                           (default), 'T', 'mT' or 'uT'
%     'maxFreqOffset'         [name/value]  double, maximum frequency offset for RF
%                                           and ADC events, Hz, default 250e3
%     'riseTime'              [name/value]  double, gradient rise time, seconds,
%                                           default []. If given, maxSlew is
%                                           recomputed as maxGrad/riseTime,
%                                           overriding any 'maxSlew' input (see
%                                           NOTES).
%     'rfDeadTime'            [name/value]  double, dead time before an RF pulse,
%                                           seconds, default 0. RF constructors use
%                                           it as the minimum RF delay and capture
%                                           it into rf.deadTime.
%     'rfRingdownTime'        [name/value]  double, time reserved after an RF pulse,
%                                           seconds, default 0. Captured into
%                                           rf.ringdownTime by RF constructors.
%     'adcDeadTime'           [name/value]  double, dead time around an ADC event,
%                                           seconds, default 0. mr.makeAdc uses it
%                                           as the minimum ADC delay and captures
%                                           it into adc.deadTime.
%     'adcRasterTime'         [name/value]  double, ADC timing raster, seconds,
%                                           default 100e-9
%     'rfRasterTime'          [name/value]  double, RF sample raster, seconds,
%                                           default 1e-6
%     'gradRasterTime'        [name/value]  double, gradient raster, seconds,
%                                           default 10e-6
%     'blockDurationRaster'   [name/value]  double, raster for block durations,
%                                           seconds, default 10e-6
%     'adcSamplesLimit'       [name/value]  integer, maximum number of samples per
%                                           ADC event, default 0 (0 means no limit);
%                                           consumed by mr.calcAdcSeg
%     'rfSamplesLimit'        [name/value]  integer, maximum number of samples per
%                                           RF pulse, default 0 (0 means no limit)
%     'adcSamplesDivisor'     [name/value]  integer, adc.numSamples should be an
%                                           integer multiple of this, default 4
%     'flag_trid'             [name/value]  logical or numeric, default true. Set
%                                           false to ignore seq.addTRID()
%                                           statements. Stored as logical in the
%                                           output.
%     'gamma'                 [name/value]  double, gyromagnetic ratio, Hz/T,
%                                           default 42576000 (1H). Used for the
%                                           maxGrad/maxSlew/maxB1 unit conversions.
%     'B0'                    [name/value]  double, main magnetic field strength,
%                                           tesla, default 1.5
%     'setAsDefault'          [name/value]  logical (must be true or false; numeric
%                                           1/0 is rejected), default false. Store
%                                           the returned struct as the session
%                                           default (see SIDE EFFECTS).
%     'resetDefault'          [name/value]  logical, default false. Clear a
%                                           previously stored session default and
%                                           return immediately with no output (see
%                                           SIDE EFFECTS and NOTES).
%
%   OUTPUT
%     sys  struct with fields (in order returned by fieldnames):
%       .maxGrad              double,  Hz/m
%       .maxSlew              double,  Hz/m/s
%       .maxB1                double,  Hz
%       .maxFreqOffset        double,  Hz
%       .riseTime             double,  seconds, or [] if not specified
%       .rfDeadTime           double,  seconds
%       .rfRingdownTime       double,  seconds
%       .adcDeadTime          double,  seconds
%       .adcRasterTime        double,  seconds
%       .rfRasterTime         double,  seconds
%       .gradRasterTime       double,  seconds
%       .blockDurationRaster  double,  seconds
%       .adcSamplesLimit      integer, count, 0 means no limit
%       .rfSamplesLimit       integer, count, 0 means no limit
%       .adcSamplesDivisor    integer, count
%       .flag_trid            logical
%       .gamma                double,  Hz/T
%       .B0                   double,  tesla
%
%   ERRORS
%     - MATLAB:unrecognizedStringChoice: gradUnit, slewUnit or b1Unit is not
%       in the corresponding valid-unit list, e.g. "The value of 'gradUnit'
%       is invalid. Expected input to match one of these values: 'Hz/m',
%       'mT/m', 'rad/ms/mm'".
%     - MATLAB:InputParser:ArgumentFailedValidation: a numeric parameter is
%       not numeric ("The value of 'maxGrad' is invalid. It must satisfy the
%       function: isnumeric."), or setAsDefault/resetDefault is not a
%       logical (numeric 1/0 fails with "It must satisfy the function:
%       islogical.").
%     - MATLAB:InputParser:UnmatchedParameter: unknown parameter name.
%
%   SIDE EFFECTS
%     - 'setAsDefault', true stores the returned struct in a persistent
%       variable; subsequent mr.opts() calls in the same MATLAB session
%       return it instead of the standard defaults. This includes the
%       implicit mr.opts() calls inside other mr functions when their
%       system argument is omitted (and functions like mr.calcRfBandwidth
%       or mr.simRf that read B0/gamma this way), as well as the
%       per-parameter defaults of later parameterized mr.opts(...) calls.
%     - mr.opts('resetDefault', true) clears the stored default and
%       restores the standard defaults. 'clear functions' (or 'clear all')
%       has the same effect.
%     - Caches an inputParser in a persistent variable for performance.
%
%   NOTES
%     - 'riseTime' silently overrides 'maxSlew': when riseTime is given,
%       the output maxSlew is maxGrad/riseTime regardless of any explicitly
%       supplied 'maxSlew' value.
%     - After 'setAsDefault', a later parameterized call inherits the
%       stored values for all parameters except riseTime, which reverts to
%       [] (the maxSlew derived from it is still inherited, so the limits
%       stay consistent).
%     - Call mr.opts('resetDefault', true) without requesting an output:
%       the function returns before assigning one, so
%       sys = mr.opts('resetDefault', true) raises
%       MATLAB:unassignedOutputs (the reset itself still takes effect).
%     - The returned struct is a plain copy; modifying it does not affect a
%       stored session default.
%
%   EXAMPLE
%     % Siemens 3T-like limits, passed explicitly to the constructors
%     sys = mr.opts('MaxGrad', 28, 'GradUnit', 'mT/m', ...
%                   'MaxSlew', 150, 'SlewUnit', 'T/m/s', ...
%                   'rfRingdownTime', 20e-6, 'rfDeadTime', 100e-6, ...
%                   'adcDeadTime', 10e-6);
%     seq = mr.Sequence(sys);
%     gx = mr.makeTrapezoid('x', 'Area', 1/256e-3, 'system', sys);
%
%   SEE ALSO
%     mr.convert, mr.Sequence, mr.makeTrapezoid, mr.makeAdc

persistent defaultUserOpts
persistent defaultStandardOpts
if isempty(defaultStandardOpts)
    defaultStandardOpts=struct(...
        'maxGrad',mr.convert(40,'mT/m'),...   % Default: 40 mT/m
        'maxSlew',mr.convert(170,'T/m/s'),... % Default: 170 mT/m/ms
        'maxB1',mr.convert(20,'uT'),...	      % Default: 20 uT
        'maxFreqOffset',250e3,... % Default: +-250 kHz -- maximum frequency offset for ADC and RF; some systems may have it higher, but they are probably rare (e.g. Siemens Terra seems to accept 400kHz)
        'riseTime',[],...
        'rfDeadTime',0,...
        'rfRingdownTime',0,...
        'adcDeadTime',0,...
        'adcRasterTime',100e-9,...
        'rfRasterTime',1e-6,...
        'gradRasterTime',10e-6,...
        'blockDurationRaster',10e-6,...
        'adcSamplesLimit',0,... % 0 means no limit
        'rfSamplesLimit',0,... % 0 means no limit
        'adcSamplesDivisor',4,... % the number of which the adc.numSamples should be integer multiple
        'flag_trid', true,... % default: true; false -> can be used to ignore seq.addTRID() statements
        'gamma',42576000,...
        'B0',1.5...
    );
end

if ~isempty(defaultUserOpts)
    defaultOpts=defaultUserOpts;
else
    defaultOpts=defaultStandardOpts;
end

if isempty(varargin) % accelerate default constructor calls
    out=defaultOpts;
    return
end

persistent parser
validB1Units={'Hz','T','mT','uT'}; % todo: gauss?
validGradUnits={'Hz/m','mT/m','rad/ms/mm'};
validSlewUnits={'Hz/m/s','mT/m/ms','T/m/s','rad/ms/mm/ms'};
if isempty(parser)
    parser = inputParser;
    parser.FunctionName = 'opts';
    parser.addParamValue('gradUnit',validGradUnits{1},...
        @(x) any(validatestring(x,validGradUnits)));
    parser.addParamValue('slewUnit',validSlewUnits{1},...
        @(x) any(validatestring(x,validSlewUnits)));
    parser.addParamValue('b1Unit',validB1Units{1},...
        @(x) any(validatestring(x,validB1Units)));
    parser.addParamValue('maxGrad',[],@isnumeric);
    parser.addParamValue('maxSlew',[],@isnumeric);
    parser.addParamValue('maxB1',[],@isnumeric);
    parser.addParamValue('riseTime',[],@isnumeric);
    parser.addParamValue('maxFreqOffset',defaultOpts.maxFreqOffset,@isnumeric);
    parser.addParamValue('rfDeadTime',defaultOpts.rfDeadTime,@isnumeric);
    parser.addParamValue('rfRingdownTime',defaultOpts.rfRingdownTime,@isnumeric);
    parser.addParamValue('adcDeadTime',defaultOpts.adcDeadTime,@isnumeric);
    parser.addParamValue('adcRasterTime',defaultOpts.adcRasterTime,@isnumeric);
    parser.addParamValue('rfRasterTime',defaultOpts.rfRasterTime,@isnumeric);
    parser.addParamValue('gradRasterTime',defaultOpts.gradRasterTime,@isnumeric);
    parser.addParamValue('blockDurationRaster',defaultOpts.blockDurationRaster,@isnumeric);
    parser.addParamValue('adcSamplesLimit',defaultOpts.adcSamplesLimit,@isnumeric);
    parser.addParamValue('rfSamplesLimit',defaultOpts.rfSamplesLimit,@isnumeric);
    parser.addParamValue('adcSamplesDivisor',defaultOpts.adcSamplesDivisor,@isnumeric);
    parser.addParamValue('flag_trid',defaultOpts.flag_trid,@(x) islogical(x) || isnumeric(x));
    parser.addParamValue('gamma',defaultOpts.gamma,@isnumeric); % Hz/T
    parser.addParamValue('B0',defaultOpts.B0,@isnumeric); % T
    parser.addParamValue('setAsDefault',false,@islogical);
    parser.addParamValue('resetDefault',false,@islogical);
end
parse(parser,varargin{:});
opt = parser.Results;

if opt.resetDefault
    defaultUserOpts=[];
    parser=[];
    return;
end

if isempty(opt.maxB1)
    maxB1 = defaultOpts.maxB1;
else
    maxB1 = mr.convert(opt.maxB1,opt.b1Unit,'Hz','gamma',opt.gamma);
end
if isempty(opt.maxGrad)
    maxGrad = defaultOpts.maxGrad;
else
    maxGrad = mr.convert(opt.maxGrad,opt.gradUnit,'Hz/m','gamma',opt.gamma);
end
if isempty(opt.maxSlew)
    maxSlew=defaultOpts.maxSlew;
else
    maxSlew = mr.convert(opt.maxSlew,opt.slewUnit,'Hz/m/s','gamma',opt.gamma);
end
if ~isempty(opt.riseTime)
    %maxSlew=[];
    maxSlew=maxGrad/opt.riseTime;
end

out.maxGrad = maxGrad;
out.maxSlew = maxSlew;
out.maxB1 = maxB1;
out.maxFreqOffset = opt.maxFreqOffset;
out.riseTime = opt.riseTime;
out.rfDeadTime = opt.rfDeadTime;
out.rfRingdownTime = opt.rfRingdownTime;
out.adcDeadTime = opt.adcDeadTime;
out.adcRasterTime = opt.adcRasterTime;
out.rfRasterTime = opt.rfRasterTime;
out.gradRasterTime = opt.gradRasterTime;
out.blockDurationRaster = opt.blockDurationRaster;
out.adcSamplesLimit = opt.adcSamplesLimit;
out.rfSamplesLimit = opt.rfSamplesLimit;
out.adcSamplesDivisor = opt.adcSamplesDivisor;
out.flag_trid = logical(opt.flag_trid);
out.gamma=opt.gamma;
out.B0=opt.B0;

if opt.setAsDefault
    defaultUserOpts=out;
    parser=[];
end

end
