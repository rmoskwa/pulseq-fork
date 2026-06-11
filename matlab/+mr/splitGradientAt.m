function [varargout] = splitGradientAt(grad, timepoint, varargin)
%splitGradientAt Split a gradient event at a given time point into two parts.
%
%   PURPOSE
%     Cut a gradient event into two gradient events at the given time
%     point, with the delays of the parts adapted such that recombining
%     them with mr.addGradients produces a gradient equivalent to the
%     original. Trapezoid and extended-trapezoid inputs are returned as
%     extended trapezoids; arbitrary-gradient inputs are returned as
%     arbitrary gradients. The returned structs are consumed by
%     mr.Sequence/addBlock; the typical use is to split a gradient at a
%     block boundary, e.g. to overlap an EPI phase-encoding blip with the
%     readout plateau or to separate a slice-selection gradient from its
%     spoiler extension.
%
%   SIGNATURES
%     [g1, g2] = mr.splitGradientAt(grad, timepoint)          % uses mr.opts() defaults
%     [g1, g2] = mr.splitGradientAt(grad, timepoint, system)  % system as 3rd positional arg
%     [g1, g2] = mr.splitGradientAt(grad, timepoint, 'system', system)  % name/value
%     grads    = mr.splitGradientAt(grad, timepoint, ...)     % 1x2 struct array [g1 g2]
%
%     'timepoint' is measured from the start of the gradient event
%     including its delay and is rounded to the nearest multiple of
%     system.gradRasterTime. The delays of the returned parts are set
%     such that g2 starts where g1 ends (mr.calcDuration(g1) ==
%     g2.delay); when the parts go into different blocks, adjust the
%     delays manually.
%
%   INPUTS
%     grad       [required]  struct, gradient event to split: trapezoid
%                            (type 'trap', from mr.makeTrapezoid) or
%                            extended trapezoid / arbitrary gradient
%                            (type 'grad', from mr.makeExtendedTrapezoid
%                            or mr.makeArbitraryGrad). Must not carry an
%                            'id' field, i.e. must not yet be registered
%                            with a sequence.
%     timepoint  [required]  double, cut time, seconds, measured from the
%                            start of the event (including grad.delay);
%                            rounded to the nearest system.gradRasterTime
%     system     [optional]  struct from mr.opts; defaults to mr.opts()
%                            if omitted (passing [] explicitly is
%                            rejected by the parser)
%
%   OUTPUT
%     g1 (part before the cut) and g2 (part after the cut); with a single
%     output argument, a 1x2 struct array [g1 g2] instead.
%
%     For 'trap' and extended-trapezoid inputs both parts are extended
%     trapezoids created by mr.makeExtendedTrapezoid, structs with fields
%     (in order returned by fieldnames):
%       .type       char,    always 'grad'
%       .channel    char,    'x' | 'y' | 'z', copied from the input
%       .waveform   column vector, Hz/m, amplitudes at the breakpoints
%       .delay      double,  seconds; g1 keeps grad.delay, g2.delay is
%                            grad.delay + timepoint
%       .tt         column vector, seconds, breakpoint times relative
%                            to .delay
%       .shape_dur  double,  seconds, duration of the shape
%       .area       double,  1/m, area of the part; g1.area + g2.area
%                            equals the original area
%       .first      double,  Hz/m, amplitude at the start of the part
%       .last       double,  Hz/m, amplitude at the end of the part;
%                            g1.last == g2.first == amplitude at the cut
%
%     For arbitrary-gradient inputs both parts are copies of the input
%     struct with .waveform/.tt split at the cut, so the field order
%     follows mr.makeArbitraryGrad:
%       .type, .channel, .waveform, .delay, .area, .tt, .shape_dur,
%       .first, .last
%     Same meanings and units as above, except .area: both parts keep
%     the area value of the ORIGINAL whole gradient; it is not
%     recomputed for the parts.
%
%   ERRORS
%     - 'attempting to split readily registered object! please register
%       objects after calling this function or deregister the argument
%       by calling rmfield(...,'id')': the input gradient has an 'id'
%       field (it was already registered with a sequence).
%     - 'Splitting of unsupported event.': grad.type is neither 'grad'
%       nor 'trap'. Events lacking a 'channel' field (e.g. RF or ADC
%       events) fail earlier with 'Unrecognized field name "channel"'.
%     - 'trying to place the splitting time point after the end of the
%       gradient': for trapezoid and extended-trapezoid inputs, the
%       (rounded) timepoint is at or beyond the end of the gradient.
%       Arbitrary-gradient inputs do not raise this error (see NOTES).
%
%   NOTES
%     - If timepoint is not on the gradient raster it is rounded to the
%       nearest raster edge and a warning is issued: 'splitting the
%       gradint at a point that is not on a gradient raster edge,
%       substantial rounding is applied' (typo is in the code).
%     - For trapezoid inputs, delay, riseTime, flatTime and fallTime are
%       silently rounded to the nearest gradRasterTime before splitting.
%     - The amplitude at the cut is obtained by linear interpolation;
%       g1.last and g2.first are both set to this value.
%     - If the cut falls inside the leading delay of the gradient, the
%       delay is converted into an explicit zero-amplitude segment: g1
%       becomes an all-zero gradient with delay 0 lasting until the cut,
%       and g2 (delay == timepoint) starts with the remaining
%       zero-amplitude segment followed by the original waveform.
%     - Arbitrary gradients: a cut at or before the first sample or at
%       or after the last sample does not split; the input gradient is
%       returned unchanged as a single struct. If two output arguments
%       were requested in this case, MATLAB raises 'Output argument
%       "varargout{2}" (and possibly others) not assigned ...'.
%     - Arbitrary gradients with 2x oversampling ('oversampling' option
%       of mr.makeArbitraryGrad) are supported; the cut index accounts
%       for the denser sampling.
%     - Splitting a trapezoid at timepoint 0 fails inside
%       mr.makeExtendedTrapezoid with 'At least one of the given times
%       must be non-zero.'.
%     - Caches an inputParser in a persistent variable for performance;
%       no other global state.
%
%   EXAMPLE
%     sys = mr.opts('MaxGrad', 30, 'GradUnit', 'mT/m', ...
%                   'MaxSlew', 170, 'SlewUnit', 'T/m/s');
%     Nx = 256;  fov = 256e-3;  deltak = 1/fov;
%     gro = mr.makeTrapezoid('x', sys, 'FlatArea', Nx*deltak, ...
%                            'FlatTime', 3.2e-3);
%     % Cut at the end of the flat top: gro1 is ramp-up plus flat top,
%     % groSp is the fall ramp, e.g. to be extended into a spoiler
%     [gro1, groSp] = mr.splitGradientAt(gro, gro.riseTime + gro.flatTime, sys);
%
%   SEE ALSO
%     mr.splitGradient, mr.addGradients, mr.makeExtendedTrapezoid,
%     mr.makeTrapezoid, mr.makeArbitraryGrad, mr.calcDuration,
%     mr.Sequence/addBlock, mr.opts
%
%   Maxim Zaitsev <maxim.zaitsev@uniklinik-freiburg.de>
%   Stefan Kroboth <stefan.kroboth@uniklinik-freiburg.de>

persistent parser

if isempty(parser)
    parser = mr.aux.InputParserCompat;
    parser.FunctionName = 'splitGradientAt';
	parser.addRequired('grad', @isstruct);
    parser.addRequired('timepoint', @isnumeric);
    parser.addOptional('system', [], @isstruct);
end
parse(parser, grad, timepoint, varargin{:});
opt = parser.Results;

if isfield(grad,'id')
    error('attempting to split readily registered object! please register objects after calling this function or deregister the argument by calling rmfield(...,''id'')');
end

if isempty(opt.system)
    system=mr.opts();
else
    system=opt.system;
end

gradRasterTime = system.gradRasterTime;
    
% round the time point to the gradient raster;
timeindex = round(timepoint / gradRasterTime);
if abs(timepoint-timeindex*gradRasterTime)>1e-6
    warning('splitting the gradint at a point that is not on a gradient raster edge, substantial rounding is applied');
end
timepoint = timeindex * gradRasterTime;
timeindex = timeindex + 1; % convert to Matlab convention

ch = grad.channel;

if strcmp(grad.type, 'grad')
    % check if we have an arbitrary gradient or an exended trapezoid
    if abs(grad.tt(1)-0.5*gradRasterTime)<1e-10
        % it can be an arbitrary gradient or arbitrary gradient with oversampling
        isArb=all(abs(grad.tt(2:end)-grad.tt(1:end-1)-gradRasterTime)<1e-10);
        isArbOs=all(abs(grad.tt(2:end)-grad.tt(1:end-1)-gradRasterTime*0.5)<1e-10);
        if isArb || isArbOs
            if isArbOs
                % update timeindex to account for dencier sampling
                timeindex = (timeindex-1)*2; 
            end
            % arbitrary gradient -- the most trivial conversion
            % if timepoint is out of range we have nothing to do
            if timeindex == 1 || timeindex >= length(grad.tt)
                varargout{1} = grad;
            else
                grad1=grad;
                grad2=grad;
                if isArbOs
                    grad1.last=grad.waveform(timeindex);
                else
                    grad1.last=0.5*(grad.waveform(timeindex-1)+grad.waveform(timeindex)); % FIXME: retrive the double-sampling point (e.g. the corner of the trapezoid)
                end
                grad2.first=grad1.last;
                grad2.delay=grad.delay + timepoint;
                grad1.tt=grad.tt(1:(timeindex-1));
                grad1.waveform=grad.waveform(1:(timeindex-1));
                if isArbOs
                    grad2.tt=grad.tt(timeindex+1:end) - timepoint;
                    grad2.waveform=grad.waveform(timeindex+1:end);
                else
                    grad2.tt=grad.tt(timeindex:end) - timepoint;
                    grad2.waveform=grad.waveform(timeindex:end);
                end
			    grad1.shape_dur = grad1.tt(end) - grad1.tt(1) + gradRasterTime;
                grad2.shape_dur = grad2.tt(end) - grad2.tt(1) + gradRasterTime;
    
                if nargout==1
                    varargout{1} = [grad1 grad2];
                else
                    varargout{1} = grad1;
                    varargout{2} = grad2;
                end
            end
            %figure; plot(grad.tt, grad.waveform); hold on; plot(grad1.tt, grad1.waveform); plot(grad2.delay+grad2.tt, grad2.waveform);
            return; % early return to protect the subsequent code
        end
    end

    % we have an extended trapezoid (by excluding arbitrary grad) -- excellent choice!
    times      = grad.tt';
    amplitudes = grad.waveform'; % QC: to match the matrix size for times1 and amplitudes1 below. 2025.01.02
    
elseif strcmp(grad.type, 'trap')    
    grad.delay    = round(grad.delay   /gradRasterTime)*gradRasterTime; % MZ: was ceil
    grad.riseTime = round(grad.riseTime/gradRasterTime)*gradRasterTime; % MZ: was ceil
    grad.flatTime = round(grad.flatTime/gradRasterTime)*gradRasterTime; % MZ: was ceil
    grad.fallTime = round(grad.fallTime/gradRasterTime)*gradRasterTime; % MZ: was ceil
    
    % prepare the extended trapezoid structure
    if grad.flatTime == 0
        times      = [0 grad.riseTime  grad.riseTime+grad.fallTime];
        amplitudes = [0 grad.amplitude 0];
    else
        times      = [0 grad.riseTime  grad.riseTime+grad.flatTime grad.riseTime+grad.flatTime+grad.fallTime];
        amplitudes = [0 grad.amplitude grad.amplitude              0];
    end
else
    error('Splitting of unsupported event.');
end

% if the cutline is behind the gradient there is no second gradient to create
if timepoint >= grad.delay+times(end)
    error('trying to place the splitting time point after the end of the gradient');
end

% now we have everything in the extended trapezoid structure

% if the cutline goes through the delay we need special treatment
if timepoint < grad.delay
    times=[0 grad.delay+times];
    amplitudes = [0 amplitudes];
    grad.delay=0;
else
    timepoint = timepoint - grad.delay;
end

% sample at timepoint
amp_tp=interp1(times, amplitudes, timepoint, 'linear'); % MZ: interp1() is not OK here for the corner situation TODO: fixme! (e.g. by restoring the corners as done in waveforms_and_times())
% split the data
teps=1e-10; % we need this because of the rounding problems
times1 = [ times(times<timepoint-teps) timepoint ];
amplitudes1 = [ amplitudes(times<timepoint-teps) amp_tp ];
times2 = [ timepoint times(times>timepoint+teps) ] - timepoint;
amplitudes2 = [ amp_tp amplitudes(times>timepoint+teps) ];

% recreate gradients
grad1 = mr.makeExtendedTrapezoid(ch, 'system', system, 'times', times1,...
                                  'amplitudes', amplitudes1, ...
                                  'skip_check', true); 
grad1.delay = grad.delay;
grad2 = mr.makeExtendedTrapezoid(ch, 'system', system, 'times', times2,...
                                  'amplitudes', amplitudes2, ...
                                  'skip_check', true); 
grad2.delay = timepoint + grad.delay;

%grads = [grad1 grad2];
if nargout==1
    varargout{1} = [grad1 grad2];
else
    varargout{1} = grad1;
    varargout{2} = grad2;
end

end
