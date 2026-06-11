function [grads] = splitGradient(grad, varargin)
%splitGradient Split a trapezoidal gradient into ramp-up, flat top and ramp-down.
%
%   PURPOSE
%     Decompose a trapezoid gradient event into its parts (ramp-up, flat
%     top, ramp-down), each returned as an extended-trapezoid gradient
%     object. The delays of the parts are set such that recombining them
%     with mr.addGradients produces a gradient equivalent to the input.
%     The returned structs are consumed by mr.Sequence/addBlock; the
%     typical use is to modify or recombine a subset of the parts, e.g.
%     to merge the ramp-down with a subsequent rephaser or spoiler. To
%     cut a gradient at an arbitrary time point instead, use
%     mr.splitGradientAt.
%
%   SIGNATURES
%     grads = mr.splitGradient(grad)                    % uses mr.opts() defaults
%     grads = mr.splitGradient(grad, system)            % system as 2nd positional arg
%     grads = mr.splitGradient(grad, 'system', system)  % name/value
%
%     Only trapezoid inputs (type 'trap', from mr.makeTrapezoid) are
%     supported. The result is a 1x3 struct array [rampUp flatTop
%     rampDown], or 1x2 [rampUp rampDown] when the flat time is zero
%     (triangular gradient).
%
%   INPUTS
%     grad    [required]  struct, trapezoid gradient event (type 'trap',
%                         from mr.makeTrapezoid). Extended-trapezoid and
%                         arbitrary gradients (type 'grad') are not
%                         supported; see mr.splitGradientAt.
%     system  [optional]  struct from mr.opts; defaults to mr.opts() if
%                         omitted (passing [] explicitly is rejected by
%                         the parser)
%
%   OUTPUT
%     grads  1x3 struct array [rampUp flatTop rampDown] of extended-
%     trapezoid gradient events created by mr.makeExtendedTrapezoid; 1x2
%     [rampUp rampDown] when the (rounded) flat time is zero. Each
%     element is a struct with fields (in order returned by fieldnames):
%       .type       char,    always 'grad'
%       .channel    char,    'x' | 'y' | 'z', copied from the input
%       .waveform   column vector, Hz/m, amplitudes at the breakpoints
%       .delay      double,  seconds; rampUp keeps grad.delay, flatTop
%                            starts at grad.delay + riseTime, rampDown
%                            at mr.calcDuration(grad) - fallTime
%       .tt         column vector, seconds, breakpoint times relative
%                            to .delay
%       .shape_dur  double,  seconds, duration of the part: riseTime,
%                            flatTime or fallTime respectively
%       .area       double,  1/m, area of the part; the part areas sum
%                            to the area of the input
%       .first      double,  Hz/m, amplitude at the start of the part:
%                            0 for rampUp, grad.amplitude otherwise
%       .last       double,  Hz/m, amplitude at the end of the part:
%                            0 for rampDown, grad.amplitude otherwise
%
%   ERRORS
%     - 'Splitting of arbitrary gradients is not implemented yet.':
%       grad.type is 'grad' (extended trapezoid or arbitrary gradient).
%     - 'Splitting of unsupported event.': grad.type is neither 'trap'
%       nor 'grad' (e.g. an RF, ADC or delay event).
%
%   NOTES
%     - delay, riseTime, flatTime and fallTime of the input are silently
%       rounded to the nearest multiple of system.gradRasterTime before
%       splitting; the part delays and durations reflect the rounded
%       values.
%     - To recombine parts, pass them to mr.addGradients as a cell
%       array, e.g. mr.addGradients({grads(1), grads(2)}, sys); passing
%       the struct array directly is rejected there.
%     - Unlike mr.splitGradientAt, this function accepts gradients that
%       already carry an 'id' field (registered with a sequence); the
%       returned parts are newly created and carry no 'id'.
%     - Caches an inputParser in a persistent variable for performance;
%       no other global state.
%
%   EXAMPLE
%     sys = mr.opts('MaxGrad', 30, 'GradUnit', 'mT/m', ...
%                   'MaxSlew', 170, 'SlewUnit', 'T/m/s');
%     Nx = 256;  fov = 256e-3;  deltak = 1/fov;
%     gro = mr.makeTrapezoid('x', sys, 'FlatArea', Nx*deltak, ...
%                            'FlatTime', 3.2e-3);
%     parts = mr.splitGradient(gro, sys);  % [rampUp flatTop rampDown]
%     % keep ramp-up plus flat top together, e.g. to end the readout
%     % block at the start of the ramp-down
%     g1 = mr.addGradients({parts(1), parts(2)}, sys);
%
%   SEE ALSO
%     mr.splitGradientAt, mr.addGradients, mr.makeExtendedTrapezoid,
%     mr.makeTrapezoid, mr.calcDuration, mr.Sequence/addBlock, mr.opts
%
%   Stefan Kroboth <stefan.kroboth@uniklinik-freiburg.de>

persistent parser

if isempty(parser)
    parser = mr.aux.InputParserCompat;
    parser.FunctionName = 'splitGradient';
	parser.addRequired('grad', @isstruct);
    parser.addOptional('system', [], @isstruct);
end
parse(parser, grad, varargin{:});
opt = parser.Results;

if isempty(opt.system)
    system=mr.opts();
else
    system=opt.system;
end

gradRasterTime = system.gradRasterTime;
total_length = mr.calcDuration(grad);

if strcmp(grad.type, 'trap')
    ch = grad.channel;
    grad.delay    = round(grad.delay   /gradRasterTime)*gradRasterTime; % MZ: was ceil
    grad.riseTime = round(grad.riseTime/gradRasterTime)*gradRasterTime; % MZ: was ceil
    grad.flatTime = round(grad.flatTime/gradRasterTime)*gradRasterTime; % MZ: was ceil
    grad.fallTime = round(grad.fallTime/gradRasterTime)*gradRasterTime; % MZ: was ceil
    
    % ramp up
    times = [0, grad.riseTime];
    amplitudes = [0 grad.amplitude];
    rampup = mr.makeExtendedTrapezoid(ch, 'system', system, 'times', times,...
                                      'amplitudes', amplitudes, ...
                                      'skip_check', true);
    rampup.delay = grad.delay;
%     rampup.t = rampup.t;


    % ramp down
    times = [0, grad.fallTime];
    amplitudes = [grad.amplitude 0];
    rampdown = mr.makeExtendedTrapezoid(ch, 'system', system, 'times', times,...
                                        'amplitudes', amplitudes, ...
                                        'skip_check', true);
    rampdown.delay = total_length - grad.fallTime;
    %rampdown.t = rampdown.t*gradRasterTime;
    
    % flattop
    if grad.flatTime > eps
        times = [0, grad.flatTime];
        amplitudes = [grad.amplitude grad.amplitude ];
        flattop = mr.makeExtendedTrapezoid(ch, 'system', system, 'times', times,...
                                            'amplitudes', amplitudes, ...
                                            'skip_check', true);
        flattop.delay = (grad.delay + grad.riseTime); 
    else
        % triangle -- no flatTop
        flattop=[];
    end

    grads = [rampup flattop rampdown];
elseif strcmp(grad.type, 'grad')
    error('Splitting of arbitrary gradients is not implemented yet.');
else
    error('Splitting of unsupported event.');
end

end
