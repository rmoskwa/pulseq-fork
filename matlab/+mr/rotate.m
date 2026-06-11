function [varargout] = rotate(raxis, angle, varargin)
%rotate Rotate gradient events about one of the axes x, y or z.
%
%   PURPOSE
%     Rotates gradient events (trapezoid or arbitrary) about the given
%     axis by the specified angle, e.g. to play out radial spokes or
%     spiral arms at successive projection angles. Gradients parallel to
%     the rotation axis and non-gradient objects (RF, ADC, delays, ...)
%     are passed through unchanged. Rotated components that land on the
%     same channel are summed with mr.addGradients. The returned events
%     are consumed by mr.Sequence/addBlock, either as a cell array or as
%     an explicit list.
%
%   SIGNATURES
%     evs       = mr.rotate(axis, angle, e1, e2, ...)             % cell array out
%     [o1, ...] = mr.rotate(axis, angle, e1, e2, ...)             % explicit list out
%     evs       = mr.rotate(axis, angle, 'system', sys, e1, ...)  % system first
%     evs       = mr.rotate(axis, angle, e1, ..., 'system', sys)  % system last
%     evs       = mr.rotate(axis, angle, evCell)                  % cell array in
%     evs       = mr.rotate(axis, angle, block)                   % block struct in
%
%     The 'system', sys pair may appear only at the very beginning or the
%     very end of the object list, not in the middle; the keyword is
%     case-insensitive. The cell-array input form enables nested calls,
%     e.g. mr.rotate('z', phi, mr.rotate('y', theta, g)).
%
%   INPUTS
%     axis       [required]    char, 'x' | 'y' | 'z', the rotation axis.
%     angle      [required]    double scalar, rotation angle, radians.
%                              A positive angle rotates right-handedly
%                              about the axis (x toward y for axis 'z',
%                              y toward z for 'x', z toward x for 'y'),
%                              matching the standard rotation matrices
%                              and mr.rotate3D.
%     e1, e2...  [required]    Pulseq event structs. Gradient events (type
%                              'trap' or 'grad') on the two channels
%                              perpendicular to axis are rotated; all
%                              other objects (RF, ADC, delays, triggers,
%                              gradients on the rotation axis, numeric
%                              values) are passed through unchanged, and
%                              empty entries are silently dropped.
%                              Alternatively a single cell array of events
%                              (e.g. the output of a nested mr.rotate
%                              call) or a block struct as returned by
%                              mr.Sequence/getBlock (decomposed internally
%                              with mr.block2events).
%     'system'   [name/value]  struct from mr.opts, used when rotated
%                              components landing on the same channel are
%                              combined with mr.addGradients; if omitted,
%                              mr.addGradients falls back to mr.opts()
%                              defaults.
%
%   OUTPUT
%     The same events with the gradients rotated, reordered: passed-through
%     objects first (in input order), then the rotated gradient events (at
%     most one per channel) last. The number of requested outputs selects
%     the form:
%       - a single output: a cell array of the events, which
%         mr.Sequence/addBlock accepts directly;
%       - multiple outputs: the events assigned in the same order; if
%         fewer outputs than events are requested, the trailing events
%         (i.e. the rotated gradients) are lost with a warning.
%     Properties of the rotated gradients:
%       - a rotated gradient's projections are scaled by cos(angle) /
%         sin(angle); if only one input gradient feeds a channel, the
%         result keeps its type ('trap' stays 'trap') with amplitude and
%         area scaled; if two inputs feed the same channel, they are
%         summed with mr.addGradients and the result is generally an
%         arbitrary gradient (type 'grad');
%       - near-zero components (below 1e-6 of the largest rotated
%         gradient amplitude) are eliminated, so the number of returned
%         events varies with angle (e.g. a 90-degree rotation about z
%         turns a single x gradient into a single y gradient);
%       - the 'id' field is removed from rotated gradients (they are new
%         objects); passed-through events keep their 'id' if present.
%
%   ERRORS
%     - 'incorrect axis specification': axis is not 'x', 'y' or 'z'.
%     - 'Rotation angle needs to be a scalar value': angle is not a
%       numeric scalar.
%     - 'Error parsing input parameters, keyword 'system' is not followed
%       by a valid system struct': the argument after the 'system' keyword
%       is not a struct with a gradRasterTime field.
%
%   NOTES
%     - Output order differs from input order: rotated gradients always
%       move to the end of the returned list. With the explicit-list
%       output form, request enough outputs (or use the single cell-array
%       output form), otherwise the rotated gradients are dropped with the
%       warning 'insufficient number of return parameters, some rotated
%       gradient components might go lost'.
%     - At least one event object must be supplied after angle; otherwise
%       the function fails with a MATLAB index error.
%     - In the block-struct input form the block duration is passed
%       through as a numeric entry in the output, which
%       mr.Sequence/addBlock interprets as the required block duration.
%     - Pass 'system' whenever two input gradients are perpendicular to
%       the rotation axis (so their rotated components are summed), to
%       make mr.addGradients use your raster and limits instead of
%       mr.opts() defaults.
%
%   EXAMPLE
%     sys = mr.opts('MaxGrad', 30, 'GradUnit', 'mT/m', ...
%                   'MaxSlew', 170, 'SlewUnit', 'T/m/s');
%     fov = 250e-3;  Nx = 64;  deltak = 1/fov;
%     gx  = mr.makeTrapezoid('x', sys, 'FlatArea', Nx*deltak, 'FlatTime', 3.2e-3);
%     adc = mr.makeAdc(Nx, sys, 'Duration', gx.flatTime, 'Delay', gx.riseTime);
%     seq = mr.Sequence(sys);
%     Nspokes = 8;   % radial readout: one spoke per repetition
%     for i = 1:Nspokes
%         phi = (i-1)*pi/Nspokes;
%         seq.addBlock(mr.rotate('z', phi, gx, adc, 'system', sys));
%     end
%
%   SEE ALSO
%     mr.rotate3D, mr.scaleGrad, mr.addGradients, mr.block2events,
%     mr.Sequence/addBlock
%
%   Maxim Zaitsev <maxim.zaitsev@uniklinik-freiburg.de>

axes={'x', 'y', 'z'};

% cycle through the objects and rotate gradients non-parallel to the
% given rotation axis. Rotated gradients assigned to the same axis are then
% added together.

% first create indexes of the objects to be bypassed or rotated
irotate1=[];
irotate2=[];
ibypass=[];
axes2rot=axes(~strcmp(axes,raxis));
if length(axes2rot)~=2
    error('incorrect axis specification');
end
if strcmp('y',raxis)
    axes2rot=axes2rot(end:-1:1); % we need to reverse the list to preserve the correct handiness of the rotation matrix
end

if ~isscalar(angle) || ~isnumeric(angle)
    error('Rotation angle needs to be a scalar value');
end

% parse out the optional parameter 'system', which can only be at the beginning
% or in the end of the optional parameters
system=[];
if ischar(varargin{1}) && strcmp(lower(varargin{1}),'system')
    if ~isstruct(varargin{2}) || ~isfield(varargin{2},'gradRasterTime')
        error('Error parsing input parameters, keyword ''system'' is not followed by a valid system struct');
    end
    system=varargin{2};
    varargin=varargin(3:end);
elseif length(varargin)>1 && ischar(varargin{end-1}) && strcmp(lower(varargin{end-1}),'system')
    if ~isstruct(varargin{end}) || ~isfield(varargin{end},'gradRasterTime')
        error('Error parsing input parameters, keyword ''system'' is not followed by a valid system struct');
    end
    system=varargin{end};
    varargin=varargin(1:end-2);
end
% make this function accept ready-made blocks
if isstruct(varargin{1}) && isfield(varargin{1}, 'rf') 
    varargin=mr.block2events(varargin);    
end
% we need this to allow for nested mr.rotate() calls
if 1==length(varargin) && iscell(varargin{1})
    va=varargin{1}; 
else
    va=varargin;
end

for i=1:length(va)
    par = va{i};
    if isempty(par)
        continue;
    end
    if isnumeric(par) || ...
            ((~strcmp(par.type,'grad') && ...
             ~strcmp(par.type,'trap')) || ...
            strcmp(par.channel, raxis))%['g' axis]
        ibypass=[ibypass i];
    else
        if strcmp(par.channel, axes2rot(1)) %['g' axes2rot(1)]
            irotate1=[irotate1 i];
        else
            if (strcmp(par.channel, axes2rot(2))) %['g' axes2rot(2)]
                irotate2=[irotate2 i];
            else
                ibypass=[ibypass i]; % should never happen
            end
        end
    end
end

% now every gradient to be rotated generates two new gradients, one on the
% original axis and one on the other from the axes2rot list

rotated1=cell(1,length(irotate1)+length(irotate2));
rotated2=cell(1,length(irotate1)+length(irotate2));
max_mag=0; % measure of the relevant amplitude
for i=1:length(irotate1)
    g=va{irotate1(i)};
    if isfield(g,'id'), g=rmfield(g,'id'); end
    max_mag=max(max_mag, getGradAbsMag(g));
    rotated1{i}=mr.scaleGrad(g,cos(angle));
    g=mr.scaleGrad(g,sin(angle));
    g.channel=axes2rot{2};
    rotated2{i}=g;
end
o=length(irotate1);
for i=1:length(irotate2)
    g=va{irotate2(i)};
    if isfield(g,'id'), g=rmfield(g,'id'); end
    max_mag=max(max_mag, getGradAbsMag(g));
    rotated2{i+o}=mr.scaleGrad(g,cos(angle));
    g=mr.scaleGrad(g,-sin(angle));
    g.channel=axes2rot{1};
    rotated1{i+o}=g;
end

% eliminate zero-amplitude gradients
thresh=1e-6*max_mag;
for i=length(rotated1):-1:1
    if getGradAbsMag(rotated1{i})<thresh
        rotated1(i)=[];
    end
end
for i=length(rotated2):-1:1
    if getGradAbsMag(rotated2{i})<thresh
        rotated2(i)=[];
    end
end

g=cell(1,2);
% now we add gradients on the corresponding axis together
if (length(rotated1)>1)
    if isempty(system)
        g{1}=mr.addGradients(rotated1);
    else
        g{1}=mr.addGradients(rotated1,system);
    end
else
    if (~isempty(rotated1))
        g{1}=rotated1{1};
    end
end

if (length(rotated2)>1)
    if isempty(system)
        g{2}=mr.addGradients(rotated2);
    else
        g{2}=mr.addGradients(rotated2,system);
    end
else
    if (~isempty(rotated2))
        g{2}=rotated2{1};
    end
end

% eliminate zero-amplitude gradients
for i=length(g):-1:1
    if isempty(g{i}) || getGradAbsMag(g{i})<thresh
        g(i)=[];
    end
end

% export
bypass=va(ibypass);
out={bypass{:},g{:}}; 

nout = nargout;
varargout = cell(1,nout);
if nout==1 
    varargout{1}=out;
else
    nr=min(nout,length(out));
    if nout<length(out) 
        warning('insufficient number of return parameters, some rotated gradient components might go lost');
    end
    for k=1:nr
        varargout{k}=out{k};
    end
end

end


function [out] = getGradAbsMag(grad)
    if strcmp(grad.type,'trap')
        out=abs(grad.amplitude);
    else
        out=max(abs(grad.waveform));
    end
end
