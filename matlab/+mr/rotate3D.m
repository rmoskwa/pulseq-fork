function [varargout] = rotate3D(rotation, varargin)
%rotate3D Rotate gradient events by a 3D rotation (matrix, quaternion or angles).
%
%   PURPOSE
%     Rotates gradient events (trapezoid or arbitrary) by an arbitrary 3D
%     rotation, given as a 3x3 rotation matrix, a unit quaternion, a polar
%     angle pair [phi, theta], or a single z-rotation angle phi. Typical
%     use is playing out 3D radial spokes or rotated readouts. Non-gradient
%     objects (RF, ADC, delays, ...) are passed through unchanged. Rotated
%     components that land on the same channel are summed with
%     mr.addGradients. The returned events are consumed by
%     mr.Sequence/addBlock, either as a cell array or as an explicit list.
%     For a pure rotation about z, mr.rotate can be faster.
%
%   SIGNATURES
%     evs       = mr.rotate3D(rotMat, e1, e2, ...)              % 3x3 matrix
%     evs       = mr.rotate3D(q, e1, e2, ...)                   % quaternion [w x y z]
%     evs       = mr.rotate3D([phi theta], e1, e2, ...)         % polar angles, radians
%     evs       = mr.rotate3D(phi, e1, e2, ...)                 % about z, radians
%     [o1, ...] = mr.rotate3D(rotation, e1, e2, ...)            % explicit list out
%     evs       = mr.rotate3D(rotation, 'system', sys, e1, ...) % system first
%     evs       = mr.rotate3D(rotation, e1, ..., 'system', sys) % system last
%     evs       = mr.rotate3D(rotation, evCell)                 % cell array in
%     evs       = mr.rotate3D(rotation, block)                  % block struct in
%
%     The rotation format is detected from the size of the first argument:
%     3x3 -> matrix, 4 elements -> quaternion, 2 elements -> [phi, theta],
%     scalar -> phi about z. The 'system', sys pair may appear only at the
%     very beginning or the very end of the object list, not in the
%     middle; the keyword is case-insensitive. At most one gradient per
%     channel may be passed.
%
%   INPUTS
%     rotation   [required]    one of:
%                              - 3x3 double, rotation matrix R; gradients
%                                transform as g_out = R * g_in (rows are
%                                the output channels x, y, z). R is not
%                                checked for orthonormality but applied
%                                verbatim.
%                              - 4-element double, unit quaternion with
%                                the scalar component first, [w x y z].
%                                NOT validated or normalized: a non-unit
%                                quaternion silently distorts the
%                                gradient amplitudes.
%                              - 2-element double, [phi, theta], radians:
%                                rotation about y by theta followed by
%                                rotation about z by phi, i.e.
%                                R = Rz(phi)*Ry(theta); maps the z axis
%                                to the spherical direction
%                                (sin(theta)cos(phi), sin(theta)sin(phi),
%                                cos(theta)). phi must be in [-pi, 2*pi),
%                                theta in [-pi, pi].
%                              - double scalar, phi, radians: right-handed
%                                rotation about z (x toward y), same
%                                convention as mr.rotate('z', phi, ...).
%                                phi must be in [-pi, 2*pi).
%     e1, e2...  [required]    Pulseq event structs. Gradient events (type
%                              'trap' or 'grad') are rotated, at most one
%                              per channel; all other objects (RF, ADC,
%                              delays, triggers, numeric values) are
%                              passed through unchanged, and empty entries
%                              are silently dropped. Alternatively a
%                              single cell array of events (e.g. the
%                              output of a nested mr.rotate3D or mr.rotate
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
%     most one per channel, in channel order x, y, z) last. The number of
%     requested outputs selects the form:
%       - a single output: a cell array of the events, which
%         mr.Sequence/addBlock accepts directly;
%       - multiple outputs: the events assigned in the same order; if
%         fewer outputs than events are requested, the trailing events
%         (i.e. the rotated gradients) are lost with a warning.
%     Properties of the rotated gradients:
%       - each output channel j is the sum over input channels i of the
%         input gradients scaled by R(j,i); if only one input contributes
%         to a channel, the result keeps its type ('trap' stays 'trap')
%         with amplitude and area scaled; if several contribute, they are
%         summed with mr.addGradients and the result is generally an
%         arbitrary gradient (type 'grad'); matrix elements below 1e-6 in
%         magnitude are skipped;
%       - output gradients with amplitude below 1e-6 of the largest input
%         gradient amplitude are eliminated, so the number of returned
%         events varies with the rotation;
%       - the 'id' field is removed from ALL gradient inputs, even from a
%         gradient the rotation leaves numerically unchanged (unlike
%         mr.rotate, which bypasses gradients parallel to the rotation
%         axis); passed-through non-gradient events keep their 'id'.
%
%   ERRORS
%     - makeRotation:invalidTheta: 'rotation angle phi (X) is invalid.
%       should be within [-pi,2*pi] radians': phi out of range in the
%       scalar or [phi, theta] form (note the upper bound is exclusive,
%       phi = 2*pi is rejected; the error id says Theta but the check
%       guards phi).
%     - makeRotation:invalidPhi: 'rotation angle theta (X) is invalid.
%       should be within [-pi,pi] radians': theta out of range in the
%       [phi, theta] form (id and message are swapped, as above).
%     - 'The parameter 'rotation' must either bi a 3x3 matrix or a
%       quaternion' (typo is literal): rotation matches none of the four
%       accepted formats.
%     - 'More than one gradient on the same axis X provided': two gradient
%       events on the same channel were passed.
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
%     - The scalar form is equivalent to mr.rotate('z', phi, ...) but
%       restricted to phi in [-pi, 2*pi), while mr.rotate accepts any
%       angle. The matrix and quaternion forms have no range checks.
%     - At least one event object must be supplied after rotation;
%       otherwise the function fails with a MATLAB index error.
%     - In the block-struct input form the block duration is passed
%       through as a numeric entry in the output, which
%       mr.Sequence/addBlock interprets as the required block duration.
%     - Pass 'system' whenever several input gradients may contribute to
%       the same output channel, to make mr.addGradients use your raster
%       and limits instead of mr.opts() defaults.
%
%   EXAMPLE
%     sys = mr.opts('MaxGrad', 30, 'GradUnit', 'mT/m', ...
%                   'MaxSlew', 170, 'SlewUnit', 'T/m/s');
%     fov = 250e-3;  Nx = 64;  deltak = 1/fov;
%     gz  = mr.makeTrapezoid('z', sys, 'FlatArea', Nx*deltak, 'FlatTime', 3.2e-3);
%     adc = mr.makeAdc(Nx, sys, 'Duration', gz.flatTime, 'Delay', gz.riseTime);
%     seq = mr.Sequence(sys);
%     Nspokes = 8;   % 3D radial: tilt the z readout with [phi, theta]
%     for i = 1:Nspokes
%         phi   = (i-1)*2*pi/Nspokes;
%         theta = pi/2 - (i-1)*pi/(2*Nspokes);
%         seq.addBlock(mr.rotate3D([phi, theta], gz, adc, 'system', sys));
%     end
%
%   SEE ALSO
%     mr.rotate, mr.makeRotation, mr.scaleGrad, mr.addGradients,
%     mr.block2events, mr.Sequence/addBlock
%
%   Maxim Zaitsev <maxim.zaitsev@uniklinik-freiburg.de>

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

% detect rotation matrix or quaternion formats
if size(rotation)==[3 3]
    rotMat=rotation;
elseif length(rotation)==4
    rotMat=mr.aux.quat.toRotMat(rotation);
elseif length(rotation)==2
    % phi & theta
    phi = rotation(1);
    theta = rotation(2);
    assert( ( phi >= -pi ) && ( phi < 2*pi) , 'makeRotation:invalidTheta',...
        'rotation angle phi (%.2f) is invalid. should be within [-pi,2*pi] radians',phi);
    assert( ( theta >= -pi ) && ( theta <= pi) , 'makeRotation:invalidPhi',...
        'rotation angle theta (%.2f) is invalid. should be within [-pi,pi] radians',theta);
    q1=[cos(theta/2) 0 sin(theta/2) 0]; % y axis
    q2=[cos(phi/2) 0 0 sin(phi/2)]; % z axis
    rotQuaternion=mr.aux.quat.multiply(q2,q1); % ok, looks like the order is right
    rotMat=mr.aux.quat.toRotMat(rotQuaternion);
elseif numel(rotation)==1
    % phi 
    phi = rotation;
    assert( ( phi >= -pi ) && ( phi < 2*pi) , 'makeRotation:invalidTheta',...
        'rotation angle phi (%.2f) is invalid. should be within [-pi,2*pi] radians',phi);
    q=[cos(phi/2) 0 0 sin(phi/2)]; % z axis
    rotMat=mr.aux.quat.toRotMat(q);
else
    error('The parameter ''rotation'' must either bi a 3x3 matrix or a quaternion');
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

% first create indexes of the objects to be bypassed or rotated
ibypass=[];
grads3_in=cell(1,3);
axes={'x', 'y', 'z'};

for i=1:length(va)
    event = va{i};
    if isempty(event)
        continue;
    end
    if isnumeric(event) || ...
            ((~strcmp(event.type,'grad') && ...
             ~strcmp(event.type,'trap')))
        ibypass=[ibypass i];
    else
        iAxis=find(strcmp(event.channel,axes));
        if ~isempty(grads3_in{iAxis})
            error('More than one gradient on the same axis %s provided', event.channel);
        end
        if isfield(event,'id')
            grads3_in{iAxis}=rmfield(event,'id');
        else
            grads3_in{iAxis}=event;
        end
    end
end

max_mag=0; % measure of the relevant amplitude
for i=1:3
    if ~isempty(grads3_in{i})
        max_mag=max(max_mag, getGradAbsMag(grads3_in{i}));
    end
end
fthresh=1e-6;
thresh=fthresh*max_mag;

grads_out={};
for j=1:3
    grad_out_curr=[];
    for i=1:3
        if isempty(grads3_in{i}) || ...
                abs(rotMat(j,i))<fthresh
            continue;
        end
        g=mr.scaleGrad(grads3_in{i},rotMat(j,i));
        g.channel=axes{j};
        if isempty(grad_out_curr)
            grad_out_curr=g;
        else
            if isempty(system)
                grad_out_curr=mr.addGradients({grad_out_curr,g});
            else
                grad_out_curr=mr.addGradients({grad_out_curr,g},system);
            end
        end
    end
    % only output non-zero-amplitude gradients
    if ~isempty(grad_out_curr) && getGradAbsMag(grad_out_curr) >= thresh
        grads_out{end+1}=grad_out_curr;
    end
end

% export
bypass=va(ibypass);
out={bypass{:},grads_out{:}}; 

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
