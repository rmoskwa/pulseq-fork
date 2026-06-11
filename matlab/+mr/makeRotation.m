function rot = makeRotation( varargin )
%makeRotation Create a rotation extension object.
%
%   PURPOSE
%     Creates a rotation extension event that, added to a sequence block
%     with mr.Sequence/addBlock, rotates all gradient events of that
%     block by an arbitrary 3D rotation. The rotation is stored as a
%     unit quaternion (scalar part first) and written to the .seq file
%     as a ROTATIONS extension, so a single gradient shape can be reused
%     across many rotated blocks (e.g. radial or rotated-readout
%     sequences) instead of storing each rotated waveform separately.
%     The rotation can be specified as a z-rotation angle, a polar angle
%     pair, an axis-angle pair, a quaternion, or a 3x3 rotation matrix.
%     For rewriting the gradient waveforms at design time instead, see
%     mr.rotate and mr.rotate3D.
%
%   SIGNATURES
%     rot = mr.makeRotation(phi)           % rotation about z, radians
%     rot = mr.makeRotation(phi, theta)    % polar pair, R = Rz(phi)*Ry(theta)
%     rot = mr.makeRotation(axis, angle)   % about a 3D vector, radians
%     rot = mr.makeRotation(q)             % quaternion [w x y z], scalar first
%     rot = mr.makeRotation(rotMat)        % 3x3 rotation matrix
%
%     The form is detected from the number of elements of the first
%     argument: scalar -> angle form(s), 3 -> axis (the angle is then
%     required as a second argument), 4 -> quaternion, 9 -> must be
%     shaped 3x3. Unlike mr.rotate3D, the polar pair must be passed as
%     two separate scalar arguments: a 1x2 vector [phi theta] is
%     rejected.
%
%   INPUTS
%     phi        [required]    double scalar, radians: right-handed
%                              rotation about z (x toward y), same
%                              convention as mr.rotate('z', phi, ...).
%                              Must be in [-pi, 2*pi).
%     theta      [optional]    double scalar, radians, default 0: polar
%                              angle, must be in [-pi, pi]. The combined
%                              rotation is a rotation about y by theta
%                              followed by a rotation about z by phi,
%                              R = Rz(phi)*Ry(theta); it maps the z axis
%                              to the spherical direction
%                              (sin(theta)cos(phi), sin(theta)sin(phi),
%                              cos(theta)). Same convention as the
%                              mr.rotate3D [phi theta] form.
%     axis       [required]    3-element double, rotation axis [x y z],
%                              dimensionless; normalized internally, so
%                              any nonzero length is accepted. An
%                              all-zero axis silently produces a NaN
%                              quaternion (no error).
%     angle      [required]    double scalar, radians: right-handed
%                              rotation angle about axis. |angle| must
%                              be <= pi; the error message claims
%                              [0, pi] but negative angles down to -pi
%                              are accepted.
%     q          [required]    4-element double, quaternion with the
%                              scalar component first, [w x y z];
%                              normalized internally, so any nonzero
%                              magnitude is accepted (unlike
%                              mr.rotate3D, which applies a non-unit
%                              quaternion unnormalized). An all-zero
%                              quaternion is passed through silently.
%     rotMat     [required]    3x3 double, rotation matrix R; gradients
%                              transform as g_out = R * g_in (rows are
%                              the output channels x, y, z). Converted
%                              to a quaternion; elements within eps of
%                              an integer are rounded first. R is NOT
%                              checked for orthonormality: a scaled or
%                              otherwise non-orthonormal matrix silently
%                              yields a distorted rotation.
%
%   OUTPUT
%     rot  struct with fields (in order returned by fieldnames):
%       .rotQuaternion  1x4 double, unit quaternion [w x y z] (scalar
%                       part first, dimensionless) representing the
%                       rotation
%       .type           char, always 'rot3D'; identifies the struct as a
%                       rotation extension to mr.Sequence/addBlock
%
%   ERRORS
%     - makeRotation:invalidArguments: 'makeRotation - invalid arguments:
%       must supply rotation parameter(s)': called without arguments.
%     - makeRotation:invalidTheta: 'rotation angle phi (X) is invalid.
%       should be within [-pi,2*pi] radians': phi out of range in the
%       scalar and polar forms (the upper bound is exclusive, phi = 2*pi
%       is rejected; the error id says Theta but the check guards phi,
%       the same swapped ids as in mr.rotate3D).
%     - makeRotation:invalidPhi: 'rotation angle theta (X) is invalid.
%       should be within [-pi,pi] radians': theta out of range in the
%       polar form (id and message are swapped, as above).
%     - makeRotation:invalidPhi: 'rotation angle phi (X) is invalid.
%       should be within [0,pi] radians': |angle| > pi in the axis-angle
%       form (the message text is inaccurate: any angle in [-pi, pi] is
%       accepted).
%     - 'Assertion failed.' (bare assert, no message): axis form called
%       without the angle argument, or a 9-element first argument that
%       is not shaped 3x3 (e.g. a 1x9 row vector).
%     - 'unexpected input to makeRotation': the number of elements of
%       the first argument is not 1, 3, 4 or 9 (e.g. a 1x2 vector
%       [phi theta]).
%     - 'Empty (or almost empty) matrix provided in place of a rotation
%       matrix': all-zero 3x3 matrix (raised by mr.aux.quat.fromRotMat).
%
%   NOTES
%     - The rotation extension is metadata: the gradient waveforms in
%       the .seq file stay unrotated and one shape is shared by all
%       rotated blocks. Sequence calculation methods (plot,
%       calculateKspacePP, waveforms_and_times) apply the rotation to
%       the block gradients via mr.rotate3D; the result is equivalent
%       to rewriting the gradients with mr.rotate / mr.rotate3D.
%     - Only gradients are rotated when the block is evaluated or played
%       out; RF and ADC events of the block are unaffected.
%     - At most one rotation extension per block: a second one makes
%       mr.Sequence/addBlock fail with 'Only one ''rotation'' extension
%       event can be added per block'.
%     - No input form reports an invalid rotation magnitude: a zero
%       axis gives a NaN quaternion, an all-zero quaternion stays zero,
%       and a non-orthonormal matrix gives a distorted rotation, all
%       without an error.
%
%   EXAMPLE
%     % 2D radial readout: one gradient shape, rotated in-plane per spoke
%     sys = mr.opts('MaxGrad', 28, 'GradUnit', 'mT/m', ...
%                   'MaxSlew', 150, 'SlewUnit', 'T/m/s');
%     seq = mr.Sequence(sys);
%     fov = 256e-3;  Nx = 256;  deltak = 1/fov;
%     gx  = mr.makeTrapezoid('x', sys, 'FlatArea', Nx*deltak, 'FlatTime', 3.2e-3);
%     adc = mr.makeAdc(Nx, sys, 'Duration', gx.flatTime, 'Delay', gx.riseTime);
%     Nspokes = 8;  delta = pi/Nspokes;
%     for i = 1:Nspokes
%         rot = mr.makeRotation(delta*(i-1));
%         seq.addBlock(gx, adc, rot);
%     end
%
%   SEE ALSO
%     mr.rotate3D, mr.rotate, mr.Sequence/addBlock
if nargin<1
    error('makeRotation:invalidArguments','makeRotation - invalid arguments: must supply rotation parameter(s)');
end
switch numel(varargin{1})
    case 1
        phi = varargin{1};
        if nargin<2
            theta = 0.0;
        else
            theta = varargin{2};
        end
        assert( ( phi >= -pi ) && ( phi < 2*pi) , 'makeRotation:invalidTheta',...
            'rotation angle phi (%.2f) is invalid. should be within [-pi,2*pi] radians',phi);
        assert( ( theta >= -pi ) && ( theta <= pi) , 'makeRotation:invalidPhi',...
            'rotation angle theta (%.2f) is invalid. should be within [-pi,pi] radians',theta);
        q1=[cos(theta/2) 0 sin(theta/2) 0]; % y axis
        q2=[cos(phi/2) 0 0 sin(phi/2)]; % z axis
        rot.rotQuaternion=mr.aux.quat.multiply(q2,q1); % ok, looks like the order is right
    case 3
        v=varargin{1};
        v=v./sqrt(sum(v.^2));
        assert(nargin>1);
        phi = varargin{2};
        assert( ( abs(phi) >= 0 ) & ( abs(phi) <= pi) , 'makeRotation:invalidPhi',...
            'rotation angle phi (%.2f) is invalid. should be within [0,pi] radians',phi);
        rot.rotQuaternion=[cos(phi/2) sin(phi/2)*v];
    case 4
        rot.rotQuaternion=mr.aux.quat.normalize(varargin{1});
    case 9
        assert(all(size(varargin{1})==[3 3]));
        rot.rotQuaternion=mr.aux.quat.fromRotMat(varargin{1});
    otherwise
        error('unexpected input to makeRotation');
end

rot.type = 'rot3D';

end

