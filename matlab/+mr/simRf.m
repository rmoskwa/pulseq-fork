function [Mz_z,Mz_xy,F,ref_eff,Mx_xy,My_xy]=simRf(rf,rephase_factor,prephase_factor) 
%simRf Simulate an RF pulse with the given pulse shape.
%
%   PURPOSE
%     Rapid frequency-domain simulation of a single RF pulse based on the
%     rotation formalism, using quaternions to represent rotations and
%     vectorized over frequency offsets. Returns the magnetization after
%     the pulse for a unit magnetization initially along +z (excitation
%     analysis) and along +x / +y (refocusing analysis), for a range of
%     frequency offsets around the pulse center frequency. Relaxation is
%     not simulated. Typical uses: checking slice, inversion or saturation
%     profiles of pulses created with mr.makeSincPulse, mr.makeGaussPulse,
%     mr.makeBlockPulse, mr.makeSLRpulse, mr.makeAdiabaticPulse or
%     mr.makeArbitraryRf, and assessing the refocusing efficiency of
%     spin-echo pulses. For a slice-selective pulse played out with
%     gradient gz the frequency axis maps to through-slice position as
%     z = F/gz.amplitude.
%
%   SIGNATURES
%     [Mz_z, Mz_xy, F] = mr.simRf(rf)
%     [Mz_z, Mz_xy, F, ref_eff, Mx_xy, My_xy] = mr.simRf(rf)
%     [...] = mr.simRf(rf, rephase_factor)
%     [...] = mr.simRf(rf, rephase_factor, prephase_factor)
%
%     All arguments are positional and must be given in order; they
%     cannot be passed as name/value pairs.
%
%   INPUTS
%     rf               [required]  struct, RF event from mr.makeSincPulse,
%                                  mr.makeGaussPulse, mr.makeBlockPulse,
%                                  mr.makeSLRpulse, mr.makeAdiabaticPulse or
%                                  mr.makeArbitraryRf. Fields used: .t
%                                  (seconds), .signal (Hz), .freqOffset (Hz),
%                                  .phaseOffset (radians), .freqPPM (PPM),
%                                  .phasePPM (PPM), .shape_dur (seconds),
%                                  .center (seconds) and, if present, .use.
%                                  rf.delay and the system dead/ringdown
%                                  times are ignored.
%     rephase_factor   [optional]  double, dimensionless. Strength of an
%                                  ideal rephasing gradient (or right
%                                  crusher) applied after the pulse,
%                                  expressed as a fraction of the
%                                  slice-selection gradient area accumulated
%                                  over rf.shape_dur; negative values rewind
%                                  phase. Multiplies the transverse outputs
%                                  by exp(1i*2*pi*F*T*rephase_factor), where
%                                  T is rf.shape_dur rounded to the internal
%                                  raster. Default: 0 if rf.use is exactly
%                                  'refocusing', otherwise
%                                  -(rf.shape_dur-rf.center)/rf.shape_dur
%                                  (-0.5 for symmetric pulses), the standard
%                                  slice-rephaser proportion.
%     prephase_factor  [optional]  double, dimensionless. Same as
%                                  rephase_factor but applied before the
%                                  pulse; default 0. Pass equal nonzero pre-
%                                  and rephase factors (e.g. 5, 5) to
%                                  simulate a crusher pair around a
%                                  refocusing pulse.
%
%   OUTPUT
%     Six column vectors of equal length N (one entry per frequency in F):
%     Mz_z     double, dimensionless in [-1,1], longitudinal magnetization
%                after the pulse for unit magnetization initially along +z
%     Mz_xy    complex, dimensionless, transverse magnetization Mx+1i*My
%                after the pulse for unit magnetization initially along +z
%     F        double, Hz, frequency-offset axis
%     ref_eff  complex, dimensionless, refocusing efficiency, exactly
%                (Mx_xy+1i*My_xy)/2; magnitude in [0,1] with 1 = ideal
%                refocusing, phase approx. twice the effective RF phase
%     Mx_xy    complex, dimensionless, transverse magnetization after the
%                pulse for unit magnetization initially along +x
%     My_xy    complex, dimensionless, same for +y
%
%   NOTES
%     - rf.center is always required, also when rephase_factor is given
%       explicitly (it is used by the internal mr.calcRfBandwidth call);
%       structs lacking it fail with MATLAB:nonExistentField.
%     - The refocusing default applies only if rf.use is exactly
%       'refocusing'. The RF constructors store the 'use' string as
%       passed, so abbreviations accepted by their validators (e.g.
%       'ref') do not match and silently get the excitation default
%       instead.
%     - If rf.freqPPM or rf.phasePPM is nonzero, the PPM-to-Hz conversion
%       fetches gamma and B0 from mr.opts() and warnings are emitted
%       reminding the caller to set system defaults via
%       mr.opts('setAsDefault', true); otherwise the built-in defaults
%       (B0 = 1.5 T) are used silently.
%     - The frequency axis spans fc +/- 2*bw with about bw points, where
%       bw = abs(FWHM bandwidth) + abs(fc) as estimated by
%       mr.calcRfBandwidth, so the grid spacing is approximately 4 Hz
%       regardless of the pulse.
%     - The pulse shape is linearly resampled to an internal raster of
%       10 us (5/2/1 us for bw above 4/10/20 kHz) for the simulation.
%     - ref_eff is unaffected by a symmetric crusher pair
%       (prephase_factor = rephase_factor); the crushers only dephase the
%       non-refocused components visible in Mx_xy and My_xy.
%
%   EXAMPLE
%     sys = mr.opts('MaxGrad', 30, 'GradUnit', 'mT/m', ...
%                   'MaxSlew', 170, 'SlewUnit', 'T/m/s');
%     [rf, gz] = mr.makeSincPulse(pi/2, 'system', sys, 'Duration', 3e-3, ...
%                                 'use', 'excitation', 'apodization', 0.4, ...
%                                 'timeBwProduct', 4, 'SliceThickness', 5e-3);
%     [Mz_z, Mz_xy, F] = mr.simRf(rf);
%     z_mm = F/gz.amplitude*1e3;   % map frequency to through-slice position
%     figure; plot(z_mm, abs(Mz_xy), z_mm, Mz_z);
%     xlabel('through-slice position, mm'); legend('|M_x_y|', 'M_z');
%
%   SEE ALSO
%     mr.calcRfBandwidth, mr.calcRfCenter, mr.calcRfPower,
%     mr.makeSincPulse, mr.makeGaussPulse, mr.makeBlockPulse,
%     mr.makeSLRpulse, mr.makeAdiabaticPulse, mr.makeArbitraryRf
%
%     The implementation was inspired by the example by Dr. Tony
%     Stoecker (https://github.com/stoeckert/mr-simu-example-ismrm19);
%     the algorithm was rewritten to quaternions and vectorized for
%     performance by MZ.

bw_mul=4;    % simulation bandwidth (multiplier of the pulse bandwidth)
df=1;        % spectral resolution [Hz]
dt=10e-6;    % (re-)sampling interval

if nargin < 2
    if isfield(rf,'use') && strcmp(rf.use,'refocusing')
        rephase_factor = 0;
    else
        rephase_factor = -(rf.shape_dur-rf.center)/rf.shape_dur;
    end
end

if nargin < 3
    prephase_factor = 0;
end
        
[bw,f0]=mr.calcRfBandwidth(rf,0.5,df*10,dt);

% our bandwidth here is the total bandwidth relative to 0, so we have to add the center frequency
bw = abs(bw) + abs(f0);

% adapt time stepping -- just some compromizes -- we stick to dt~1/bw/50
if bw>4e3
    dt=5e-6;
    if bw>1e4
        dt=2e-6;
        if bw>20000
            dt=1e-6;
        end
    end
end

T     = (1:round(rf.shape_dur/dt))*dt-0.5*dt;                           % timesteps axis [s]
F     = 2*pi*linspace(f0-bw_mul*bw/2,f0+bw_mul*bw/2,bw/df)';            % offset frequencies [rad/s] 

if abs(rf.freqPPM)>eps || abs(rf.phasePPM)>eps
    warning('relying on the system properties, like B0 and gamma, stored in the global environment by callimg mr.lims(''setAsDefault'',true)');
    sys=mr.opts();
    full_freqOffset=rf.freqOffset+rf.freqPPM*1e-6*sys.gamma*sys.B0;
    full_phaseOffset=rf.phaseOffset+rf.phasePPM*1e-6*sys.gamma*sys.B0;                    
else
    full_freqOffset=rf.freqOffset;
    full_phaseOffset=rf.phaseOffset;
end

shapea = interp1(rf.t, 2*pi*rf.signal.*exp(1i*(full_phaseOffset+2*pi*full_freqOffset*rf.t)),T,'linear',0);

% intialize result vectors
M_ROT=zeros(size(F)); 
Z_ROT=zeros(size(F));
sf=size(F);
q=zeros(sf(1),4);
q(:,1)=1; % init rotation quaternions

% prephaser / left spoiler
W = -F*dt*length(T)*prephase_factor;     % effective field rotation angle
Q = [cos(W/2) zeros(sf) zeros(sf) sin(W/2)];
q=quat_multiply(q,Q);

% RF pulse simulation
for j=1:length(T)
    W = -dt*sqrt(abs(shapea(j))^2+F.^2); % effective field rotation angles
    n = dt * [real(shapea(j))*ones(sf) imag(shapea(j))*ones(sf) F]./abs(W); % effective field rotation axes
    Q = [cos(W/2) sin(W/2).*n];
    q=quat_multiply(q,Q);
end

% rephaser / right spoiler / refocusing pulse
W = -F*dt*length(T)*rephase_factor;     % effective field rotation angle
Q = [cos(W/2) zeros(sf) zeros(sf) sin(W/2)];
q=quat_multiply(q,Q);

% export results
F=F/(2*pi);
m=zeros(sf(1),4);

% excitation: start with M0=M_z
m(:,4)=1;
m0rf=quat_multiply(quat_conj(q),quat_multiply(m,q));
Mz_z=m0rf(:,4);
Mz_xy=m0rf(:,2)+1i*m0rf(:,3);

% refocusing: start both with M0=M_x and them M0=M_y
m=zeros(sf(1),4);
m(:,2)=1;
Mx_xy=quat_multiply(quat_conj(q),quat_multiply(m,q));
Mx_xy=Mx_xy(:,2)+1i*Mx_xy(:,3);
m=zeros(sf(1),4);
m(:,3)=1;
My_xy=quat_multiply(quat_conj(q),quat_multiply(m,q));
My_xy=My_xy(:,2)+1i*My_xy(:,3);
ref_eff=(Mx_xy+My_xy*1i)/2;
end 

function qout = quat_multiply( q, r )
%  quat_multiply: Calculate the product of two quaternions.

% Calculate vector portion of quaternion product
% vec = s1*v2 + s2*v1 + cross(v1,v2)
vec = [q(:,1).*r(:,2) q(:,1).*r(:,3) q(:,1).*r(:,4)] + ...
         [r(:,1).*q(:,2) r(:,1).*q(:,3) r(:,1).*q(:,4)]+...
         [ q(:,3).*r(:,4)-q(:,4).*r(:,3) ...
           q(:,4).*r(:,2)-q(:,2).*r(:,4) ...
           q(:,2).*r(:,3)-q(:,3).*r(:,2)];

% Calculate scalar portion of quaternion product
% scalar = s1*s2 - dot(v1,v2)
scalar = q(:,1).*r(:,1) - q(:,2).*r(:,2) - ...
             q(:,3).*r(:,3) - q(:,4).*r(:,4);

qout = [scalar  vec];
end
       
function q = quat_conj( q ) 
%  quat_conj Calculate the conjugate of a quaternion.
q(:,2:4) = -q(:,2:4);
end
