function [kout, success] = calcRamp(k0,kend,varargin)
%calcRamp Join two points in 3D k-space in minimal time within gradient limits.
%
%   PURPOSE
%     Compute a short connection between two points in three-dimensional
%     k-space, observing the gradient and slew-rate limits as well as the
%     gradient strength G0 before the connection and Gend after it (both
%     implied by the input point pairs). With a fixed gradient raster this
%     is a discrete problem with an a priori unknown number of steps, so
%     the function tries 0 intermediate points, then 1, 2, ..., up to
%     'MaxPoints', and returns the first connection that satisfies all
%     conditions. Used by mr.addRamps to prepend/append ramp-up and
%     ramp-down segments to arbitrary k-space trajectories; the returned
%     points are typically differentiated into a gradient waveform and
%     turned into an event with mr.makeArbitraryGrad.
%
%   SIGNATURES
%     [kout, success] = mr.calcRamp(k0, kend)           % mr.opts() defaults
%     [kout, success] = mr.calcRamp(k0, kend, system)   % system positional
%     [kout, success] = mr.calcRamp(k0, kend, 'system', system)  % name/value
%     [kout, success] = mr.calcRamp(k0, kend, ..., 'MaxPoints', 100, ...
%                          'maxGrad', g, 'maxSlew', s, 'gradOversampling', tf)
%
%     The connection runs from k0(:,2) to kend(:,1). The second column of
%     k0 minus the first, divided by the gradient raster time, defines the
%     entry gradient G0; kend likewise defines the exit gradient Gend.
%     Parameter names are case-insensitive.
%
%   INPUTS
%     k0          [required]    double [3,2], 1/m: the two k-space points
%                               immediately BEFORE the connection, one
%                               raster period apart; they define the entry
%                               gradient G0 = (k0(:,2)-k0(:,1))/raster in
%                               Hz/m. Sizes are not validated (see NOTES).
%     kend        [required]    double [3,2], 1/m: the two k-space points
%                               immediately AFTER the connection, defining
%                               the exit gradient Gend in the same way.
%     system      [optional]    struct from mr.opts; defaults to mr.opts()
%                               if omitted (passing [] explicitly is
%                               rejected by the parser). Supplies maxGrad
%                               (Hz/m), maxSlew (Hz/m/s) and gradRasterTime
%                               (seconds).
%     'MaxPoints' [name/value]  double, maximum number of intermediate
%                               points to try, default 500. Also sets the
%                               MATLAB recursion limit to MaxPoints+10
%                               during the search (see SIDE EFFECTS), so
%                               keep it at a reasonable order of magnitude.
%     'maxGrad'   [name/value]  double, Hz/m: overrides system.maxGrad when
%                               positive; zero or negative values are
%                               silently ignored. Scalar to limit the total
%                               gradient vector, or [3,1] column vector for
%                               per-axis limits (then 'maxSlew' must be a
%                               [3,1] column too, and all elements must be
%                               positive for the override to take effect).
%                               Default 0 (use the system value).
%     'maxSlew'   [name/value]  double, Hz/m/s: overrides system.maxSlew
%                               when positive, same convention. Default 0.
%     'gradOversampling' [name/value]  logical, default false: when true
%                               the connection is computed on half the
%                               gradient raster (system.gradRasterTime/2);
%                               input point pairs and output points are
%                               then spaced at this half raster (see
%                               NOTES). Numeric 1/0 is rejected by the
%                               parser (validator islogical).
%
%   OUTPUT
%     kout     double [3,Nt], 1/m: the intermediate k-space points of the
%              connection, one (possibly oversampled) raster period apart,
%              EXCLUDING the endpoints k0(:,2) and kend(:,1). Nt == 0 when
%              the direct one-step connection already satisfies the
%              limits. When success == 0, kout is NOT empty but contains
%              the last attempted, infeasible connection (see NOTES).
%     success  logical flag: true (1) if a connection satisfying all
%              limits was found with at most MaxPoints points, false (0)
%              otherwise (double 0 on the early exit described in NOTES).
%
%   ERRORS
%     - 'Input value MaxGrad or MaxSlew in invalid format.': the effective
%       maxGrad/maxSlew pair (after the name/value overrides) is neither
%       two [1,1] scalars nor two [3,1] column vectors; e.g. one scalar
%       and one vector, or [1,3] row vectors.
%
%   SIDE EFFECTS
%     - Sets the MATLAB root RecursionLimit to MaxPoints+10 for the
%       duration of the search and restores it when the function exits,
%       whether normally or with an error. (On Octave the recursion limit
%       is not touched.)
%
%   NOTES
%     - The connection found is short but not necessarily the shortest
%       possible (counterexamples exist).
%     - Always check 'success' before using kout: after an unsuccessful
%       search kout holds the last attempted connection ([3,MaxPoints]),
%       which violates the limits. Exception: if G0 or Gend already
%       exceeds maxGrad the search is skipped and kout is [3,0], with
%       success = 0 (class double in this case, logical otherwise).
%     - With scalar limits the constraints apply to the NORM of the
%       gradient and slew-rate vectors (total vector limited mode); with
%       [3,1] limits each axis is constrained independently
%       (componentwise limited mode).
%     - 'gradOversampling' changes the interpretation of the INPUTS as
%       well: the point pairs in k0/kend are taken to be half a raster
%       period apart, so point pairs constructed on the full raster imply
%       doubled G0/Gend (which may immediately exceed maxGrad).
%     - The 'maxGrad'/'maxSlew' overrides use the same internal units as
%       the system limits (Hz/m, Hz/m/s); no unit conversion is performed
%       (use mr.convert if needed).
%     - k0/kend sizes are not validated; a wrong-sized input fails with a
%       MATLAB indexing error such as 'Index in position 2 exceeds array
%       bounds.'
%     - Caches an inputParser in a persistent variable for performance.
%
%   EXAMPLE
%     % Combined prephaser + ramp-up: connect the resting state (k-space
%     % origin, zero gradient) to the start of a readout at kx = -kmax
%     % moving along +x at 80% of the maximum gradient.
%     sys = mr.opts('MaxGrad', 30, 'GradUnit', 'mT/m', ...
%                   'MaxSlew', 170, 'SlewUnit', 'T/m/s');
%     grt = sys.gradRasterTime;
%     Nx = 256;  fov = 256e-3;  deltak = 1/fov;  kmax = Nx/2*deltak;
%     G = 0.8*sys.maxGrad;                      % readout gradient, Hz/m
%     k0   = zeros(3,2);                        % at rest at the origin
%     kend = [-kmax -kmax+G*grt; 0 0; 0 0];     % readout start, moving +x
%     [kout, success] = mr.calcRamp(k0, kend, sys);
%     assert(success == 1);                     % 76 intermediate points
%     ktraj = [k0(:,2) kout kend];              % connected path, 1/m
%     gx = diff(ktraj(1,:))/grt;                % gradient waveform, Hz/m
%
%   SEE ALSO
%     mr.addRamps, mr.traj2grad, mr.makeArbitraryGrad, mr.opts
%

persistent parser
if isempty(parser)
    parser = mr.aux.InputParserCompat;
    parser.FunctionName = 'calcRamp';
    parser.addRequired('k0',@isnumeric);
    parser.addRequired('kend',@isnumeric);
    parser.addOptional('system',[],@isstruct);
    parser.addParamValue('MaxPoints',500,@isnumeric);
    parser.addParamValue('maxGrad',0,@isnumeric);
    parser.addParamValue('maxSlew',0,@isnumeric);
    parser.addParamValue('gradOversampling',false,@islogical);
end
parse(parser,k0,kend,varargin{:});
opt = parser.Results;

if isempty(opt.system)
    system=mr.opts();
else
    system=opt.system;
end

maxSlew=system.maxSlew;
maxGrad=system.maxGrad;
if opt.maxGrad>0
    maxGrad=opt.maxGrad;
end
if opt.maxSlew>0
    maxSlew=opt.maxSlew;
end
if opt.gradOversampling
    GradRaster = system.gradRasterTime/2;
else
    GradRaster = system.gradRasterTime;
end
MaxPoints = opt.MaxPoints;

if ~mr.aux.isOctave()
  SaveRecLimit = get(0,'RecursionLimit');
  set(0,'RecursionLimit',MaxPoints+10);
end

% Determine whether we are in componentwise limited mode or in total vector
% limited mode.
% mode = 0 --> total vector limited
% mode = 1 --> componentwise limited

if     isequal(size(maxGrad),[1 1]) && isequal(size(maxSlew),[1 1])
    mode = 0;
elseif isequal(size(maxGrad),[3 1]) && isequal(size(maxSlew),[3 1])
    mode = 1;
else
    error('Input value MaxGrad or MaxSlew in invalid format.');
end

G0   = (k0  (:,2)-k0  (:,1))/GradRaster;
Gend = (kend(:,2)-kend(:,1))/GradRaster;
k0   = k0  (:,2);
kend = kend(:,1);

success = 0;
kout = zeros(3,0);
UsePoints = 0;                             % first try: connecting directly

while (success == 0) && (UsePoints <= MaxPoints)
    if mode == 0
        if (norm(G0)>maxGrad) || (norm(Gend)>maxGrad)
            break;
        end;
        kout = joinleft0(k0,kend,G0,Gend,UsePoints);
    else
        if (abs(G0)>abs(maxGrad)) || (abs(Gend)>abs(maxGrad))
            break;
        end;
        kout = joinleft1(k0,kend,G0,Gend,UsePoints);
    end
    UsePoints = UsePoints + 1;
end

if ~mr.aux.isOctave()
  set(0,'RecursionLimit',SaveRecLimit);      % set previous recursion limit
end

% -------------------------------------------------------------------------
function ok = InsideLimits(Grad,Slew)
%
% check if both gradient and slew rates are inside the respective limits
%
if mode == 0
    Grad2 = sum(Grad.^2,1);                % gradient vector norm squared
    Slew2 = sum(Slew.^2,1);                % slew vector norm squared
    ok = (max(Grad2) <= maxGrad^2) && (max(Slew2) <= maxSlew^2);
else
    ok = (sum(max(abs(Grad),[],2) <= maxGrad) == 3) && ...
         (sum(max(abs(Slew),[],2) <= maxSlew) == 3);
end

end % function InsideLimits

% -------------------------------------------------------------------------
function koutleft = joinleft0(k0,kend,G0,Gend,UsePoints)
%
% Add one k-space point close to k0. Gradient and slew limits apply in
% total vector limited mode.
%
% Rationale:
%
%  0. If UsePoints == 0 the recursion stops. If k0 and kend can be joined
%     in one GradDwell time, return success, else return "no success".
%
%  1. Calculate optimal k-space point kopt that would lie on a straight
%     line of N=UsePoints evenly spaced points to kend. If this kopt can be
%     reached within gradient and slew limts, kopt is the solution of this
%     function call.
%
%  2. If kopt cannot be reached, calculate the gradient limited point kgl
%     closest to kopt. If this point can be reached in one GradDwell time
%     without violating the slew limit, kgl is the solution of this
%     function call.
%
%  3. If not kgl is not inside the slew limit, the slew limited point
%     closest to kopt, ksl, is calculated. If ksl is inside the gradient
%     limit, ksl is the solution.
%
%  4. If neither kgl nor ksl are possible find the point kglsl closest to
%     kopt that satisfies both limits at the same time. See
%     illustration.fig / illustration.png
%
%  5. Call joinright0 to obtain the other points starting with a point
%     next to kend.
%
if UsePoints == 0
    G = [G0 (kend-k0)/GradRaster Gend];
    S = (G(:,2:end)-G(:,1:end-1))/GradRaster;

    koutleft = zeros(3,0);                 % no additional k-space point
    success = InsideLimits(G,S);

    return;
end

dk = (kend-k0)/(UsePoints+1);
kopt = k0+dk;                              % this would be on the direct
Gopt = (kopt-k0)/GradRaster;                % line
Sopt = (Gopt-G0)/GradRaster;

okGopt = (sum(Gopt.^2,1) <= maxGrad^2);
okSopt = (sum(Sopt.^2,1) <= maxSlew^2);

if okGopt && okSopt
    kLeft = kopt;
else
    a = maxGrad*GradRaster;
    b = maxSlew*GradRaster^2;

    dkprol = G0*GradRaster;                 % prolonged point with no change
    dkconn = dk-dkprol;                    % in gradient
                                           % slew limited closest to kopt
    ksl = k0 + dkprol + dkconn/norm(dkconn)*b;
    Gsl = (ksl-k0)/GradRaster;
    okGsl = (sum(Gsl.^2,1) <= maxGrad^2);

    kgl = k0 + dk/norm(dk)*a;              % gradient limited closest to
    Ggl = (kgl-k0)/GradRaster;              % kopt
    Sgl = (Ggl-G0)/GradRaster;
    okSgl = (sum(Sgl.^2,1) <= maxSlew^2);

    if okGsl
        kLeft = ksl;
    elseif okSgl
        kLeft = kgl;
    else
        c  = norm(dkprol);
        c1 = (a^2-b^2+c^2)/(2*c);          % if e.g. |Gend|<Gmax, then
        h  = sqrt(a^2-c1^2);               % a^2-c1^2 is always positive
        kglsl = k0 + c1*dkprol/norm(dkprol);
        projondkprol = (kgl*dkprol.') * dkprol/norm(dkprol);
        hdirection = kgl - projondkprol;
        kglsl = kglsl + h*hdirection/norm(hdirection);
        kLeft = kglsl;
    end
end

k = joinright0(kLeft,kend,(kLeft-k0)/GradRaster,Gend,UsePoints-1);

koutleft = [kLeft k];                      % pass along result

end % function joinleft0

% -------------------------------------------------------------------------
function koutright = joinright0(k0,kend,G0,Gend,UsePoints)
%
% Add one k-space point close to kend. Gradient and slew limits apply in
% total vector limited mode. Rationale see joinleft0.
%
if UsePoints == 0
    G = [G0 (kend-k0)/GradRaster Gend];
    S = (G(:,2:end)-G(:,1:end-1))/GradRaster;

    koutright = zeros(3,0);                % no additional k-space point
    success = InsideLimits(G,S);

    return;
end

dk = (k0-kend)/(UsePoints+1);
kopt = kend+dk;                            % this would be on the direct
Gopt = (kend-kopt)/GradRaster;    % line
Sopt = (Gend-Gopt)/GradRaster;

okGopt = (sum(Gopt.^2,1) <= maxGrad^2);
okSopt = (sum(Sopt.^2,1) <= maxSlew^2);

if okGopt && okSopt
    kRight = kopt;
else
    a = maxGrad*GradRaster;
    b = maxSlew*GradRaster^2;

    dkprol = -Gend*GradRaster;              % prolonged point with no change
    dkconn = dk-dkprol;                    % in gradient
                                           % slew limited closest to kopt
    ksl = kend + dkprol + dkconn/norm(dkconn)*b;
    Gsl = (kend-ksl)/GradRaster;
    okGsl = (sum(Gsl.^2,1) <= maxGrad^2);

    kgl = kend + dk/norm(dk)*a;            % gradient limited closest to
    Ggl = (kend-kgl)/GradRaster;  % kopt
    Sgl = (Gend-Ggl)/GradRaster;
    okSgl = (sum(Sgl.^2,1) <= maxSlew^2);

    if okGsl
        kRight = ksl;
    elseif okSgl
        kRight = kgl;
    else
        c  = norm(dkprol);
        c1 = (a^2-b^2+c^2)/(2*c);          % if e.g. |Gend|<Gmax, then
        h  = sqrt(a^2-c1^2);               % a^2-c1^2 is always positive
        kglsl = kend + c1*dkprol/norm(dkprol);
        projondkprol = (kgl*dkprol.') * dkprol/norm(dkprol);
        hdirection = kgl - projondkprol;
        kglsl = kglsl + h*hdirection/norm(hdirection);
        kRight = kglsl;
    end
end

k = joinleft0(k0,kRight,G0,(kend-kRight)/GradRaster,UsePoints-1);

koutright = [k kRight];                    % pass along result

end % function joinright0

% -------------------------------------------------------------------------
function koutleft = joinleft1(k0,kend,G0,Gend,UsePoints)
%
% Add one k-space point close to k0. Gradient and slew limits apply in
% componentwise limited mode. Rationale is the same as in joinleft0 but
% it's much easier to find the point kglsl in step 4.
%
if UsePoints == 0
    G = [G0 (kend-k0)/GradRaster Gend];
    S = (G(:,2:end)-G(:,1:end-1))/GradRaster;

    koutleft = zeros(3,0);                 % no additional k-space point
    success = InsideLimits(G,S);

    return;
end

kLeft = zeros(3,1);

dk = (kend-k0)/(UsePoints+1);
kopt = k0+dk;                              % this would be on the direct
Gopt = (kopt-k0)/GradRaster;               % line
Sopt = (Gopt-G0)/GradRaster;
okGopt = (abs(Gopt) <= maxGrad);
okSopt = (abs(Sopt) <= maxSlew);

dkprol = G0*GradRaster;
dkconn = dk-dkprol;
                                           % slew limited
ksl = k0 + dkprol + sign(dkconn).*maxSlew*GradRaster^2;
Gsl = (ksl-k0)/GradRaster;
okGsl = (abs(Gsl) <= maxGrad);
                                           % gradient limited
kgl = k0 + sign(dk).*maxGrad*GradRaster;
Ggl = (kgl-k0)/GradRaster;
Sgl = (Ggl-G0)/GradRaster;
okSgl = (abs(Sgl) <= maxSlew);

for ii=1:3
    if     (okGopt(ii)==1) && (okSopt(ii)==1)
        kLeft(ii) = kopt(ii);
    elseif (okGsl(ii)==1)
        kLeft(ii) = ksl(ii);
    elseif (okSgl(ii)==1)
        kLeft(ii) = kgl(ii);
    else
        display('Moment mal - hier dürfte ich niemals hinkommen!');
    end
end

k = joinright1(kLeft,kend,(kLeft-k0)/GradRaster,Gend,UsePoints-1);

koutleft = [kLeft k];                      % pass along result

end % function joinleft1

% -------------------------------------------------------------------------
function koutright = joinright1(k0,kend,G0,Gend,UsePoints)
%
% Add one k-space point close to kend. Gradient and slew limits apply in
% componentwise limited mode. Rationale is the same as in joinright1
%
if UsePoints == 0
    G = [G0 (kend-k0)/GradRaster Gend];
    S = (G(:,2:end)-G(:,1:end-1))/GradRaster;

    koutright = zeros(3,0);                % no additional k-space point
    success = InsideLimits(G,S);

    return;
end

kRight = zeros(3,1);

dk = (k0-kend)/(UsePoints+1);
kopt = kend+dk;                            % this would be on the direct
Gopt = (kend-kopt)/GradRaster;              % line
Sopt = (Gend-Gopt)/GradRaster;
okGopt = (abs(Gopt) <= maxGrad);
okSopt = (abs(Sopt) <= maxSlew);

dkprol = -Gend*GradRaster;
dkconn = dk-dkprol;
                                           % slew limited
ksl = kend + dkprol + sign(dkconn).*maxSlew*GradRaster^2;
Gsl = (kend-ksl)/GradRaster;
okGsl = (abs(Gsl) <= maxGrad);
                                           % gradient limited
kgl = kend + sign(dk).*maxGrad*GradRaster;
Ggl = (kend-kgl)/GradRaster;
Sgl = (Gend-Ggl)/GradRaster;
okSgl = (abs(Sgl) <= maxSlew);

for ii = 1:3
    if     (okGopt(ii)==1) && (okSopt(ii)==1)
        kRight(ii) = kopt(ii);
    elseif (okGsl(ii)==1)
        kRight(ii) = ksl(ii);
    elseif (okSgl(ii)==1)
        kRight(ii) = kgl(ii);
    else
        error('Unknown error. Code should not execute');
    end
end

k = joinleft1(k0,kRight,G0,(kend-kRight)/GradRaster,UsePoints-1);

koutright = [k kRight];                    % pass along result

end % function joinright1

end % main
% =========================================================================
