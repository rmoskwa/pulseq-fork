function [grad, times, amplitudes] = makeExtendedTrapezoidArea(channel, grad_start, grad_end, area, sys)
%makeExtendedTrapezoidArea Make the shortest possible extended trapezoid for a given area and edge values.
%
%   PURPOSE
%     Find the shortest-duration extended trapezoid (piecewise-linear)
%     gradient on a given channel that starts at amplitude grad_start,
%     ends at amplitude grad_end, and has exactly the requested area.
%     Typical use is gradient spoiling or rewinding that begins or ends
%     at the plateau amplitude of an adjacent readout or refocusing
%     gradient, so no time is wasted ramping to zero and back (see
%     writeMPRAGE.m, writePRESS.m, writeSemiLaser.m in demoSeq). The
%     returned struct is consumed by mr.Sequence/addBlock; the times and
%     amplitudes outputs can also be used to compose larger shapes with
%     mr.makeExtendedTrapezoid.
%
%   SIGNATURES
%     g = mr.makeExtendedTrapezoidArea(channel, grad_start, grad_end, area, sys)
%     [g, times, amplitudes] = mr.makeExtendedTrapezoidArea(...)
%
%     All arguments are positional; there are no name/value parameters.
%     Although sys is declared optional in the code, omitting it or
%     passing [] errors, because the default-system fallback calls a
%     helper function that does not exist (see ERRORS). Always pass sys.
%
%   INPUTS
%     channel     [required]  char, gradient axis: 'x', 'y' or 'z'.
%     grad_start  [required]  double, Hz/m, gradient amplitude at the
%                             start of the shape. If nonzero, the previous
%                             block must end at this amplitude on the same
%                             channel (checked by mr.Sequence/addBlock;
%                             see EXAMPLE).
%     grad_end    [required]  double, Hz/m, gradient amplitude at the end
%                             of the shape.
%     area        [required]  double, 1/m, target total area (integral)
%                             of the gradient, ramps included. May be
%                             negative or zero, except that area=0
%                             combined with equal nonzero edge values
%                             errors (see ERRORS).
%     sys         [optional]  struct from mr.opts. Effectively required:
%                             omitting it or passing [] errors (see
%                             ERRORS).
%
%   OUTPUT
%     grad   struct, extended-trapezoid gradient event built by
%            mr.makeExtendedTrapezoid from the times/amplitudes below,
%            with fields (in order returned by fieldnames):
%       .type       char,   always 'grad'
%       .channel    char,   'x' | 'y' | 'z'
%       .waveform   column vector, Hz/m, corner amplitudes (the
%                   amplitudes output as a column)
%       .delay      double, seconds, always 0
%       .tt         column vector, seconds, corner times (the times
%                   output as a column)
%       .shape_dur  double, seconds, total duration, an integer multiple
%                   of sys.gradRasterTime
%       .area       double, 1/m, equals the requested area (within 1e-3,
%                   normally exact)
%       .first      double, Hz/m, equals grad_start
%       .last       double, Hz/m, equals grad_end
%
%     times       1x3 or 1x4 row vector, seconds, cumulative corner times
%                 starting at 0, on the gradient raster: [0 rampUp
%                 rampDown] for triangular solutions, [0 rampUp flat
%                 rampDown] when a flat top is needed.
%     amplitudes  1x3 or 1x4 row vector, Hz/m, corner amplitudes
%                 [grad_start plateau (plateau) grad_end].
%
%   ERRORS
%     - 'Unrecognized function or variable 'default_opts'.': sys was
%       omitted or empty. The default-system fallback calls default_opts(),
%       which is not defined anywhere, so sys must always be supplied.
%     - 'Could not find a solution for area=...': the area of the
%       constructed gradient deviates from the request by 1e-3 or more.
%       This is a final consistency check; the solver computes the plateau
%       amplitude algebraically, so the area normally matches exactly and
%       this error was not reachable with ordinary inputs in testing.
%     - MATLAB:unrecognizedStringChoice (propagated from
%       mr.makeExtendedTrapezoid): channel is not 'x', 'y', or 'z'.
%     - MATLAB:pmaxsize ('Requested array exceeds the maximum possible
%       variable size.'): observed for area=0 when grad_start equals a
%       nonzero grad_end; the internal search vector grows without bound.
%
%   NOTES
%     - The search runs against derated limits 0.99*sys.maxGrad and
%       0.99*sys.maxSlew, so the returned waveform stays strictly inside
%       the system specification (unlike mr.makeTrapezoid, which uses the
%       limits at 100%).
%     - The shortest duration is found by a linear search starting from
%       the minimal grad_start-to-grad_end ramp time, with a binary
%       search fallback for difficult cases. The minimum total duration
%       is two gradient raster periods.
%     - grad_start and grad_end themselves are not checked against
%       sys.maxGrad; only the computed plateau amplitude is. Edge values
%       beyond the system limit are currently accepted silently.
%     - grad.delay is always 0. To position the shape inside a block,
%       set grad.delay on the returned struct afterwards.
%     - Derived from the corresponding PyPulseq implementation by
%       Mehmet Emin Öztürk (the version with the fixed flat top); it is
%       faster and more accurate than the previous MATLAB implementation
%       and also runs in Octave. The methodology is explained in the
%       Python version; some variable names differ.
%
%   EXAMPLE
%     % Replace the ramp-down of a readout gradient with the shortest
%     % spoiler that continues from the readout plateau and adds extra area
%     sys = mr.opts('MaxGrad', 30, 'GradUnit', 'mT/m', ...
%                   'MaxSlew', 170, 'SlewUnit', 'T/m/s');
%     fov = 256e-3; Nx = 256; deltak = 1/fov;
%     ro_dur = 3.2e-3; ro_spoil = 4;       % spoiling cycles per voxel
%     gro = mr.makeTrapezoid('x', 'Amplitude', Nx*deltak/ro_dur, ...
%         'FlatTime', ro_dur, 'system', sys);
%     [gro1, ~] = mr.splitGradientAt(gro, gro.riseTime + gro.flatTime);
%     groSp = mr.makeExtendedTrapezoidArea('x', gro.amplitude, 0, ...
%         deltak/2*Nx*ro_spoil, sys);
%     seq = mr.Sequence(sys);
%     seq.addBlock(gro1);    % readout: ramp-up + flat top
%     seq.addBlock(groSp);   % spoiler continues from the plateau down to 0
%
%   SEE ALSO
%     mr.makeExtendedTrapezoid, mr.makeTrapezoid, mr.splitGradientAt,
%     mr.makeHexagonGradientArea, mr.opts, mr.Sequence/addBlock

    if nargin < 5 || isempty(sys)
        sys = default_opts(); % Define your default system
    end

    max_slew = sys.maxSlew * 0.99;
    max_grad = sys.maxGrad * 0.99;
    raster_time = sys.gradRasterTime;

    min_duration = max(round(calc_ramp_time(grad_end, grad_start, max_slew, raster_time) / raster_time), 2);

    % Estimate upper bound duration
    max_duration = max( ...
        [round(calc_ramp_time(0, grad_start, max_slew, raster_time) / raster_time), ...
        round(calc_ramp_time(0, grad_end, max_slew, raster_time) / raster_time), ...
        min_duration]);

    % Try to find a solution linearly
    solution = [];
    for duration = min_duration:max_duration
        solution = find_solution(duration, area, grad_start, grad_end, max_slew, max_grad, raster_time);
        if ~isempty(solution)
            break;
        end
    end

    % Binary search if linear search failed
    if isempty(solution)
        duration = max_duration;
        while isempty(solution)
            duration = duration * 2;
            solution = find_solution(duration, area, grad_start, grad_end, max_slew, max_grad, raster_time);
        end

        solution = binary_search(@(d) find_solution(d, area, grad_start, grad_end, max_slew, max_grad, raster_time), ...
                                 floor(duration/2), duration);
    end

    time_ramp_up = solution(1) * raster_time;
    flat_time    = solution(2) * raster_time;
    time_ramp_down = solution(3) * raster_time;
    grad_amp     = solution(4);

    % Generate final time vector and amplitudes
    if flat_time > 0
        times = cumsum([0, time_ramp_up, flat_time, time_ramp_down]);
        amplitudes = [grad_start, grad_amp, grad_amp, grad_end];
    else
        times = cumsum([0, time_ramp_up, time_ramp_down]);
        amplitudes = [grad_start, grad_amp, grad_end];
    end

    grad=mr.makeExtendedTrapezoid(channel,'system',sys,'times',times, 'amplitudes', amplitudes);
    if abs(grad.area - area) >= 1e-3
        error('Could not find a solution for area=%.6f.', area);
    end
end


function time = to_raster(time_val, raster_time)
    time = ceil(time_val / raster_time) * raster_time;
end

function t = calc_ramp_time(g1, g2, max_slew, raster_time)
    t = to_raster(abs(g1 - g2) / max_slew, raster_time);
end

function sol = binary_search(fun, low, high)
    while low < high - 1
        mid = floor((low + high) / 2);
        if ~isempty(fun(mid))
            high = mid;
        else
            low = mid;
        end
    end
    sol = fun(high);
end


function sol = find_solution(duration, area, grad_start, grad_end, max_slew, max_grad, raster_time)
    sign_area = sign(area);
    grad_amp = sign_area * max_grad;

    % Convert to raster steps
    ru_min = abs(grad_amp - grad_start) / max_slew / raster_time;
    rd_min = abs(grad_amp - grad_end) / max_slew / raster_time;
    flat_time = max(duration - ru_min - rd_min, 0);

    % Check if feasible
    approx_area = ru_min * (grad_amp + grad_start) + ...
                  rd_min * (grad_amp + grad_end) + ...
                  2 * flat_time * grad_amp;

    if abs(2 * area / raster_time) > abs(approx_area)
        sol = [];
        return;
    end

    % Easy early solution: max_grad
    ru = (duration * max_slew * raster_time + sign_area * (grad_end - grad_start)) / (2 * max_slew * raster_time);
    if sign_area * grad_start + ru * max_slew * raster_time > max_grad + 1e-5
        ru_steps = round(abs(grad_start - sign_area * max_grad) / max_slew / raster_time);
        rd_steps = round(abs(grad_end - sign_area * max_grad) / max_slew / raster_time);
        flat_steps = duration - ru_steps - rd_steps;
        if flat_steps > 0
            grad_amp = -(ru_steps * raster_time * grad_start + ...
                         rd_steps * raster_time * grad_end - 2 * area) / ...
                        ((ru_steps + 2 * flat_steps + rd_steps) * raster_time);
            amps = [grad_start, grad_amp, grad_amp, grad_end];
            t = cumsum([0, ru_steps, flat_steps, rd_steps]) * raster_time;
            slew = diff(amps) ./ diff(t);
            if max(abs(slew)) < max_slew + 1e-5 && max(abs(amps)) < max_grad
                sol = [ru_steps, flat_steps, rd_steps, grad_amp];
                return;
            end
        end
    end

    % Conservative downscaling
    while abs(2 * area / raster_time) < abs(approx_area)
        grad_amp = grad_amp / 2;
        if abs(grad_amp) < abs(max_grad) / 10
            ru_min = 0; rd_min = 0;
            flat_time = max(duration - ru_min - rd_min, 0);
            break;
        end
        ru_min = abs(grad_amp - grad_start) / max_slew / raster_time;
        rd_min = abs(grad_amp - grad_end) / max_slew / raster_time;
        flat_time = max(duration - ru_min - rd_min, 0);
        approx_area = ru_min * (grad_amp + grad_start) + ...
                      rd_min * (grad_amp + grad_end) + ...
                      2 * flat_time * grad_amp;
    end

    % Convert to integer steps
    ru_min = floor(ru_min);
    rd_min = floor(rd_min);
    ru_limit = ceil(abs(sign_area * max_grad - grad_start) / max_slew / raster_time) + 1;
    rd_limit = ceil(abs(sign_area * max_grad - grad_end) / max_slew / raster_time) + 1;

    % All combinations
    [RU, RD] = meshgrid(ru_min:ru_limit, rd_min:rd_limit);
    RU = RU(:);
    RD = RD(:);
    valid_mask = RD < (duration - RU);
    RU = RU(valid_mask);
    RD = RD(valid_mask);

    % Flat = 0 case
    num = (2 * area - duration * (grad_end + grad_start) * raster_time);
    denom_min = (grad_start - grad_end + sign_area * duration * max_slew * raster_time);
    denom_max = (-grad_start + grad_end + sign_area * duration * max_slew * raster_time);
    ru_flat0_min = round(num / denom_min / raster_time);
    ru_flat0_max = duration - round(num / denom_max / raster_time);

    RU = [RU; (ru_flat0_min:ru_flat0_max)'];
    RD = [RD; (duration - (ru_flat0_min:ru_flat0_max))'];

    % Filter invalid ones
    flat = duration - RU - RD;
    valid = flat >= 0 & RU > 0 & RD > 0;
    RU = RU(valid); RD = RD(valid); flat = flat(valid);

    % Calculate amp
    grad_amp = -(RU * raster_time * grad_start + RD * raster_time * grad_end - 2 * area) ./ ...
               ((RU + 2 * flat + RD) * raster_time);

    % Slew
    slew1 = abs(grad_start - grad_amp) ./ (RU * raster_time);
    slew2 = abs(grad_end - grad_amp) ./ (RD * raster_time);

    % Valid gradient/slew combinations
    valid = abs(grad_amp) <= max_grad + 1e-5 & slew1 <= max_slew + 1e-5 & slew2 <= max_slew + 1e-5;
    if ~any(valid)
        sol = [];
        return;
    end

    % Pick lowest slew
    ind = find(valid);
    [~, min_idx] = min(slew1(ind) + slew2(ind));
    best = ind(min_idx);

    sol = [RU(best), flat(best), RD(best), grad_amp(best)];
end
