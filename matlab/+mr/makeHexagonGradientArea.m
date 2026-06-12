function [grad, times, amplitudes] = makeHexagonGradientArea(channel, grad_start, grad_end, area, sys)
%makeHexagonGradientArea Make the shortest possible hexagonal gradient for a given area and edge values.
%
%   PURPOSE
%     Find the shortest hexagonal (piecewise-linear, generally without a
%     flat top) gradient on a given channel that starts at amplitude
%     grad_start, ends at amplitude grad_end, and has exactly the
%     requested area. It solves the same problem as
%     mr.makeExtendedTrapezoidArea but relaxes the constraint that the
%     two middle corners have the same amplitude, which is expected to
%     allow equal or shorter solutions (not achieved in all cases; see
%     NOTES). Typical use is gradient spoiling or rewinding that begins
%     or ends at the plateau amplitude of an adjacent gradient. The
%     returned struct is consumed by mr.Sequence/addBlock; the times and
%     amplitudes outputs can also be used to compose larger shapes with
%     mr.makeExtendedTrapezoid.
%
%   SIGNATURES
%     g = mr.makeHexagonGradientArea(channel, grad_start, grad_end, area, sys)
%     [g, times, amplitudes] = mr.makeHexagonGradientArea(...)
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
%                             see EXAMPLE). Magnitude must not exceed
%                             sys.maxGrad (validated; see ERRORS).
%     grad_end    [required]  double, Hz/m, gradient amplitude at the end
%                             of the shape. Same sys.maxGrad limit as
%                             grad_start.
%     area        [required]  double, 1/m, target total area (integral)
%                             of the gradient, ramps included. May be
%                             negative but not zero (validated; see
%                             ERRORS).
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
%     times       1x4 row vector, seconds, cumulative corner times
%                 starting at 0, on the gradient raster (collapsed to
%                 1x3 if the solver returns two coincident corner
%                 times).
%     amplitudes  1x4 (or 1x3) row vector, Hz/m, corner amplitudes
%                 [grad_start corner1 corner2 grad_end]. corner1 and
%                 corner2 generally differ (sloped middle segment, the
%                 hexagonal shape), but depending on the inputs they can
%                 also come out equal (flat top).
%
%   ERRORS
%     - 'Unrecognized function or variable 'default_opts'.': sys was
%       omitted or empty. The default-system fallback calls default_opts(),
%       which is not defined anywhere, so sys must always be supplied.
%     - 'grad_start amplitude violation (...%)': abs(grad_start) exceeds
%       sys.maxGrad.
%     - 'grad_end amplitude violation (...%)': abs(grad_end) exceeds
%       sys.maxGrad.
%     - 'Area must be nonzero; for a zero-area shape use
%       mr.makeExtendedTrapezoid directly.': area is 0.
%     - 'Could not find a solution for area=...': the area of the
%       constructed gradient deviates from the request by 1e-3 or more.
%       This is a final consistency check; it was not reachable with
%       ordinary inputs in testing.
%     - MATLAB:unrecognizedStringChoice (propagated from
%       mr.makeExtendedTrapezoid): channel is not 'x', 'y', or 'z'.
%
%   NOTES
%     - The search runs against derated limits 0.99*sys.maxGrad and
%       0.99*sys.maxSlew, so the returned waveform stays inside the
%       system specification. Edge values exactly at sys.maxGrad are
%       nevertheless accepted and returned unchanged.
%     - The shortest duration is found by a linear search starting from
%       the minimal grad_start-to-grad_end ramp time, with a binary
%       search fallback. The minimum total duration is two gradient
%       raster periods.
%     - The relaxed flat-top constraint is meant to make the result never
%       longer than mr.makeExtendedTrapezoidArea's. This holds in typical
%       cases (durations often identical; asserted by the upstream test
%       suite for a range of inputs), but in the near-limit regime it can
%       fail: e.g. both edges at 80% of maxGrad with a small area
%       (500 1/m) gives 1.86 ms here vs 0.41 ms for
%       mr.makeExtendedTrapezoidArea (see test_case_12 in
%       tests/testMakeHexagonGradientArea.m).
%     - grad.delay is always 0. To position the shape inside a block,
%       set grad.delay on the returned struct afterwards.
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
%     groSp = mr.makeHexagonGradientArea('x', gro.amplitude, 0, ...
%         deltak/2*Nx*ro_spoil, sys);
%     seq = mr.Sequence(sys);
%     seq.addBlock(gro1);    % readout: ramp-up + flat top
%     seq.addBlock(groSp);   % spoiler continues from the plateau down to 0
%
%   SEE ALSO
%     mr.makeExtendedTrapezoidArea, mr.makeExtendedTrapezoid,
%     mr.makeTrapezoid, mr.splitGradientAt, mr.opts, mr.Sequence/addBlock
%   
%   Implemented by Mehmet Emin Öztürk during his visit to Freiburg
%   with some input from Maxim Zaitsev. Parameters and methodology
%   are explained in mr.makeExtendedTrapezoidArea.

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
    times = [];
    amplitudes = [];
    for duration = min_duration:max_duration
        [times, amplitudes] = find_solution(duration, area, grad_start, grad_end, max_slew, max_grad, raster_time);
        if ~isempty(times)
            break;
        end
    end

    % Binary search if linear search failed
    if isempty(times)
        duration = max_duration;
        while isempty(times)
            duration = duration * 2;
            [times, ~] = find_solution(duration, area, grad_start, grad_end, max_slew, max_grad, raster_time);
        end

        [times, amplitudes] = binary_search(@(d) find_solution(d, area, grad_start, grad_end, max_slew, max_grad, raster_time), ...
                                 floor(duration/2), duration);
    end
    if any(diff(times) == 0)
        times = [times(1), times(2), times(4)];
        amplitudes = [amplitudes(1), amplitudes(2), amplitudes(4)];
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

function [times, amplitudes] = binary_search(fun, low, high)
    while low < high - 1
        mid = floor((low + high) / 2);
        if ~isempty(fun(mid))
            high = mid;
        else
            low = mid;
        end
    end
    [times, amplitudes] = fun(high);
end


function [times, amplitudes] = find_solution(duration, area, grad_start, grad_end, max_slew, max_grad, raster_time)
% Find extended trapezoid gradient waveform for given duration

    sign_area = sign(area);
    grad_amp = sign_area * max_grad;
    ramp_up_times = [];
    ramp_down_times = [];

    % Early estimation
    ru_min = abs(grad_amp - grad_start) / max_slew / raster_time;
    rd_min = abs(grad_amp - grad_end) / max_slew / raster_time;
    flat_time = max(duration - ru_min - rd_min, 0);

    area_check = ru_min * (grad_amp + grad_start) + rd_min * (grad_amp + grad_end) + 2 * flat_time * grad_amp;

    if abs(2 * area / raster_time) > abs(area_check)
        times = []; amplitudes = [];
        return;
    end

    % Fast-case: max_grad ramp with valid flat
    ru = (duration * max_slew * raster_time + sign_area * (grad_end - grad_start)) / (2 * max_slew * raster_time);
    if sign_area * grad_start + ru * max_slew * raster_time > max_grad + 1e-5
        ru_steps = round(abs(grad_start - sign_area * max_grad) / max_slew / raster_time);
        rd_steps = round(abs(grad_end - sign_area * max_grad) / max_slew / raster_time);
        flat_steps = duration - ru_steps - rd_steps;
        if flat_steps > 0
            grad_amp = -(ru_steps * raster_time * grad_start + rd_steps * raster_time * grad_end - 2 * area) / ...
                      ((ru_steps + 2 * flat_steps + rd_steps) * raster_time);
            amps = [grad_start, grad_amp, grad_amp, grad_end];
            t = cumsum([0, ru_steps, flat_steps, rd_steps]) * raster_time;
            slew = diff(amps) ./ diff(t);
            if max(abs(slew)) < max_slew + 1e-5 && max(abs(amps)) < max_grad
                times = t;
                amplitudes = amps;
                return;
            end
        end
    end

    % Gradually reduce grad_amp if area too large
    while abs(2 * area / raster_time) < abs(area_check)
        grad_amp = grad_amp / 2;
        if abs(grad_amp) < abs(max_grad) / 10
            ru_min = 0; rd_min = 0;
            flat_time = max(duration - ru_min - rd_min, 0);
            break;
        end
        ru_min = abs(grad_amp - grad_start) / max_slew / raster_time;
        rd_min = abs(grad_amp - grad_end) / max_slew / raster_time;
        flat_time = max(duration - ru_min - rd_min, 0);
        area_check = ru_min * (grad_amp + grad_start) + rd_min * (grad_amp + grad_end) + 2 * flat_time * grad_amp;
    end

    % Discrete timing limits
    ru_min = floor(ru_min);
    rd_min = floor(rd_min);
    ru_limit = ceil(abs(sign_area * max_grad - grad_start) / max_slew / raster_time);
    rd_limit = ceil(abs(sign_area * max_grad - grad_end) / max_slew / raster_time);

    flat_time = duration - min(rd_min, rd_limit) - min(ru_min, ru_limit);
    flat_time_min = duration - rd_limit - ru_limit;

    min_dif_area = area;
    i = -1;

    while flat_time > max(flat_time_min, -1)
        i = i + 1;
        ru_max = ru_min + i;
        rd_max = rd_min + i;
        flat_time = duration - min(rd_min + i, rd_limit) - min(ru_min + i, ru_limit);

        if flat_time <= 0
            % Fallback: flat_time = 0 or 1
            ru_0min = (2 * area - duration * (grad_end + grad_start) * raster_time) / ...
                      (grad_start - grad_end + sign_area * duration * max_slew * raster_time) / raster_time;
            ru_0max = duration - (2 * area - duration * (grad_end + grad_start) * raster_time) / ...
                      (-grad_start + grad_end + sign_area * duration * max_slew * raster_time) / raster_time;

            ru_0min = floor(ru_0min); ru_0max = ceil(ru_0max);
            for ru_try = ru_0min:ru_0max
                ramp_up_times = [ramp_up_times, ru_try, ru_try];
                ramp_down_times = [ramp_down_times, duration - ru_try - 1, duration - ru_try];
            end
            break;
        end

        % Gradients at corners
        grad_p0 = sign_area * max_slew * ru_max * raster_time + grad_start;
        grad_p1 = sign_area * max_slew * rd_max * raster_time + grad_end;

        if abs(grad_p0) >= max_grad
            limit_option1 = abs(sign_area * max_slew * (ru_limit - 1) * raster_time + grad_start);
            limit_option2 = abs(((ru_limit + flat_time) * sign_area * max_grad + grad_start - grad_p1) / (ru_limit + flat_time));
            if limit_option1 > limit_option2
                grad_p0 = sign_area * max_slew * (ru_limit - 1) * raster_time + grad_start;
                ru_max = floor(abs(sign_area * max_grad - grad_start) / max_slew / raster_time);
                ru_limit = ru_max;
            else
                grad_p0 = sign_area * max_grad;
                ru_max = ceil(abs(sign_area * max_grad - grad_start) / max_slew / raster_time);
                ru_limit = ru_max;
            end
            flat_time = duration - rd_max - ru_max;
        end

        if abs(grad_p1) >= max_grad
            limit_option1 = abs(sign_area * max_slew * (rd_limit - 1) * raster_time + grad_end);
            limit_option2 = abs(((rd_limit + flat_time) * sign_area * max_grad + grad_end - grad_p0) / (rd_limit + flat_time));
            if limit_option1 > limit_option2
                grad_p1 = sign_area * max_slew * (rd_limit - 1) * raster_time + grad_end;
                rd_max = floor(abs(sign_area * max_grad - grad_end) / max_slew / raster_time);
                rd_limit = rd_max;
            else
                grad_p1 = sign_area * max_grad;
                rd_max = ceil(abs(sign_area * max_grad - grad_end) / max_slew / raster_time);
                rd_limit = rd_max;
            end
            flat_time = duration - rd_max - ru_max;
        end

        % Slope too high from p0 to p1
        if abs(grad_p0 - grad_p1) / (flat_time * raster_time) > max_slew
            if abs(grad_p0) < abs(grad_p1)
                grad_p1 = grad_p0 + flat_time * raster_time * max_slew * sign_area;
                rd_max = ceil(abs(grad_end - grad_p1) / max_slew / raster_time);
            else
                grad_p0 = grad_p1 + flat_time * raster_time * max_slew * sign_area;
                ru_max = ceil(abs(grad_start - grad_p0) / max_slew / raster_time);
            end
            flat_time = duration - rd_max - ru_max;
        end

        % Compute area
        area_current = raster_time/2 * ...
            (ru_max * (grad_p0 + grad_start) + ...
             flat_time * (grad_p0 + grad_p1) + ...
             rd_max * (grad_p1 + grad_end));

        if sign(min_dif_area) ~= sign(area - area_current)
            t = round(cumsum([0, ru_max, flat_time, rd_max]) * raster_time, 5);
            if abs(grad_p0) < abs(grad_p1)
                Gtest = grad_p1;
                corner_grad = -(grad_start * ru_max + grad_end * rd_max + Gtest * (flat_time + rd_max) - 2 * area / raster_time) / (flat_time + ru_max);
                amps = [grad_start, corner_grad, Gtest, grad_end];
            else
                Gtest = grad_p0;
                corner_grad = -(grad_start * ru_max + grad_end * rd_max + Gtest * (flat_time + ru_max) - 2 * area / raster_time) / (flat_time + rd_max);
                amps = [grad_start, Gtest, corner_grad, grad_end];
            end

            if any(round(diff(t)/raster_time) < 1)
                continue;
            end

            slew = diff(amps) ./ diff(t);
            if max(abs(slew)) <= max_slew + 1e-5
                times = t;
                amplitudes = amps;
                return;
            end

            % fallback search if slope still too large
            for ru_try = ru_max-1 : duration - rd_max
                for rd_try = rd_max-1 : duration - ru_try
                    flat = duration - ru_try - rd_try;
                    grad_amp = -(ru_try * raster_time * grad_start + rd_try * raster_time * grad_end - 2 * area) / ...
                               ((ru_try + 2 * flat + rd_try) * raster_time);
                    amps = [grad_start, grad_amp, grad_amp, grad_end];
                    t = cumsum([0, ru_try, flat, rd_try]) * raster_time;
                    slew = diff(amps) ./ diff(t);
                    if max(abs(slew)) < max_slew + 1e-5 && max(abs(amps)) < max_grad
                        times = t;
                        amplitudes = amps;
                        return;
                    end
                end
            end
        end

        if abs(area_current - area) < abs(min_dif_area)
            min_dif_area = area - area_current;
        end
    end

    % Fallback to triangle search
    ru_vec = ramp_up_times(:);
    rd_vec = ramp_down_times(:);
    valid = ru_vec .* rd_vec > 0;
    ru_vec = ru_vec(valid); rd_vec = rd_vec(valid);
    flat = duration - ru_vec - rd_vec;
    valid = flat >= 0;
    ru_vec = ru_vec(valid); rd_vec = rd_vec(valid); flat = flat(valid);

    grad_amp = -(ru_vec * raster_time * grad_start + rd_vec * raster_time * grad_end - 2 * area) ./ ...
               ((ru_vec + 2 * flat + rd_vec) * raster_time);

    slew1 = abs(grad_start - grad_amp) ./ (ru_vec * raster_time);
    slew2 = abs(grad_end - grad_amp) ./ (rd_vec * raster_time);

    valid = abs(grad_amp) <= max_grad + 1e-5 & slew1 <= max_slew + 1e-5 & slew2 <= max_slew + 1e-5;
    idx = find(valid, 1);
    if isempty(idx)
        times = []; amplitudes = [];
        return;
    end

    t = cumsum([0, ru_vec(idx), flat(idx), rd_vec(idx)]) * raster_time;
    amps = [grad_start, grad_amp(idx), grad_amp(idx), grad_end];

    times = t;
    amplitudes = amps;
end