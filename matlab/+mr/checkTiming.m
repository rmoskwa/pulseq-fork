function [ is_ok, text_error, total_dur ] = checkTiming( system, varargin )
%checkTiming Check whether event timing is aligned to the corresponding raster.
%
%   PURPOSE
%     Validate the timing of a set of events that would form one block:
%     every delay and duration must lie on the corresponding hardware
%     raster and the total duration must be a multiple of
%     system.blockDurationRaster. This is the per-block worker behind
%     mr.Sequence/checkTiming, which calls it for every block of a
%     sequence and prefixes each report with the block number; user code
%     normally calls that method. Call this function directly to validate
%     a candidate set of events before adding them to a sequence.
%
%   SIGNATURES
%     [is_ok, text_error, total_dur] = mr.checkTiming(system, e1, e2, ...)
%
%     All arguments are positional; there are no name/value parameters.
%     e1, e2, ... are event structs as returned by the mr.make* functions
%     (the events of one block). A numeric argument is treated as a
%     declared block duration in seconds: it enters the total-duration
%     calculation but is skipped by the per-event checks.
%
%   INPUTS
%     system      [required]    struct from mr.opts. Fields used:
%                               gradRasterTime, rfRasterTime,
%                               adcRasterTime, blockDurationRaster (all
%                               seconds). No default: must be supplied.
%     e1, e2 ...  [optional]    event structs and/or numeric block
%                               durations (seconds). When no events are
%                               passed at all, the function returns
%                               is_ok=false with text_error='empty or
%                               damaged block detected' (and total_dur
%                               unassigned, see NOTES).
%
%   OUTPUT
%     is_ok       logical, true if every check passed.
%     text_error  char row vector, '' when is_ok is true. Otherwise a
%                 space-separated report: 'total duration:<t>us' if the
%                 total is off the block-duration raster, then one
%                 '[ ... ]' group per failing event listing the timing
%                 fields the event carries (type; delay, duration,
%                 shape_dur, riseTime, flatTime, fallTime in us; dwell
%                 in ns) - all fields present are listed, not only the
%                 offending one.
%     total_dur   double, seconds. Total duration of the event set as
%                 computed by mr.calcDuration. Assigned even when checks
%                 fail (but not on the empty-input path, see NOTES).
%
%   ERRORS
%     - 'wrong format of the variable aguments, list of structures is
%       expected' (typo is literal): an argument is neither a struct nor
%       numeric. In practice this fires only for arguments that survive
%       the initial mr.calcDuration call, e.g. cell arrays; char or
%       logical arguments error earlier inside mr.calcDuration
%       (MATLAB:structRefFromNonStruct).
%     - MATLAB:assertion:failed (from mr.calcDuration): a numeric
%       block-duration argument is smaller than the duration of the
%       events preceding it in the argument list.
%
%   NOTES
%     - Raster selection: events with .type 'rf', 'adc' or 'output' are
%       checked against system.rfRasterTime; all other events ('trap',
%       'grad', 'delay' and also 'trigger') against system.gradRasterTime.
%       In particular an ADC delay must lie on the RF raster (not the ADC
%       raster), and an input trigger (mr.makeTrigger, type 'trigger') is
%       checked against the coarser gradient raster while an output pulse
%       (mr.makeDigitalOutputPulse, type 'output') uses the RF raster.
%     - Checks performed per event (only fields that exist are checked):
%         .delay     >= 0 (within eps) and on the event's raster
%         .duration  on the event's raster
%         .dwell     (ADC) >= system.adcRasterTime and a multiple of it
%                    (1e-10 s absolute tolerance)
%         rf events: .shape_dur on the RF raster; for shapes with >= 4
%                    samples, a regularly-sampled shape (constant dwell,
%                    detected with 1 ns tolerance) requires the dwell to
%                    be a multiple of min(adcRasterTime, rfRasterTime),
%                    an irregularly-sampled ("extended") shape requires
%                    every time point to lie on an RF raster edge
%         trap events: .riseTime, .flatTime and .fallTime each on the
%                    gradient raster
%     - On-raster checks use a tolerance relative to the raster period:
%       |t/raster - round(t/raster)| < 1e-9.
%     - Struct-array arguments (e.g. arrays of extension events) are
%       silently skipped by the per-event checks. Likewise a struct
%       without recognized timing fields is not checked: passing a whole
%       block struct from mr.Sequence/getBlock validates only the total
%       duration, not the contained events - pass the events themselves
%       instead.
%     - Report quirk: for regularly-sampled rf shapes the report includes
%       a 'dwell:' entry derived from the time vector even though rf
%       events carry no dwell field.
%     - Requesting the third output while passing no events raises
%       MATLAB:unassignedOutputs.
%
%   EXAMPLE
%     sys = mr.opts('MaxGrad', 28, 'GradUnit', 'mT/m', ...
%                   'MaxSlew', 150, 'SlewUnit', 'T/m/s');
%     Nx = 256;  fov = 256e-3;  deltak = 1/fov;
%     gx  = mr.makeTrapezoid('x', 'FlatArea', Nx*deltak, ...
%                            'FlatTime', 3.2e-3, 'system', sys);
%     adc = mr.makeAdc(Nx, 'Duration', gx.flatTime, ...
%                      'Delay', gx.riseTime, 'system', sys);
%     [is_ok, text_error, total_dur] = mr.checkTiming(sys, gx, adc);
%     assert(is_ok, 'timing check failed: %s', text_error);
%     % For a whole sequence use the higher-level wrapper instead:
%     %   [ok, error_report] = seq.checkTiming();
%
%   SEE ALSO
%     mr.Sequence/checkTiming, mr.calcDuration, mr.opts

    if (isempty(varargin))
        text_error=['empty or damaged block detected' ];
        is_ok=false;
        return;
    end
    total_dur=mr.calcDuration(varargin{:});
    is_ok=div_check(total_dur,system.blockDurationRaster);
    if (is_ok)
        text_error='';
    else
        text_error=['total duration:' num2str(total_dur*1e6) 'us' ];
    end
    for i=1:length(varargin)
        e=varargin{i};
        if isnumeric(e) % special handling for blockDuration
            continue;
        end
        assert(isstruct(e), 'wrong format of the variable aguments, list of structures is expected');
        ok=true;
        if length(e)>1
            % for now this is only the case for arrays of extensions, but
            % we actually cannot check extensons anyway...
            continue;
        end
        if isfield(e, 'type') && (strcmp(e.type,'adc') || strcmp(e.type,'rf') || strcmp(e.type,'output'))
            raster=system.rfRasterTime;
        else
            raster=system.gradRasterTime;
        end
        if isfield(e, 'delay')
            if e.delay<-eps
                ok=false;
            end
            if ~div_check(e.delay,raster)
                ok=false;
            end
        end
        if isfield(e, 'duration')
            if ~div_check(e.duration,raster)
                ok=false;
            end
        end
        if isfield(e, 'dwell') % special case ADC
            if e.dwell<system.adcRasterTime || abs(round(e.dwell/system.adcRasterTime)*system.adcRasterTime - e.dwell)>1e-10
                ok=false;
            end
        end
        if isfield(e, 'type') && strcmp(e.type,'rf')
            % check time vector
            if ~div_check(e.shape_dur,system.rfRasterTime)
                ok=false;
            end
            if length(e.t)>=4
                rt=e.t/system.rfRasterTime;
                drt=diff(rt);
                if all(abs(drt(2:end)-drt(1))<1e-9/system.rfRasterTime) % 1ns -- /system.rfRasterTime is necessary because 'rt' is in RF raster units
                    % equal stepping case -- constant dwell time
                    e.dwell=e.t(2)-e.t(1); % add dummy dwell so that it can be logged in case of error
                    if ~div_check(e.dwell,min(system.adcRasterTime,system.rfRasterTime)) % should we check against rfRasterTime or adcRasterTime?
                        ok=false;
                    end
                else
                    % "extended"-shape -- all points should be on RF raster edges
                    if any(abs(rt-round(rt))>1e-6)
                        ok=false; % TODO: add a meaninfull error message, for now it will look very cryptic
                    end
                end
            end
        end
        if isfield(e, 'type') && strcmp(e.type,'trap')
            if ~div_check(e.riseTime, system.gradRasterTime) || ~div_check(e.flatTime, system.gradRasterTime) || ~div_check(e.fallTime, system.gradRasterTime)
                ok=false;
            end
        end
        if ~ok
            is_ok=false;
            if ~isempty(text_error)
                text_error = [text_error ' '];
            end
            text_error = [text_error '[ '];
            if isfield(e, 'type')
                text_error = [text_error 'type:' e.type ' ' ];
            end
            if isfield(e, 'delay')
                text_error = [text_error 'delay:' num2str(e.delay*1e6) 'us ' ];
            end
            if isfield(e, 'duration')
                text_error = [text_error 'duration:' num2str(e.duration*1e6) 'us ' ];
            end
            if isfield(e, 'shape_dur')
                text_error = [text_error 'shape_dur:' num2str(e.shape_dur*1e6) 'us ' ];
            end            
            if isfield(e, 'dwell')
                text_error = [text_error 'dwell:' num2str(e.dwell*1e9) 'ns ' ];
            end
            if isfield(e, 'type') && strcmp(e.type,'trap')
                text_error = [text_error 'riseTime:' num2str(e.riseTime*1e6) 'us flatTime:' num2str(e.flatTime*1e6) 'us fallTime:' num2str(e.fallTime*1e6) 'us '];
            end
            text_error = [text_error ']'];
        end
    end
end

function out = div_check(a, b)
%  checks wheher a can be divided by b to an accuracy of 1e-9
    c = a / b;
    out = (abs( c - round(c) ) < 1e-9);
end

