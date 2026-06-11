function [varargout] = align(varargin)
%align Set alignment of events within a block by adjusting their delays.
%
%   PURPOSE
%     Rewrites the delay fields of a set of events (gradients, RF pulses,
%     ADC, delays, ...) so that each event is left-, center-, or
%     right-aligned within a common block duration. The block duration is
%     the longest event duration (pre-existing delays included), or an
%     explicitly required duration if a numeric argument is given. Typical
%     use is right-aligning prephasers or spoilers so they end together at
%     the end of the block. The returned events are consumed by
%     mr.Sequence/addBlock, either individually or as a cell array.
%
%   SIGNATURES
%     [e1, e2, ...]  = mr.align(spec, e1, e2, ...)        % one spec for all
%     [e1, e2, ...]  = mr.align(spec, e1, spec, e2, ...)  % per-event specs
%     [e1, ..., dur] = mr.align(spec, e1, ..., duration)  % required duration
%     evs            = mr.align(spec, e1, e2, ...)        % single cell output
%     seq.addBlock(mr.align(spec, e1, e2, ...))           % inline use
%
%     spec is 'left', 'center' or 'right'. The first argument must be a
%     spec; each spec applies to all following events until the next spec.
%     At most one numeric argument (the required block duration, seconds)
%     may appear anywhere after the first spec.
%
%   INPUTS
%     spec       [required]    char, 'left' | 'center' | 'right'.
%                              Alignment for the events that follow, up to
%                              the next spec string.
%     e1, e2...  [required]    Pulseq event structs accepted by
%                              mr.calcDuration (gradient, RF, ADC, delay,
%                              trigger, ...). Events must not be registered
%                              with a sequence yet, i.e. must not carry an
%                              'id' field.
%     duration   [optional]    double, required block duration, seconds.
%                              Must be >= the natural block duration. At
%                              most one numeric argument is allowed.
%
%   OUTPUT
%     Copies of the input events, in input order, with only the .delay
%     field (seconds) rewritten; all other fields are unchanged. The
%     number of requested outputs selects the form:
%       - one output per event: each aligned event returned separately;
%       - one output per event plus one (only if duration was given): the
%         last output additionally returns the required duration, seconds;
%       - a single output with two or more events: a cell array of the
%         aligned events, which mr.Sequence/addBlock accepts directly; if
%         a duration was given it is appended as the last cell element
%         (with a single event, the bare struct is returned, not a cell,
%         and any required duration is dropped);
%       - fewer outputs than events (and not 1): the first events in
%         order, with a warning; use ~ to discard outputs explicitly.
%
%   ERRORS
%     - 'first parameter must be a string': the first argument is not a
%       char alignment spec.
%     - 'invalid alignment spec': a spec string is not 'left', 'center' or
%       'right'.
%     - 'More than one numeric parameter given to align()': two or more
%       numeric arguments were passed.
%     - 'Required block duration is X s but actual block duration is Y s':
%       the events need more time than the requested duration.
%     - 'attempting to align() readily registered object! ...': an event
%       carries an 'id' field because it was already added to a sequence.
%       Align before adding, or deregister with rmfield(ev, 'id').
%     - 'the number of output arguments (N) exceeds the number of sequence
%       objects (M) passed to the function.': more outputs requested than
%       events (the extra duration output is allowed only if a duration
%       was given).
%     - 'align() attempts to set a negative delay, ...': defensive check
%       on 'right' alignment; does not trigger for events with
%       non-negative delays.
%
%   NOTES
%     - Pre-existing delays count toward the natural block duration but
%       are then overwritten: 'left' sets the delay to 0, 'center'
%       centers the event within the block duration, and 'right' sets
%       the delay so the event ends exactly at the block duration, all
%       regardless of the previous delay value.
%     - WARNING: 'center' may produce delays that are not multiples of
%       the gradient raster time.
%     - In the single-output (cell) form a required duration is passed
%       through as the last cell element, so
%       seq.addBlock(mr.align('left', e1, e2, dur)) creates a block of
%       duration dur (mr.Sequence/addBlock interprets a single numeric
%       argument as the required block duration).
%
%   EXAMPLE
%     sys = mr.opts('MaxGrad', 30, 'GradUnit', 'mT/m', ...
%                   'MaxSlew', 170, 'SlewUnit', 'T/m/s');
%     fov = 250e-3;  Nx = 64;  deltak = 1/fov;
%     gx    = mr.makeTrapezoid('x', sys, 'FlatArea', Nx*deltak, 'FlatTime', 3.2e-4);
%     gxPre = mr.makeTrapezoid('x', sys, 'Area', -gx.area/2, 'Duration', 1e-3);
%     gyPre = mr.makeTrapezoid('y', sys, 'Area', -Nx/2*deltak, 'Duration', 5e-4);
%     % right-align both prephasers so they finish together
%     [gxPre, gyPre] = mr.align('right', gxPre, gyPre);  % gyPre.delay is now 0.5e-3
%     seq = mr.Sequence(sys);
%     seq.addBlock(gxPre, gyPre);
%     % inline form: mixed alignment, cell output goes straight to addBlock
%     seq.addBlock(mr.align('left', gxPre, 'right', gyPre));
%
%   SEE ALSO
%     mr.calcDuration, mr.makeDelay, mr.Sequence/addBlock
%
%   Maxim Zaitsev <maxim.zaitsev@uniklinik-freiburg.de>

alignment_options={'left', 'center', 'right'};
% parse parameters
if ~ischar(varargin{1})
    error('first parameter must be a string');
end
curr_align=find(strcmp(varargin{1},alignment_options));
if isempty(curr_align)
    error('invalid alignment spec');
end
iobjects=[];
alignments=[];
required_duration=[];

for i=2:length(varargin)
    if ischar(varargin{i})
        curr_align=find(strcmp(varargin{i},alignment_options));
        if isempty(curr_align)
            error('invalid alignment spec');
        end
        continue;
    end
    if isnumeric(varargin{i})
        if ~isempty(required_duration)
            error('More than one numeric parameter given to align()');
        end
        required_duration=varargin{i};
        continue;
    end
    iobjects(end+1)=i;
    alignments=[alignments curr_align];
end

objects={varargin{iobjects}};

dur=mr.calcDuration(objects);
if ~isempty(required_duration)
    if dur-required_duration>eps
        error('Required block duration is %g s but actual block duration is %g s', required_duration, dur);
    end
    dur=required_duration;
end

% set new delays
for i=1:length(objects)
    if isfield(objects{i},'id')
        error('attempting to align() readily registered object! please register objects after calling this function or deregister the argument(s) by calling rmfield(...,''id'')');
    end
    switch alignments(i)
        case 1
            objects{i}.delay=0;
        case 2
            objects{i}.delay=(dur - mr.calcDuration(objects{i}) + objects{i}.delay)/2;
        case 3
            ev=objects{i};
            ev_dur=mr.calcDuration(ev);
            %if isfield(ev,'ringdownTime')
            %    ev_dur=ev_dur+ev.ringdownTime;
            %end
            objects{i}.delay=dur - ev_dur + objects{i}.delay;
            if objects{i}.delay < 0
                error('align() attempts to set a negative delay, probably some RF pulses ignore rfRingdownTime');
            end
    end
end

if nargout==length(objects)
    varargout=objects;
elseif ~isempty(required_duration) && nargout==length(objects)+1
    varargout=objects;
    varargout{end+1}=required_duration;
elseif nargout==1
    if isempty(required_duration)
        varargout={objects};
    else
        varargout={[objects {required_duration}]};
    end
elseif nargout<length(objects)
    warning('not all objects can be assigned to the output arguments; we recommend using ~ to discard output arguments explicitly.');
    nout=min(nargout,length(objects));
    varargout=objects(1:nout);
else
    error(['the number of output arguments (' num2str(nargout) ') exceeds the number of sequence objects (' num2str(length(objects)) ') passed to the function.']);
end

end