function [tt_chg, waveform_chg] = restoreAdditionalShapeSamples(tt,waveform,first,last,gradRasterTime,iBlock)
%restoreAdditionalShapeSamples Restore raster-edge samples of a gradient shape and simplify it.
%
%   PURPOSE
%     Reconstruct the samples on the edges of the gradient raster
%     intervals for an arbitrary-gradient waveform stored only at the
%     raster-interval centers (times (i-0.5)*gradRasterTime), then drop
%     redundant samples on straight segments. A trapezoid that was
%     converted to a sampled shape (e.g. by writing and re-reading a
%     .seq file) is thereby recovered as its few corner points. Internal
%     helper consumed by mr.Sequence/waveforms_and_times (and through it
%     by mr.Sequence/plot and mr.Sequence/waveforms); rarely called from
%     user code.
%
%   SIGNATURES
%     [tt_chg, waveform_chg] = mr.restoreAdditionalShapeSamples( ...
%         tt, waveform, first, last, gradRasterTime)
%     [tt_chg, waveform_chg] = mr.restoreAdditionalShapeSamples( ...
%         tt, waveform, first, last, gradRasterTime, iBlock)
%
%     All arguments are positional and must be given in order; they
%     cannot be passed as name/value pairs.
%
%   INPUTS
%     tt              [required]  column vector (Nx1), seconds, sample
%                                 times of waveform, expected on the
%                                 raster centers: tt(i) =
%                                 (i-0.5)*gradRasterTime. Only used in
%                                 the fallback path (see NOTES); in the
%                                 normal path the output times are
%                                 regenerated from gradRasterTime alone
%                                 and tt is ignored.
%     waveform        [required]  column vector (Nx1), Hz/m, gradient
%                                 amplitudes at the times tt. A row
%                                 vector fails with
%                                 MATLAB:catenate:dimensionMismatch.
%     first           [required]  double, Hz/m, gradient amplitude at
%                                 the start of the shape (t = 0).
%     last            [required]  double, Hz/m, gradient amplitude at
%                                 the end of the shape
%                                 (t = N*gradRasterTime). Only used to
%                                 validate the reconstruction (see
%                                 NOTES) and in the fallback output.
%     gradRasterTime  [required]  double, seconds, gradient raster
%                                 period (e.g. sys.gradRasterTime).
%     iBlock          [optional]  double, block number; used only to
%                                 prefix the mr:restoreShape warning
%                                 text with '[block N] '. No effect on
%                                 the returned shape.
%
%   OUTPUT
%     Two row vectors of equal length M:
%     tt_chg        double, 1xM, seconds, sample times on the half-raster
%                     grid (multiples of gradRasterTime/2), starting at 0
%                     and ending at N*gradRasterTime
%     waveform_chg  double, 1xM, Hz/m, gradient amplitudes at tt_chg
%
%     The pair describes the input waveform as a piecewise-linear shape
%     in which only the points where the slope changes ("corners") plus
%     the first and last point are retained; a constant waveform
%     collapses to just its two end points.
%
%   NOTES
%     - Reconstruction treats every stored center sample as the average
%       of the two surrounding edge samples and recovers the edges
%       recursively starting from first: v(i) = 2*waveform(i) - v(i-1).
%       Edge values that agree with plain midpoint interpolation within
%       2e-5*max(abs(waveform)) are replaced by the smoother
%       interpolated values.
%     - Fallback: if the recursively reconstructed final edge value
%       differs from the recorded last by more than
%       2e-5*max(abs(waveform)), warning mr:restoreShape is emitted
%       ('No reason to panic, this is typical for spirals') and the
%       shape is returned unrestored: the input samples pass through
%       unchanged with (0, first) prepended and
%       (tt(end)+gradRasterTime/2, last) appended. Suppress with
%       warning('OFF', 'mr:restoreShape').
%     - Straight-segment removal keeps the points where the second
%       difference of the oversampled waveform exceeds 1e-8 (absolute,
%       Hz/m).
%
%   EXAMPLE
%     % Recover the corners of a trapezoid stored as a centers-raster shape
%     sys = mr.opts('MaxGrad', 30, 'GradUnit', 'mT/m', ...
%                   'MaxSlew', 170, 'SlewUnit', 'T/m/s');
%     g  = mr.makeTrapezoid('x', 'Area', 1000, 'system', sys);
%     tc = cumsum([0 g.riseTime g.flatTime g.fallTime]);  % corner times
%     n  = round(tc(end)/sys.gradRasterTime);
%     edges   = interp1(tc, g.amplitude*[0 1 1 0], (0:n)*sys.gradRasterTime);
%     centers = 0.5*(edges(1:end-1) + edges(2:end));      % stored samples
%     tt = ((1:n)' - 0.5)*sys.gradRasterTime;
%     [tt_chg, waveform_chg] = mr.restoreAdditionalShapeSamples( ...
%         tt, centers', edges(1), edges(end), sys.gradRasterTime);
%     % tt_chg and waveform_chg now hold just the 4 trapezoid corners
%
%   SEE ALSO
%     mr.makeArbitraryGrad, mr.makeTrapezoid, mr.pts2waveform,
%     mr.Sequence/waveforms_and_times, mr.Sequence/plot

    max_abs=max(abs(waveform));
    odd_step1=[first 2*waveform'];
    odd_step2=odd_step1.*(mod(1:length(odd_step1),2)*2-1);
    waveform_odd_rest=(cumsum(odd_step2).*(mod(1:length(odd_step2),2)*2-1))';
    waveform_odd_interp=[first; 0.5*(waveform(1:end-1)+waveform(2:end)); last];
    if abs(waveform_odd_rest(end)-last)>2e-5*max_abs % what's the reasonable threshold? 
        blInfo='';
        if exist('iBlock')
            blInfo=['[block ' num2str(iBlock) '] '];
        end
        warning('mr:restoreShape',[blInfo 'Last restored point ' ...
                 'differs too much from the recorded last, skipping the shape restoration step; ' ... 
                 'deviation: ' num2str(abs(waveform_odd_rest(end)-last)) 'Hz/m (' num2str(abs(waveform_odd_rest(end)-last)/max_abs*100) '%%); ' ...
                 'No reason to panic, this is typical for spirals. ' ... 
                 'To disable this warning (assuming you know what you are doing) add \n' ...
                 '`warning(''OFF'', ''mr:restoreShape'')´ to your sequence-generating script.']); 
        tt_chg=[0 tt' tt(end)+gradRasterTime/2];
        waveform_chg = [first waveform' last];
        return;
    end
    %figure; plot([0,10e-6+grad.t'],waveform_odd_rest-waveform_odd_interp);
    waveform_odd_mask=abs(waveform_odd_rest-waveform_odd_interp)<=eps+2e-5*max_abs; % threshold ???
    waveform_odd=waveform_odd_interp.*waveform_odd_mask+waveform_odd_rest.*(1-waveform_odd_mask);

    % combine odd & even
    comb=[ 0 waveform' ; waveform_odd' ];
    waveform_os=comb(2:end)';

    tt_odd=(0:(length(waveform_odd_rest)-1))*gradRasterTime;
    tt_os=(0:(length(waveform_os)-1))*gradRasterTime*0.5;

    waveform_even_reint=0.5*(waveform_odd_rest(1:end-1)+waveform_odd_rest(2:end));

    maskChanges = abs([1; diff(waveform_os,2); 1])>1e-8;   % TRUE if values change
    waveform_chg = waveform_os(maskChanges)';                     % Elements without repetitions
    tt_chg=tt_os(maskChanges);
    %figure;plot(grad.tt,grad.waveform);hold on; plot(tt_chg,waveform_chg); plot(tt_chg,waveform_chg,'o');
end                                