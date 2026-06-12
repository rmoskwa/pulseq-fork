function rfShim = makeRfShim(shimVec)
%makeRfShim Create an RF shimming event.
%
%   PURPOSE
%     Creates an RF shimming extension event that specifies one complex
%     weight (amplitude scaling and phase offset) per transmit channel
%     for parallel-transmit (pTx) systems. Added to a sequence block
%     with mr.Sequence/addBlock, the event is written to the .seq file
%     as an RF_SHIMS extension (introduced in Pulseq format revision
%     1.5.1) and acts only on the RF pulse of the same block. A block
%     without an RF pulse accepts the event, but the shim then has no
%     effect and the interpreter may ignore it. RF shimming is marked
%     experimental in the Pulseq specification.
%
%   SIGNATURES
%     rfShim = mr.makeRfShim(shimVec)
%
%     The single positional argument is required; there are no
%     name/value parameters and no system parameter.
%
%   INPUTS
%     shimVec  [required]  numeric vector (real or complex), one element
%                          per transmit channel: abs(shimVec(k)) is the
%                          dimensionless amplitude scaling and
%                          angle(shimVec(k)) the phase offset in radians
%                          applied to channel k. Stored as shimVec(:),
%                          so any shape is flattened to one column. The
%                          input is not validated: empty, matrix, or
%                          non-numeric input is accepted silently.
%
%   OUTPUT
%     rfShim  struct with fields (in order returned by fieldnames):
%       .type        char, always 'rfShim'; identifies the struct as an
%                    RF shim extension to mr.Sequence/addBlock
%       .shimVector  Nx1 double (real or complex), dimensionless: the
%                    per-channel weights as passed in, reshaped to a
%                    column
%
%   NOTES
%     - At most one RF shim event per block. mr.Sequence/addBlock does
%       not enforce this: a second event in the same block is accepted
%       silently and the error 'Only one RF shim extension object per
%       block is allowed' only fires later, from mr.Sequence/getBlock.
%     - In the .seq file the event is stored as magnitude/phase pairs,
%       'id num_chan magn_c1 phase_c1 magn_c2 phase_c2 ...', with the
%       phases in radians.
%     - The number of channels is fixed by the length of shimVec and is
%       not checked against any hardware description. Per the Pulseq
%       specification, an interpreter should ignore the setting (and
%       may warn or error) if it does not match the number of transmit
%       channels of the scanner.
%     - Like gradients, the event can be pre-registered to speed up
%       addBlock in tight loops: rfShim.id =
%       seq.registerRfShimEvent(rfShim); an id-carrying event skips the
%       event-library lookup.
%
%   EXAMPLE
%     % GRE-type excitation with a two-channel RF shim: nominal
%     % amplitude on both channels, 90 deg phase shift on channel 2
%     sys = mr.opts('MaxGrad', 28, 'GradUnit', 'mT/m', ...
%                   'MaxSlew', 150, 'SlewUnit', 'T/m/s', ...
%                   'rfRingdownTime', 20e-6, 'rfDeadTime', 100e-6);
%     seq = mr.Sequence(sys);
%     [rf, gz] = mr.makeSincPulse(15*pi/180, 'Duration', 3e-3, ...
%         'SliceThickness', 5e-3, 'apodization', 0.42, ...
%         'timeBwProduct', 4, 'system', sys, 'use', 'excitation');
%     rfShim = mr.makeRfShim([1, exp(1i*pi/2)]);
%     seq.addBlock(rf, gz, rfShim);
%
%   SEE ALSO
%     mr.Sequence/addBlock, mr.makeRotation

rfShim=struct('type','rfShim','shimVector',shimVec(:));

end
