function [X, tm] = ehep_epoching(signal, rUsed, P)
%EHEP_EPOCHING  Step 2.1: cut one epoch around every R-peak.
%
%   [X, tm] = ehep_epoching(signal, rUsed, P)
%
%   INPUT
%     signal   1 x N time series (one channel)
%     rUsed    R-peaks (samples) already selected by ehep_select_rpeaks (all epochs inside the signal)
%     P        parameters (P.fs, P.epochWin are used)
%
%   OUTPUT
%     X        nEpochs x T matrix: row k = signal(rUsed(k) + lags), i.e. the epoch of the k-th R-peak.
%              No baseline correction here (it is done in step 2.2).
%     tm       1 x T time of every epoch sample (ms), 0 = R-peak
%
%   TIME AXIS  lags = sample offsets from the R-peak = round(t1/dt) : round(t2/dt), with
%              [t1 t2] = P.epochWin and dt = 1000/P.fs (ms); tm = lags * dt. The window limits are
%              rounded to the nearest sample (difference from P.epochWin < half a sample).

dt   = 1000 / P.fs;                                               % duration of one sample (ms)
lags = round(P.epochWin(1) / dt) : round(P.epochWin(2) / dt);     % sample offsets from the R-peak
tm   = lags * dt;                                                 % the same offsets in ms (0 = R-peak)

if isempty(rUsed)                      % no usable R-peak: empty matrix with the right width
    X = zeros(0, numel(lags));
    return
end

idx = rUsed(:) + lags;                 % nEpochs x T matrix of sample indices (implicit expansion)
X   = signal(idx);                     % the same shape as idx: one epoch per row
X   = reshape(X, size(idx));           % (guarantees the nEpochs x T shape also when nEpochs = 1)
end
