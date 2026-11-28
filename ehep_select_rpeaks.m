function [rUsed, info] = ehep_select_rpeaks(signal, rpeaks, P)
%EHEP_SELECT_RPEAKS  Step 1.2: keep only the R-peaks whose whole epoch can be cut from the signal.
%
%   [rUsed, info] = ehep_select_rpeaks(signal, rpeaks, P)
%
%   INPUT
%     signal   1 x N time series (one channel)
%     rpeaks   R-peaks in SAMPLES of the signal (sample 1 = first sample of the signal).
%              (ehep_run converts them from seconds when P.rpeakUnit = 'seconds')
%     P        parameters (P.fs, P.epochWin are used)
%
%   OUTPUT
%     rUsed    column vector: the R-peaks (samples) that can be used, sorted
%     info     structure describing what was discarded:
%              .nInput      number of R-peaks given
%              .nDuplicate  R-peaks given more than once (counted once)
%              .nOutside    R-peaks whose epoch starts before the first or ends after the last sample
%              .nNaN        R-peaks whose epoch contains NaN samples (gaps / removed segments)
%              .nUsed       R-peaks kept
%
%   Preliminary step, called by ehep_run before the epoching: once for the real R-peaks and, in step
%   3.2, for every surrogate series.
%
%   An R-peak at sample r is usable if:
%     1. r + lags(1)   >= 1          (the epoch does not start before the signal)
%     2. r + lags(end) <= N          (the epoch does not end after the signal)
%     3. signal(r + lags) has no NaN (no missing data inside the epoch)

dt   = 1000 / P.fs;                                               % duration of one sample (ms)
lags = round(P.epochWin(1) / dt) : round(P.epochWin(2) / dt);     % sample offsets of the epoch from the R-peak
N = numel(signal);                     % length of the signal (samples)

% ---- R-peaks as integer samples, sorted, each counted once ------------------------------------
r      = round(rpeaks(:));             % column, integer samples
nInput = numel(r);
r      = unique(r);                    % sorted, duplicates removed

% ---- 1 + 2: the whole epoch is inside the signal ----------------------------------------------
inside = (r + lags(1) >= 1) & (r + lags(end) <= N);

% ---- 3: no missing samples (NaN) inside the epoch ----------------------------------------------
noNaN = false(size(r));                % false for the R-peaks outside the signal
for k = find(inside)'                  % only the R-peaks whose epoch is inside the signal
    noNaN(k) = ~any(isnan(signal(r(k) + lags)));
end

% ---- result -------------------------------------------------------------------------------------
rUsed = r(inside & noNaN);
info  = struct('nInput',     nInput, ...
               'nDuplicate', nInput - numel(r), ...
               'nOutside',   sum(~inside), ...
               'nNaN',       sum(inside & ~noNaN), ...
               'nUsed',      numel(rUsed));
end
