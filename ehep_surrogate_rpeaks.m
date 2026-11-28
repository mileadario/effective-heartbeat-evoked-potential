function [Rs, info] = ehep_surrogate_rpeaks(R, P)
%EHEP_SURROGATE_RPEAKS  Step 3.1: surrogate R-peak series at quasi-random times (NOT locked to the heart).
%
%   [Rs, info] = ehep_surrogate_rpeaks(R, P)
%
%   INPUT
%     R    real R-peaks (samples), already selected by ehep_select_rpeaks (step 1.2; sorted, unique)
%     P    parameters: P.fs and P.surrogate (nSur, minDistMs, maxRedraw).
%          The random generator must be seeded BEFORE the call (ehep_run uses P.surrogate.seed).
%
%   OUTPUT
%     Rs    P.surrogate.nSur x 1 cell; Rs{n} = column vector of the n-th surrogate series (samples,
%           sorted, unique)
%     info  structure with one value per surrogate series:
%           .nEvents        number of surrogate events (= number of real R-peaks, unless the
%                           recording leaves too little room: see below)
%           .minDistMs      smallest distance of a surrogate event from a real R-peak (ms)
%           .medianDistMs   median distance of the surrogate events from the nearest real R-peak (ms)
%
%   METHOD (quasi-random times)
%     1. candidate events are drawn at uniformly random samples between the first and the last real
%        R-peak; since R(1) and R(end) have a complete epoch, every surrogate event has one as well
%     2. candidates closer than P.surrogate.minDistMs to ANY real R-peak are discarded
%     3. new candidates are drawn (at most P.surrogate.maxRedraw rounds) until the series contains
%        exactly as many events as real R-peaks; surplus valid events are discarded at random
%   Each surrogate series has the same number of events and the same recording interval as the real
%   series, but no cardiac rhythm and no fixed relation to the heartbeat. If the RR intervals are so
%   short that the allowed room is too small, the series can stay shorter than the real one (a
%   warning is shown by ehep_run).

assert(numel(R) >= 3, 'At least 3 usable R-peaks are needed to build surrogates.');
R = sort(round(R(:)));                              % column, increasing, integer samples
S = P.surrogate;
ms2smp  = P.fs / 1000;                              % ms -> samples
minDist = S.minDistMs * ms2smp;                     % minimum distance from a real R-peak (samples)

Rs = cell(S.nSur, 1);
info = struct('nEvents', nan(S.nSur, 1), 'minDistMs', nan(S.nSur, 1), 'medianDistMs', nan(S.nSur, 1));
for n = 1:S.nSur
    Rs{n} = one_series(R, minDist, S.maxRedraw);    % one surrogate series
    d = dist_to(Rs{n}, R);                          % distance of every event from the real R-peaks
    info.nEvents(n)      = numel(Rs{n});
    info.minDistMs(n)    = min(d) / ms2smp;
    info.medianDistMs(n) = median(d) / ms2smp;
end
end


% =============================================================================================
function Rs = one_series(R, minDist, maxRedraw)
% one surrogate series with numel(R) events, uniformly random in [R(1), R(end)], none closer than
% minDist to a real R-peak. Candidates are drawn in rounds (twice the missing events per round).
n  = numel(R);
Rs = zeros(0, 1);  it = 0;
while numel(Rs) < n && it < maxRedraw
    c  = randi([R(1) R(end)], 2 * (n - numel(Rs)), 1);    % candidate events (samples)
    c  = c(dist_to(c, R) >= minDist);                       % far enough from every real R-peak
    Rs = unique([Rs; c]);                                   % each sample once
    it = it + 1;
end
if numel(Rs) > n, Rs = Rs(randperm(numel(Rs), n)); end    % exactly n events
Rs = sort(Rs(:));
end

function d = dist_to(Rs, R)
% distance (samples) of every event of Rs from the nearest real R-peak of R
idx = interp1(R, (1:numel(R))', Rs, 'nearest', 'extrap');   % index of the nearest real R-peak
d   = abs(Rs - R(idx));
end
