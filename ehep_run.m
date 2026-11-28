function res = ehep_run(signal, rpeaks, P)
%EHEP_RUN  Complete eHEP analysis of one time series: real R-peaks (+ surrogate R-peaks if asked).
%
%   res = ehep_run(signal, rpeaks, P)
%
%   INPUT
%     signal   time series of ONE channel (vector, N samples), sampled at P.fs.
%              Use NaN for missing / removed samples: epochs containing NaN are not used.
%     rpeaks   R-peak times of the SAME recording, in samples (P.rpeakUnit = 'samples', sample 1 =
%              first sample of the signal) or in seconds (P.rpeakUnit = 'seconds', 0 s = first sample)
%     P        parameters (see ehep_check_params for the full list and the defaults)
%
%   PIPELINE
%     1. PRELIMINARY
%       1.1  ehep_check_params      defaults + checks of the parameters
%       1.2  ehep_select_rpeaks     usable R-peaks (complete epoch inside the signal, no NaN)
%     2. eHEP AT THE REAL R-PEAKS
%       2.1  ehep_epoching          one epoch per usable R-peak
%       2.2  erp_reject             baseline correction + rejection of the outlier epochs
%       2.3  ehep_detect            eHEP yes / no in every kept epoch
%       2.4  ehep_average           eHEP trace (mean / median of the eHEP epochs) + features
%     3. SURROGATE ANALYSIS (only if P.surrogate.do)
%       3.1  ehep_surrogate_rpeaks  surrogate R-peak series at quasi-random times (saved in
%                                   P.surrogate.file if given)
%       3.2  for every surrogate series: 1.2 + 2.1-2.4, exactly the same code and parameters
%
%   Steps 1, 2 and 3 run one after the other and are independent: step 3 starts only when the real
%   R-peaks are completely analysed, and it only needs their usable R-peaks (step 1.2).
%   Steps 2.1-2.4 are written ONCE, in the local function steps_2 at the end of this file: step 2
%   calls it for the real R-peaks, step 3.2 calls it again for every surrogate series. In this way
%   real and surrogate R-peaks are analysed by exactly the same code.
%
%   OUTPUT  res (structure; saved in P.output.file if given)
%     res.P            complete parameters used
%     res.real         results at the real R-peaks:
%       .tm            1 x T time of the epoch samples (ms), 0 = R-peak
%       .select        what step 1.2 discarded (nInput, nDuplicate, nOutside, nNaN, nUsed)
%       .rpeaksUsed    nUsed x 1 R-peaks (samples) that produced an epoch
%       .keep          nUsed x 1 logical: epoch kept by the rejection (step 2.2)
%       .nUsed         number of epochs cut (step 2.1)
%       .nKept         number of epochs kept (step 2.2)
%       --- single epochs (nUsed x 1; NaN / false for the rejected epochs) ---
%       .flag          detection flag (see ehep_detect; "rejected" for the rejected epochs)
%       .isHEP         true = eHEP
%       .latency       ms of the eHEP peak
%       .amplitude     |eHEP peak|
%       .sign          +1 / -1
%       --- eHEP of the series ---
%       .trace         1 x T eHEP trace (P.average.stat of the eHEP epochs; P.average.signMode)
%       .traceAll      1 x T mean of all the kept epochs (classic HEP)
%       .nHEP, .nPos, .nNeg, .nTrace   counts (see ehep_average)
%       .rate          % of the kept epochs with an eHEP = 100 * nHEP / nKept
%       .latencyMean   mean latency of the eHEP (ms)
%       .ampAbs        mean |peak|;   .ampSigned  mean signed peak
%       .trials        nKept x T kept epochs, baseline-corrected (only if P.output.keepTrials = true)
%     res.surrogate    (only if P.surrogate.do) results at the surrogate R-peaks:
%       .rpeaks        nSur x 1 cell, surrogate R-peaks (samples)
%       .info          diagnostics of the surrogate series (ehep_surrogate_rpeaks: nEvents,
%                      minDistMs, medianDistMs)
%       .trace         nSur x T eHEP trace of every surrogate series
%       .traceAll      nSur x T mean of all the kept epochs of every surrogate series
%       .nUsed, .nKept, .nHEP, .nPos, .nNeg, .rate, .latencyMean, .ampAbs, .ampSigned
%                      nSur x 1, the same features as res.real
%       .pRate         p-value of the real eHEP rate against the surrogates (right tail):
%                      (1 + number of surrogates with rate >= real rate) / (nSur + 1)
%                      (the smallest possible p is 1 / (nSur + 1))
%     res.date         date and time of the analysis
%
%   REQUIRES  erp_reject.m (folder 'external'; Citi, Poli & Cinel 2010, J Neural Eng 7:056006),
%             findpeaks (Signal Processing Toolbox)

% =============================================================================================
% 1. PRELIMINARY
% =============================================================================================
% ---- 1.1 parameters: defaults + checks --------------------------------------------------------
P = ehep_check_params(P);
assert(isvector(signal) && numel(signal) > 1, 'signal must be ONE time series (a vector).');
signal = double(signal(:))';                        % row vector, double precision

rpeaks = double(rpeaks(:));                         % R-peaks as a column
if strcmp(P.rpeakUnit, 'seconds')
    rpeaks = round(rpeaks * P.fs) + 1;              % seconds -> samples (0 s = sample 1)
end

% ---- 1.2 usable real R-peaks (complete epoch inside the signal, no NaN) ---------------------------
[rUsed, select] = ehep_select_rpeaks(signal, rpeaks, P);

% =============================================================================================
% 2. eHEP AT THE REAL R-PEAKS  (steps 2.1-2.4 in the local function steps_2)
% =============================================================================================
[A, D, Xb, keep, tm] = steps_2(signal, rUsed, P, true);

% ---- results of the real R-peaks ----------------------------------------------------------------
nUsed = numel(rUsed);
R.tm         = tm;
R.select     = select;
R.rpeaksUsed = rUsed;
R.keep       = keep;
R.nUsed      = nUsed;
R.nKept      = sum(keep);
% single-epoch results on the list of ALL the cut epochs (rejected ones: NaN / false)
R.flag       = repmat("rejected", nUsed, 1);   R.flag(keep)      = D.flag;
R.isHEP      = false(nUsed, 1);                R.isHEP(keep)     = D.isHEP;
R.latency    = nan(nUsed, 1);                  R.latency(keep)   = D.latency;
R.amplitude  = nan(nUsed, 1);                  R.amplitude(keep) = D.amplitude;
R.sign       = nan(nUsed, 1);                  R.sign(keep)      = D.sign;
% eHEP of the real R-peaks
R.trace       = A.trace;
R.traceAll    = A.traceAll;
R.nHEP        = A.nHEP;
R.nPos        = A.nPos;
R.nNeg        = A.nNeg;
R.nTrace      = A.nTrace;
R.rate        = 100 * A.nHEP / max(R.nKept, 1);  % max(., 1): rate = 0 (not NaN) when no epoch is kept
R.latencyMean = A.latency;
R.ampAbs      = A.ampAbs;
R.ampSigned   = A.ampSigned;
if P.output.keepTrials
    R.trials = Xb;                              % kept epochs, baseline-corrected
end
fprintf(['Real R-peaks: %d given, %d used (%d outside the signal, %d with NaN, %d duplicates); ' ...
         '%d epochs kept; %d eHEP (rate %.1f%%: %d positive, %d negative)\n'], ...
        select.nInput, nUsed, select.nOutside, select.nNaN, select.nDuplicate, R.nKept, R.nHEP, ...
        R.rate, R.nPos, R.nNeg);

res.P    = P;
res.real = R;

% =============================================================================================
% 3. SURROGATE ANALYSIS (only if P.surrogate.do)
% =============================================================================================
if P.surrogate.do

    % ---- 3.1 surrogate R-peaks (quasi-random times), built from the usable real R-peaks of step 1.2 ----
    rng(P.surrogate.seed);                          % the same seed = the same surrogates
    [Rs, info] = ehep_surrogate_rpeaks(rUsed, P);
    nSur = numel(Rs);
    fprintf(['Surrogates (quasi-random): %d series, %.0f-%.0f events (real: %d), events at least %.0f ms ' ...
             'from a real R-peak (median distance %.0f ms)\n'], nSur, min(info.nEvents), max(info.nEvents), ...
            numel(rUsed), min(info.minDistMs), median(info.medianDistMs));
    if any(info.nEvents < numel(rUsed))
        warning('ehep_run:fewSurrogateEvents', ['%d surrogate series have fewer events than real R-peaks ' ...
                '(min %d of %d): reduce P.surrogate.minDistMs or raise P.surrogate.maxRedraw.'], ...
                sum(info.nEvents < numel(rUsed)), min(info.nEvents), numel(rUsed));
    end
    if ~isempty(P.surrogate.file)                   % save the surrogate R-peaks
        surrogateRpeaks = Rs;  realRpeaks = rUsed;  fs = P.fs;  parSurrogate = P.surrogate; %#ok<NASGU>
        save(P.surrogate.file, 'surrogateRpeaks', 'realRpeaks', 'info', 'fs', 'parSurrogate');
        fprintf('Surrogate R-peaks saved: %s\n', P.surrogate.file);
    end

    % ---- 3.2 steps 1.2 + 2.1-2.4 at every surrogate series (the same code as for the real R-peaks) -------
    S.rpeaks   = Rs;
    S.info     = info;
    S.trace    = nan(nSur, numel(tm));              % one row per surrogate series
    S.traceAll = nan(nSur, numel(tm));
    feat = {'nUsed', 'nKept', 'nHEP', 'nPos', 'nNeg', 'rate', 'latencyMean', 'ampAbs', 'ampSigned'};
    for f = feat, S.(f{1}) = nan(nSur, 1); end      % one value per surrogate series
    for n = 1:nSur
        r = ehep_select_rpeaks(signal, Rs{n}, P);   % 1.2 (e.g. events falling in a NaN gap are removed)
        [As, ~, ~, ks] = steps_2(signal, r, P, false);   % 2.1-2.4
        S.trace(n, :)    = As.trace;
        S.traceAll(n, :) = As.traceAll;
        S.nUsed(n)       = numel(r);
        S.nKept(n)       = sum(ks);
        S.nHEP(n)        = As.nHEP;
        S.nPos(n)        = As.nPos;
        S.nNeg(n)        = As.nNeg;
        S.rate(n)        = 100 * As.nHEP / max(sum(ks), 1);
        S.latencyMean(n) = As.latency;
        S.ampAbs(n)      = As.ampAbs;
        S.ampSigned(n)   = As.ampSigned;
        if mod(n, 10) == 0 || n == nSur
            fprintf('  surrogate %d / %d\n', n, nSur);
        end
    end

    % ---- eHEP rate: real vs surrogates (right tail: more eHEP than expected without heartbeat locking)
    S.pRate = (1 + sum(S.rate >= R.rate)) / (nSur + 1);
    fprintf('eHEP rate: real %.1f%%, surrogates median %.1f%% -> p = %.3f (right tail)\n', ...
            R.rate, median(S.rate), S.pRate);
    res.surrogate = S;
end

% =============================================================================================
% SAVE
% =============================================================================================
res.date = datetime('now');
if ~isempty(P.output.file)
    save(P.output.file, 'res', '-v7.3');            % -v7.3: also for large results
    fprintf('Results saved: %s\n', P.output.file);
end
end


% =============================================================================================
% LOCAL FUNCTION: STEPS 2.1-2.4 FOR ONE SERIES OF R-PEAKS (real in step 2, surrogate in step 3.2)
% =============================================================================================
function [A, D, Xb, keep, tm] = steps_2(signal, r, P, isReal)
%STEPS_2  Epoching, outlier rejection, eHEP detection and average for the R-peaks r.
%   INPUT   signal  1 x N time series;  r  usable R-peaks (samples, from ehep_select_rpeaks);
%           P  parameters;  isReal  true for the real R-peaks (only used to show warnings once)
%   OUTPUT  A     eHEP trace and features (ehep_average)
%           D     single-epoch detection of the kept epochs (ehep_detect)
%           Xb    nKept x T kept epochs, baseline-corrected
%           keep  numel(r) x 1 logical: epoch kept by the rejection
%           tm    1 x T time of the epoch samples (ms)

% ---- 2.1 epoching ------------------------------------------------------------------------------
[X, tm] = ehep_epoching(signal, r, P);              % nEpochs x T, one epoch per R-peak
nEp = size(X, 1);
ib  = find(tm >= P.baselineWin(1) & tm <= P.baselineWin(2));   % samples of the baseline window

% ---- 2.2 baseline correction + rejection of the outlier epochs (erp_reject) ----------------------
%   erp_reject (Citi et al. 2010): every epoch is baseline-corrected (mean of samples ib), then at
%   every time sample the quartiles Q1, Q3 of all the epochs give the strip [Q1 - G*IQR, Q3 + G*IQR];
%   an epoch outside the strip for more than a fraction Q of its samples is rejected.
%   Outputs used: 2nd = logical vector of the kept epochs; 6th = all the epochs baseline-corrected.
%   It is always called with all its 4 inputs (with exactly 3 inputs its 4th one is not defined).
if P.reject.do && nEp >= 4
    [~, keep, ~, ~, ~, Xbas] = erp_reject(X, [ib(1) ib(end)], P.reject.G, P.reject.Q);
else
    % rejection not asked, or too few epochs for meaningful quartiles: baseline correction only
    if P.reject.do && nEp > 0 && isReal
        warning('ehep_run:fewEpochs', 'Only %d epochs: outlier rejection skipped.', nEp);
    end
    keep = true(nEp, 1);                            % every epoch kept
    Xbas = X - mean(X(:, ib), 2);                   % mean of the baseline subtracted from every epoch
end
keep = logical(keep(:));                            % column vector
Xb   = Xbas(keep, :);                               % kept epochs, baseline-corrected

% ---- 2.3 eHEP detection in every kept epoch -------------------------------------------------------
D = ehep_detect(Xb, tm, P);

% ---- 2.4 eHEP trace (mean / median of the eHEP epochs) and features -----------------------------------
A = ehep_average(Xb, D, P);
end
