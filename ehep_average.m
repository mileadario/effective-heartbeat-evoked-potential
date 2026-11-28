function A = ehep_average(Xb, D, P)
%EHEP_AVERAGE  Step 2.4: average of the single eHEP epochs (the eHEP trace) and summary features.
%
%   A = ehep_average(Xb, D, P)
%
%   INPUT
%     Xb   nKept x T kept epochs, baseline-corrected (step 2.2 in ehep_run)
%     D    single-epoch detection (from ehep_detect): D.isHEP, D.sign, D.latency, D.amplitude
%     P    parameters: P.average.stat ('mean' | 'median'), P.average.signMode
%
%   OUTPUT
%     A.trace        1 x T eHEP trace = P.average.stat of the selected eHEP epochs (NaN if none)
%     A.traceAll     1 x T MEAN of ALL the kept epochs (the classic HEP, no selection), for comparison
%     A.nTrace       number of epochs averaged in A.trace
%     A.nHEP         number of eHEP epochs (any sign)
%     A.nPos         number of positive eHEP epochs
%     A.nNeg         number of negative eHEP epochs
%     A.latency      mean latency of the eHEP epochs (ms)
%     A.ampAbs       mean of |peak| of the eHEP epochs (size of the responses, sign ignored)
%     A.ampSigned    mean of the SIGNED peaks (sign * |peak|): positive and negative eHEP cancel
%
%   WHICH EPOCHS ENTER A.trace (P.average.signMode)
%     'asis'      all the eHEP epochs as they are: positive and negative eHEP can cancel each other,
%                 so A.trace is small when the two polarities are equally frequent
%     'positive'  only the positive eHEP epochs
%     'negative'  only the negative eHEP epochs
%   (latency and amplitudes always use ALL the eHEP epochs)

nT  = size(Xb, 2);                                  % epoch length (samples)
isH = D.isHEP(:);                                   % eHEP epochs
sg  = D.sign(:);                                    % their sign (NaN when no eHEP)

% ---- epochs of the trace -----------------------------------------------------------------------
switch P.average.signMode
    case 'asis'                                     % every eHEP, unchanged
        Y = Xb(isH, :);
    case 'positive'                                 % positive eHEP only
        Y = Xb(isH & sg > 0, :);
    case 'negative'                                 % negative eHEP only
        Y = Xb(isH & sg < 0, :);
end

% ---- eHEP trace ------------------------------------------------------------------------------
if isempty(Y)
    A.trace = nan(1, nT);                           % no epoch to average
else
    switch P.average.stat
        case 'mean',   A.trace = mean(Y, 1);        % average over the epochs (rows)
        case 'median', A.trace = median(Y, 1);
    end
end

% ---- classic HEP: mean of every kept epoch -------------------------------------------------------
if isempty(Xb)
    A.traceAll = nan(1, nT);
else
    A.traceAll = mean(Xb, 1);
end

% ---- counts and features -------------------------------------------------------------------
A.nTrace = size(Y, 1);
A.nHEP   = sum(isH);
A.nPos   = sum(isH & sg > 0);
A.nNeg   = sum(isH & sg < 0);
if A.nHEP > 0
    A.latency   = mean(D.latency(isH));                     % ms
    A.ampAbs    = mean(D.amplitude(isH));                   % mean |peak|
    A.ampSigned = mean(D.amplitude(isH) .* sg(isH));        % mean signed peak
else
    [A.latency, A.ampAbs, A.ampSigned] = deal(NaN);         % no eHEP: undefined
end
end
