function D = ehep_detect(Xb, tm, P)
%EHEP_DETECT  Step 2.3: in every single epoch, decide whether it contains an effective HEP (eHEP).
%
%   D = ehep_detect(Xb, tm, P)
%
%   INPUT
%     Xb   nKept x T kept epochs, baseline-corrected (step 2.2 in ehep_run)
%     tm   1 x T time of every epoch sample (ms), 0 = R-peak
%     P    parameters: P.fs, P.analysisWin, P.baselineWin, P.detect (smoothMs, thr, meanK, peakK)
%
%   OUTPUT  (one value per epoch, column vectors of length nKept)
%     D.flag       why the epoch is / is not an eHEP:
%                  "ok"                    eHEP found
%                  "void"                  |mean| in the window too small, or no extremum
%                  "no-significant-peaks"  no peak large enough
%     D.isHEP      true if flag == "ok"
%     D.latency    time of the eHEP peak (ms)                 NaN if no eHEP
%     D.amplitude  |value of the smoothed epoch at the peak|  NaN if no eHEP  (units of the signal)
%     D.sign       +1 positive peak, -1 negative peak         NaN if no eHEP
%     D.th         threshold unit used for the epoch (SD of its baseline, or P.detect.thr)
%
%   STEPS, for every epoch x:
%     a. th = standard deviation of the UN-smoothed epoch in P.baselineWin (the unit of all the
%        thresholds), or th = P.detect.thr if a fixed number is given
%     b. xs = x smoothed with a centred moving average of P.detect.smoothMs (odd number of samples)
%     c. criteria on xs inside P.analysisWin:
%        1. |mean of xs in the window| < meanK * th                -> "void"
%        2. Mx = largest local maximum, Mn = deepest local minimum of xs in the window;
%           no local extremum at all                               -> "void"
%           (a missing maximum counts as Mx = 0, a missing minimum as Mn = 0)
%        3. only Mx >  peakK * th  -> positive eHEP at Mx
%           only Mn < -peakK * th  -> negative eHEP at Mn
%           both                   -> the one with the same sign as the mean of criterion 1
%           none                   -> "no-significant-peaks"
%
% ---------------------------------------------------------------------------------------------
%   REQUIRES  findpeaks (Signal Processing Toolbox)
% ---------------------------------------------------------------------------------------------
%   CITE      *[Your paper: authors, title, journal, year, DOI]*
% ---------------------------------------------------------------------------------------------
% Copyright (C) 2026 Dario Milea, Vincenzo Catrambone, Gaetano Valenza
% 
% This program is a free software; you can redistribute it and/or modify it under
% the terms of the GNU General Public License as published by the Free Software
% Foundation; either version 3 of the License, or (at your option) any later
% version.
% 
% If you use this program in support of published research, please include a
% citation of the reference above. If you use this code in a software package,
% please explicitly inform the end users of this copyright notice and ask them
% to cite the reference above in their published research.
% ---------------------------------------------------------------------------------------------


nTr = size(Xb, 1);                                  % number of epochs
D = struct('flag',      strings(nTr, 1), ...        % reason of the decision
           'isHEP',     false(nTr, 1), ...          % eHEP yes / no
           'latency',   nan(nTr, 1), ...            % ms
           'amplitude', nan(nTr, 1), ...            % |peak|
           'sign',      nan(nTr, 1), ...            % +1 / -1
           'th',        nan(nTr, 1));               % threshold unit of every epoch
if nTr == 0, return; end                            % no epoch: nothing to detect

dt = 1000 / P.fs;                                                   % one sample (ms)
iw = find(tm >= P.analysisWin(1) & tm <= P.analysisWin(2));         % samples of the analysis window
ib = find(tm >= P.baselineWin(1) & tm <= P.baselineWin(2));         % samples of the baseline window
sm = max(1, round(P.detect.smoothMs / dt));                         % smoothing length (samples)
sm = 2 * floor(sm / 2) + 1;                                         % odd -> centred moving average

for k = 1:nTr
    x = Xb(k, :);                                   % one epoch

    % a. threshold unit
    if isempty(P.detect.thr)
        th = std(x(ib));                            % SD of the un-smoothed baseline of this epoch
    else
        th = P.detect.thr;                          % the same fixed value for every epoch
    end
    D.th(k) = th;

    % b. smoothing (a window of 1 sample = no smoothing)
    xs = movmean(x, sm);

    % c. criteria
    [f, i, s] = criteria(xs, iw, th, P.detect.meanK, P.detect.peakK);

    % store the result of this epoch
    D.flag(k) = f;
    if f == "ok"
        D.isHEP(k)     = true;
        D.latency(k)   = tm(i);                     % time of the peak sample
        D.amplitude(k) = abs(xs(i));                % size of the peak (smoothed epoch)
        D.sign(k)      = s;                         % polarity of the peak
    end
end
end


% =============================================================================================
function [flag, i, s] = criteria(xs, iw, th, meanK, peakK)
% xs: smoothed epoch; iw: samples of the analysis window; th: threshold unit.
% Returns the flag, the sample i of the peak (in the whole epoch) and its sign s.
i = [];  s = [];
tw = xs(iw);                                        % smoothed epoch inside the window

% criterion 1: the window must be, on average, far from zero
if abs(mean(tw)) < meanK * th
    flag = "void";  return
end

% criterion 2: local maxima of tw and local maxima of -tw (= local minima of tw)
[pMx, lMx] = findpeaks(tw);
[pMn, lMn] = findpeaks(-tw);
if isempty(pMx) && isempty(pMn)                     % monotonic trace: no extremum
    flag = "void";  return
end
Mx = 0;  iMx = [];                                  % largest local maximum (0 if none)
if ~isempty(pMx), [Mx, j] = max(pMx);  iMx = lMx(j); end
Mn = 0;  iMn = [];                                  % deepest local minimum (0 if none)
if ~isempty(pMn), [Mn, j] = max(pMn);  Mn = -Mn;  iMn = lMn(j); end

% criterion 3: which extremum is beyond the threshold
up = Mx >  peakK * th;                              % significant positive peak
dn = Mn < -peakK * th;                              % significant negative peak
if up && dn                                         % both: keep the one with the sign of the mean
    up = mean(tw) > 0;
    dn = ~up;
end
if up
    flag = "ok";  i = iw(iMx);  s = 1;
elseif dn
    flag = "ok";  i = iw(iMn);  s = -1;
else
    flag = "no-significant-peaks";
end
end
