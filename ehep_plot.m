function fig = ehep_plot(res, F)
%EHEP_PLOT  Quick-look figure of the results of ehep_run.
%
%   fig = ehep_plot(res)
%   fig = ehep_plot(res, F)
%
%   INPUT
%     res   output of ehep_run
%     F     (optional) figure settings; missing fields take these defaults:
%           F.width_cm = 18, F.height_cm = 6      fixed size of the figure (cm)
%           F.font = 'Avenir'                     font
%           F.titleSize = 12, F.labelSize = 10, F.otherSize = 8
%           F.color = [0 0.447 0.741]             colour of the real eHEP
%           F.bandPct = [2.5 97.5]                percentiles of the surrogate band
%           F.yLabel = 'Amplitude'                y-axis label (units of the signal)
%
%   PANELS
%     1. eHEP trace at the real R-peaks (colour), classic HEP = mean of all kept epochs (black dashed),
%        and, if surrogates were run: band F.bandPct of the surrogate eHEP traces (grey) + their median
%     2. single eHEP epochs (only if P.output.keepTrials = true): positive eHEP in colour, negative in
%        grey; the analysis window is marked by dashed lines in panels 1 and 2
%     3. eHEP rate: histogram of the surrogate rates and the real rate (only if surrogates were run)
%   No smoothing is applied: what is shown is exactly what ehep_run computed.

if nargin < 2, F = struct(); end
F = def(F, 'width_cm', 30);   F = def(F, 'height_cm', 15);
F = def(F, 'font', 'Avenir'); F = def(F, 'titleSize', 12);  F = def(F, 'labelSize', 10);  F = def(F, 'otherSize', 8);
F = def(F, 'color', [0 0.447 0.741]);  F = def(F, 'bandPct', [2.5 97.5]);  F = def(F, 'yLabel', 'Amplitude');

R    = res.real;                                    % results at the real R-peaks
P    = res.P;                                       % parameters
tm   = R.tm;                                        % time axis (ms)
hasS = isfield(res, 'surrogate');                   % surrogates run?
hasT = isfield(R, 'trials');                        % single epochs kept?
nPan = 1 + hasT + hasS;                             % number of panels

fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [3 10 F.width_cm F.height_cm]);
tl  = tiledlayout(fig, 1, nPan, 'TileSpacing', 'compact', 'Padding', 'compact');

% ---- panel 1: eHEP trace (+ surrogates) ---------------------------------------------------------
ax = nexttile(tl);  hold(ax, 'on');
shade(ax, P.analysisWin);                           % limits of the analysis window
h = gobjects(0);  lab = {};
if hasS
    band = pct(res.surrogate.trace, F.bandPct);     % 2 x T percentiles of the surrogate traces
    ok   = all(isfinite(band), 1);                  % time points where the band exists
    h(end + 1) = fill(ax, [tm(ok) fliplr(tm(ok))], [band(1, ok) fliplr(band(2, ok))], [0.8 0.8 0.8], ...
                      'EdgeColor', 'none');
    lab{end + 1} = sprintf('surrogates %g-%g%%', F.bandPct);
    h(end + 1) = plot(ax, tm, median(res.surrogate.trace, 1, 'omitnan'), '-', 'Color', [0.4 0.4 0.4], 'LineWidth', 1);
    lab{end + 1} = 'surrogate median';
end
h(end + 1) = plot(ax, tm, R.traceAll, '--', 'Color', [0 0 0], 'LineWidth', 0.8);   lab{end + 1} = 'all epochs (HEP)';
h(end + 1) = plot(ax, tm, R.trace, '-', 'Color', F.color, 'LineWidth', 1.6);       lab{end + 1} = 'eHEP';
xline(ax, 0, ':', 'Color', [0.5 0.5 0.5]);          % R-peak
yline(ax, 0, ':', 'Color', [0.5 0.5 0.5]);          % 0-line
style(ax, F, sprintf('eHEP (%s, %s; n = %d)', P.average.stat, P.average.signMode, R.nTrace), F.yLabel);
legend(ax, h, lab, 'Box', 'off', 'FontSize', F.otherSize, 'FontName', F.font, 'Location', 'best');

% ---- panel 2: single eHEP epochs ----------------------------------------------------------------
if hasT
    ax = nexttile(tl);  hold(ax, 'on');
    shade(ax, P.analysisWin);
    kp  = R.keep;                                   % kept epochs (rows of R.trials)
    isH = R.isHEP(kp);  sg = R.sign(kp);            % detection of the kept epochs
    plot(ax, tm, R.trials, '-', 'Color', [0.55 0.55 0.55 0.4], 'LineWidth', 0.3)
    xline(ax, 0, ':', 'Color', [0.5 0.5 0.5]);
    style(ax, F, sprintf('single eHEP: %d +, %d - (of %d kept)', R.nPos, R.nNeg, R.nKept), '');
end

% ---- panel 3: eHEP rate, real vs surrogates -------------------------------------------------------
if hasS
    ax = nexttile(tl);  hold(ax, 'on');
    histogram(ax, res.surrogate.rate, 'FaceColor', [0.7 0.7 0.7], 'EdgeColor', 'w');
    xline(ax, R.rate, '-', 'Color', F.color, 'LineWidth', 2);
    set(ax, 'FontSize', F.otherSize, 'FontName', F.font, 'Box', 'off', 'TickDir', 'out');
    xlabel(ax, 'eHEP rate (% of kept epochs)', 'FontSize', F.labelSize, 'FontName', F.font);
    ylabel(ax, 'surrogates', 'FontSize', F.labelSize, 'FontName', F.font);
    title(ax, sprintf('rate %.1f%%, p = %.3f', R.rate, res.surrogate.pRate), ...
          'FontSize', F.titleSize, 'FontName', F.font, 'FontWeight', 'normal');
end
end


% =============================================================================================
function S = def(S, name, value)
% default value of a figure setting
if ~isfield(S, name), S.(name) = value; end
end

function shade(ax, win)
% dashed vertical lines at the limits of the analysis window (two calls: works from MATLAB R2018b)
xline(ax, win(1), '--', 'Color', [0.6 0.6 0.6]);
xline(ax, win(2), '--', 'Color', [0.6 0.6 0.6]);
end

function style(ax, F, ttl, yl)
% common style of the trace panels
xlim(ax, [-inf inf]);
set(ax, 'FontSize', F.otherSize, 'FontName', F.font, 'Box', 'off', 'TickDir', 'out', 'Layer', 'top');
xlabel(ax, 'Time from R-peak (ms)', 'FontSize', F.labelSize, 'FontName', F.font);
if ~isempty(yl), ylabel(ax, yl, 'FontSize', F.labelSize, 'FontName', F.font); end
title(ax, ttl, 'FontSize', F.titleSize, 'FontName', F.font, 'FontWeight', 'normal');
end

function Q = pct(Y, p)
% percentiles p (vector, %) of every column of Y, ignoring NaN; no toolbox needed.
% Linear interpolation between order statistics (as prctile of the Statistics Toolbox).
Q = nan(numel(p), size(Y, 2));
for j = 1:size(Y, 2)
    y = sort(Y(~isnan(Y(:, j)), j));                % values of column j, sorted
    n = numel(y);
    if n == 0, continue; end
    if n == 1, Q(:, j) = y; continue; end
    pos = p(:) / 100 * n + 0.5;                     % position of each percentile among the n values
    pos = min(max(pos, 1), n);                      % clipped to [1, n]
    Q(:, j) = interp1((1:n)', y, pos);
end
end
