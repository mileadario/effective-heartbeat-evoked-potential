function P = ehep_check_params(P)
%EHEP_CHECK_PARAMS  Step 1.1: fill in the default values of the parameters and check that they make sense.
%
%   P = ehep_check_params(P)
%
%   INPUT
%     P   structure with the parameters chosen by the user (see ehep_example.m). Only P.fs is
%         mandatory: every other field that is missing gets the default value listed below.
%
%   OUTPUT
%     P   the same structure, complete (every field present) and checked.
%
%   PARAMETERS AND DEFAULTS (all times in ms; time 0 = R-peak)
%     P.fs                  sampling frequency of the signal (Hz)                     MANDATORY
%     P.epochWin            [t1 t2] epoch around every R-peak                        [-200 900]
%     P.baselineWin         [t1 t2] baseline window (inside the epoch)               [-150 -50]
%     P.analysisWin         [t1 t2] window where the eHEP peak is searched           [100 450]
%     P.rpeakUnit           unit of the R-peak series: 'samples' | 'seconds'         'samples'
%
%     P.reject.do           true = outlier epochs rejected with erp_reject           true
%     P.reject.G            width of the acceptance strip (IQR multiples)            1.5
%     P.reject.Q            max fraction of samples outside the strip                0.1
%
%     P.detect.smoothMs     moving average applied before the peak search (ms)       100
%     P.detect.thr          [] = threshold unit th = SD of each trial's baseline;    []
%                           a number = the same th for every trial (units of signal)
%     P.detect.meanK        |mean in analysisWin| must be >= meanK * th              3
%     P.detect.peakK        the peak must exceed +/- peakK * th                     5
%
%     P.average.stat        average of the eHEP epochs: 'mean' | 'median'           'mean'
%     P.average.signMode    which eHEP epochs enter the average and how:            'asis'
%                           'asis'     all the eHEP epochs, as they are (positive and negative
%                                      eHEP can cancel each other)
%                           'positive' only the positive eHEP epochs
%                           'negative' only the negative eHEP epochs
%
%     P.surrogate.do        true = surrogate analysis (quasi-random events)          false
%     P.surrogate.nSur      number of surrogate R-peak series                        100
%     P.surrogate.minDistMs minimum distance of a surrogate event from ANY real      100
%                           R-peak (ms)
%     P.surrogate.maxRedraw maximum rounds of new candidates to reach the number     100
%                           of real R-peaks
%     P.surrogate.seed      seed of the random generator (reproducibility)          1
%     P.surrogate.file      .mat file where the surrogate R-peaks are saved          '' (not saved)
%
%     P.output.keepTrials   true = the single epochs are returned in the results     false
%     P.output.file         .mat file where all the results are saved                '' (not saved)

% ---------------------------------------------------------------------------------------------
% 1. the sampling frequency is the only parameter without a default
% ---------------------------------------------------------------------------------------------
assert(isfield(P, 'fs') && isscalar(P.fs) && P.fs > 0, ...
       'P.fs (sampling frequency in Hz) must be given and be a positive number.');

% ---------------------------------------------------------------------------------------------
% 2. defaults: a field is filled only if the user did not give it
% ---------------------------------------------------------------------------------------------
P = set_default(P, 'epochWin',    [-200 900]);      % epoch around the R-peak (ms)
P = set_default(P, 'baselineWin', [-150 -50]);      % baseline window (ms)
P = set_default(P, 'analysisWin', [100 450]);       % window of the eHEP peak (ms)
P = set_default(P, 'rpeakUnit',   'samples');       % unit of the R-peak series

P = set_default(P, 'reject', struct());             % ---- outlier rejection (step 2.2)
P.reject = set_default(P.reject, 'do', true);
P.reject = set_default(P.reject, 'G',  1.5);
P.reject = set_default(P.reject, 'Q',  0.1);

P = set_default(P, 'detect', struct());             % ---- eHEP detection (step 2.3)
P.detect = set_default(P.detect, 'smoothMs', 100);
P.detect = set_default(P.detect, 'thr',      []);
P.detect = set_default(P.detect, 'meanK',    3);
P.detect = set_default(P.detect, 'peakK',    5);

P = set_default(P, 'average', struct());            % ---- average of the eHEP epochs (step 2.4)
P.average = set_default(P.average, 'stat',     'mean');
P.average = set_default(P.average, 'signMode', 'asis');

P = set_default(P, 'surrogate', struct());          % ---- surrogate analysis (steps 3.1-3.2)
P.surrogate = set_default(P.surrogate, 'do',        false);
P.surrogate = set_default(P.surrogate, 'nSur',      100);
P.surrogate = set_default(P.surrogate, 'minDistMs', 100);
P.surrogate = set_default(P.surrogate, 'maxRedraw', 100);
P.surrogate = set_default(P.surrogate, 'seed',      1);
P.surrogate = set_default(P.surrogate, 'file',      '');

P = set_default(P, 'output', struct());             % ---- what is returned / saved
P.output = set_default(P.output, 'keepTrials', false);
P.output = set_default(P.output, 'file',       '');

% ---------------------------------------------------------------------------------------------
% 3. checks: windows ordered and inside the epoch, choices among the allowed values
% ---------------------------------------------------------------------------------------------
assert(numel(P.epochWin) == 2 && P.epochWin(1) < P.epochWin(2), 'P.epochWin must be [t1 t2] with t1 < t2.');
assert(P.epochWin(1) <= 0 && P.epochWin(2) >= 0, 'P.epochWin must contain the R-peak (time 0).');
check_inside(P.baselineWin, P.epochWin, 'P.baselineWin');
check_inside(P.analysisWin, P.epochWin, 'P.analysisWin');

% the baseline must contain at least 2 samples (its SD is the unit of the thresholds)
assert(diff(P.baselineWin) >= 2 * 1000 / P.fs, 'P.baselineWin is shorter than 2 samples.');

assert(any(strcmp(P.rpeakUnit, {'samples', 'seconds'})), 'P.rpeakUnit must be ''samples'' or ''seconds''.');
assert(P.detect.meanK >= 0 && P.detect.peakK >= 0, 'P.detect.meanK and P.detect.peakK must be >= 0.');
assert(any(strcmp(P.average.stat, {'mean', 'median'})), 'P.average.stat must be ''mean'' or ''median''.');
assert(any(strcmp(P.average.signMode, {'asis', 'positive', 'negative'})), ...
       'P.average.signMode must be ''asis'', ''positive'' or ''negative''.');
assert(P.surrogate.nSur >= 1 && P.surrogate.nSur == round(P.surrogate.nSur), ...
       'P.surrogate.nSur must be a positive integer.');
assert(P.surrogate.minDistMs >= 0, 'P.surrogate.minDistMs must be >= 0.');
assert(P.surrogate.maxRedraw >= 1 && P.surrogate.maxRedraw == round(P.surrogate.maxRedraw), ...
       'P.surrogate.maxRedraw must be a positive integer.');
end


% =============================================================================================
function S = set_default(S, name, value)
% gives S.(name) = value only if the field does not exist yet (the user's value wins)
if ~isfield(S, name)
    S.(name) = value;
end
end

function check_inside(win, epochWin, name)
% the window win = [t1 t2] must be ordered and lie inside the epoch
assert(numel(win) == 2 && win(1) < win(2), '%s must be [t1 t2] with t1 < t2.', name);
assert(win(1) >= epochWin(1) && win(2) <= epochWin(2), '%s must be inside P.epochWin.', name);
end
