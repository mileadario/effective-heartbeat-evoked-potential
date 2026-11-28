%% toolkit_eHEP - MAIN SCRIPT: effective heartbeat-evoked potential (eHEP) of one time series
%
% WHAT IT DOES
%   Given ONE time series (e.g. one iEEG / EEG channel) and the R-peaks of the ECG recorded at the
%   same time, it finds the single heartbeats followed by a clear response (effective HEP, eHEP),
%   averages them, and (optionally) repeats everything at surrogate R-peaks not locked to the heart.
%
% HOW TO USE IT
%   A. set the parameters (section A)
%   B. load YOUR signal and YOUR R-peaks (section B; the demo builds synthetic data if dataFile is
%      empty, so the script runs as it is)
%   C. run the script: the results are in the structure 'res' (and in P.output.file if given)
%
% PIPELINE, run by ehep_run (function called in brackets)
%   1. PRELIMINARY
%     1.1  defaults + checks of the parameters               (ehep_check_params)
%     1.2  keep the R-peaks with a complete epoch            (ehep_select_rpeaks)
%   2. eHEP AT THE REAL R-PEAKS
%     2.1  epoching                                          (ehep_epoching)
%     2.2  baseline correction + outlier rejection           (erp_reject, folder 'external')
%     2.3  eHEP detection in every single epoch              (ehep_detect)
%     2.4  eHEP trace = mean / median of the eHEP epochs     (ehep_average)
%   3. SURROGATE ANALYSIS (if asked)
%     3.1  surrogate R-peaks at quasi-random times (saved)   (ehep_surrogate_rpeaks)
%     3.2  1.2 + 2.1-2.4 at every surrogate series           (the same code: steps_2 in ehep_run)
%   ehep_plot draws a quick-look figure.
%
% ---------------------------------------------------------------------------------------------
% REQUIREMENTS  MATLAB R2018b or later; Signal Processing Toolbox (findpeaks)
% ---------------------------------------------------------------------------------------------
% CITE          Citi, Poli & Cinel (2010), J Neural Eng 7:056006 (outlier rejection, erp_reject)
%               *[Your paper: authors, title, journal, year, DOI]*
% ---------------------------------------------------------------------------------------------

clear; clc; close all;

% folder of toolkit_eHEP and of erp_reject (folder 'external')
toolkitFolder = fileparts(mfilename('fullpath'));
addpath(toolkitFolder, fullfile(toolkitFolder, 'external'));

%% ======================= A. PARAMETERS ==============================================
% ---- signal and R-peaks ------------------------------------------------------------------------
P.fs          = 512;               % sampling frequency of the signal (Hz)
P.rpeakUnit   = 'samples';         % unit of your R-peak series: 'samples' (1 = first sample) | 'seconds' (0 = first sample)

% ---- time windows (ms, time 0 = R-peak) --------------------------------------------------------------
P.epochWin    = [-200 900];        % epoch cut around every R-peak
P.baselineWin = [-110 -10];        % baseline: subtracted from every epoch; its SD is the threshold unit
P.analysisWin = [200 600];         % window where the eHEP peak is searched

% ---- step 2.2: outlier rejection (erp_reject) ----------------------------------------------------------
P.reject.do   = true;              % true = reject outlier epochs | false = keep all the epochs
P.reject.G    = 1.5;               % acceptance strip: [Q1 - G*IQR, Q3 + G*IQR] at every time sample
P.reject.Q    = 0.1;               % epoch rejected if outside the strip for more than this fraction of samples

% ---- step 2.3: eHEP detection (amplitude criteria) -----------------------------------------------------
P.detect.smoothMs = 25;            % moving average of the epoch before the peak search (ms)
P.detect.thr      = [];            % [] = threshold unit = SD of each epoch's baseline | number = fixed unit
P.detect.meanK    = 3;             % |mean in analysisWin| >= meanK * unit
P.detect.peakK    = 5;             % peak beyond +/- peakK * unit

% ---- step 2.4: average of the eHEP epochs -------------------------------------------------------------
P.average.stat     = 'mean';       % 'mean' | 'median'
P.average.signMode = 'asis';       % 'asis' (as they are) | 'positive' | 'negative'

% ---- steps 3.1-3.2: surrogate analysis (events at quasi-random times) ---------------------------------
P.surrogate.do        = false;             % true = run the surrogate analysis
P.surrogate.nSur      = 100;               % number of surrogate R-peak series (smallest p = 1/(nSur+1))
P.surrogate.minDistMs = 100;               % surrogate events at least this far from any real R-peak (ms)
P.surrogate.maxRedraw = 100;               % max rounds of new candidates to reach the number of real R-peaks
P.surrogate.seed      = 1;                 % random seed (the same seed = the same surrogates)
P.surrogate.file      = 'ehep_surrogate_rpeaks.mat';   % where the surrogate R-peaks are saved ('' = not saved)

% ---- output -----------------------------------------------------------------------------------------
P.output.keepTrials = true;                % keep the single epochs of the real R-peaks (for the figure)
P.output.file       = 'ehep_results.mat';  % where the results are saved ('' = not saved)

%% ======================= B. DATA ====================================================
% EDIT HERE: put your time series in 'signal' (vector) and your R-peaks in 'rpeaks' (vector, unit
% P.rpeakUnit). Signal and R-peaks must refer to the same time axis (the same first sample).
dataFile = 'dataTest.mat';                     % e.g. 'mydata.mat' containing the variables below ('' = synthetic demo)

if ~isempty(dataFile)
    D = load(dataFile);
    signal = D.signalMat(7,:);     % EDIT: name of the variable with the time series
    rpeaks = D.rpeaks;             % EDIT: name of the variable with the R-peaks
else
    [signal, rpeaks] = demo_data(P.fs);   % synthetic data (see the function at the end)
end

%% ======================= C. ANALYSIS ================================================
res = ehep_run(signal, rpeaks, P);

%% ======================= D. QUICK-LOOK FIGURE ========================================
F = struct('width_cm', 30, 'height_cm', 15, 'font', 'Avenir', 'titleSize', 16, 'labelSize', 12, ...
           'otherSize', 12, 'color', [0 0.447 0.741], 'bandPct', [2.5 97.5], 'yLabel', 'Amplitude (\muV)');
ehep_plot(res, F);


%% ======================= DEMO DATA ==================================================
function [signal, rpeaks] = demo_data(fs)
% Synthetic recording of 300 s, only to show how the toolkit works:
%   - background: smooth noise (first-order autoregressive, AR(1)) + white noise
%   - R-peaks: RR intervals of 850 +/- 50 ms
%   - 30% of the heartbeats are followed by a positive bump (peak at 250 ms, SD 40 ms, 40 uV)
rng(0);                                           % reproducible demo
N  = 300 * fs;                                    % number of samples
bg = filter(1, [1 -0.95], 1.5 * randn(1, N)) + 1.5 * randn(1, N);   % background noise (uV)
rr = round((0.85 + 0.05 * randn(1, 400)) * fs);   % RR intervals (samples)
rpeaks = cumsum([fs, rr]);                        % first R-peak at 1 s
rpeaks = rpeaks(rpeaks <= N)';                    % R-peaks inside the recording
t  = (0:round(0.6 * fs)) / fs * 1000;             % 0-600 ms after the R-peak
bump = 40 * exp(-(t - 250).^2 / (2 * 40^2));      % heartbeat-evoked bump (uV)
signal = bg;
for r = rpeaks(rand(numel(rpeaks), 1) < 0.3)'     % 30% of the heartbeats
    idx = r + (0:numel(t) - 1);
    idx = idx(idx <= N);
    signal(idx) = signal(idx) + bump(1:numel(idx));
end
end
