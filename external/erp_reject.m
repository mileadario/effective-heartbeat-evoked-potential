function [erp_avg, erp_keep, erp_qtl, erp_strip, baseline, erp_bas] = erp_reject(erp, baseline_int, strip_g, out_max)
%ERP_REJECT Rejection of outlier trials from ERP studies
%   erp_avg = erp_reject(erp, baseline, G, D) returns the average
%   Event-Related Potential (ERP) response after removal of outlying
%   trials.
%
%   Outlying trials are determined as follows (Citi et al, 2010):
%   for the set of trials 'erp' (MxN matrix, M trials of N samples each)
%   the first quartile, q1(j), and third quartile, q3(j), at each sample,
%   j, are found. Then an acceptance "strip" is defined as the time-varying
%   interval [q1(j)−G*D(j), q3(j)+G*D(j)] where D(j)=q3(j)−q1(j). Responses
%   falling outside the acceptance strip for more than a fraction Q of the
%   trial length are rejected. If not given, the inputs 'G' and 'Q' default
%   to 1.5 and 0.1, respectively.
%
%   If 'baseline' is not empty, the trials are baseline-corrected before
%   the described procedure is applied. If 'baseline' is a scalar integer,
%   for each trial the value at sample 'baseline' is subtracted from the
%   whole trial; if it is a two-element vector, the average of the samples
%   between baseline(1) and baseline(2) is used instead.
%
%   [erp_avg, erp_keep, erp_qtl, erp_strip, baseline, erp_bas] =
%                                         erp_reject(erp, baseline, G, Q)
%   also returns some additional outputs. 'erp_keep' is a boolean vector
%   whose i-th element is false if the i-th trial is to be considered an
%   outlier according to the procedure above. 'erp_qtl' is a 3xN vector
%   containing q1(j), q2(j), and q3(j) (first quartile, median, and third
%   quartile). 'erp_strip" is a 2xN matrix with q1(j)−G*D(j) and
%   q3(j)+G*D(j). 'baseline' is a vector with the baseline value of each
%   trial. Finally, 'erp_bas' is the input 'erp' matrix after
%   baseline-removal.
%
%   This procedure has been used and described in:
%
%   L. Citi, R. Poli, and C. Cinel, "Documenting, modelling and exploiting
%   P300 amplitude changes due to variable target delays in Donchin's
%   speller," Journal of Neural Engineering, vol. 7, p. 056006, Oct. 2010.
%   
%   Please cite this paper in scientific publications using this software.


% use defaults for missing parameters
if nargin < 3
    strip_g = 1.5;
    if nargin < 4
        out_max = .1;
    end
end

% initializations
ntrials = size(erp, 1);

% if baseline is not an empty vector ...
if ~isempty(baseline_int)
    % evaluate the baseline of each trial as the average of the samples
    % beetween baseline_int(1) and baseline_int(2) if baseline_int=[n1,n2]
    % or as the values at sample baseline_int(1) if baseline_int=[n1]
    baseline = mean(erp(:,baseline_int(1):baseline_int(end)), 2);
    % remove the baseline from all trials
    erp_bas = bsxfun(@minus, erp, baseline);
else
    baseline = zeros(ntrials, 1);
    erp_bas = erp;
end

% sort the erps along the 'trial' dimension
erp_srt = sort(erp_bas, 1);
% find the first quartile, median and third quartile
erp_qtl = interp1q((1:ntrials)', erp_srt, .5 + [.25 .5 .75]' * ntrials);
% find the acceptance strip q1(t)-1.5dq(t) < trial(t) < q3(t)+1.5dq(t)
% where q1(t) it the timecourse of the 1st quartile, q3(t) of the third and
% dq is the interquartile range q3(t)-q1(t)
erp_strip = [strip_g+1 0 -strip_g; -strip_g 0 strip_g+1] * erp_qtl;

% find the timepoints where each sample of each trial is outside the strip
outside = bsxfun(@lt, erp_bas, erp_strip(1,:)) | ...
          bsxfun(@gt, erp_bas, erp_strip(2,:));

% find what trials have samples outside the strip for more than a fraction
% out_max of the trial length
erp_keep = mean(outside, 2) < out_max;

% finally, evaluate the erp average using only the non-rejected trials
erp_avg = mean(erp_bas(erp_keep, :), 1);

end
