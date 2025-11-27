function results = hep_main_2x2_analysis(HEP_or_filename, opts)
% HEP_MAIN_2X2_ANALYSIS
% Top-level wrapper for 2 (Group: Control vs Delirium) × 2 (State: OA vs OC)
% HEP analysis with:
%  - Mass-univariate cluster-based permutation tests (channel × time)
%  - OPTIONAL: ROI/time-window summary tests with robust effect sizes
%
%  Francisco J. Parada
%  francisco.parada@udp.cl
%  July-November 2025
%
%

% --- Load HEP if a filename or no input ---
if nargin < 1 || isempty(HEP_or_filename)
    [f,p] = uigetfile('*.mat','Select HEP.mat file');
    if isequal(f,0)
        error('No file selected. Aborting.');
    end
    S = load(fullfile(p,f),'HEP');
    if ~isfield(S,'HEP')
        error('Selected file does not contain a variable named "HEP".');
    end
    HEP = S.HEP;
elseif ischar(HEP_or_filename) || isstring(HEP_or_filename)
    S = load(HEP_or_filename,'HEP');
    if ~isfield(S,'HEP')
        error('File "%s" does not contain a variable named "HEP".', HEP_or_filename);
    end
    HEP = S.HEP;
else
    HEP = HEP_or_filename;
end

% --- Default options ---
if nargin < 2 || isempty(opts)
    opts = struct();
end
if ~isfield(opts,'n_perm'),          opts.n_perm          = 100;         end
if ~isfield(opts,'alpha'),           opts.alpha           = 0.05;         end
if ~isfield(opts,'roi_labels')
    opts.roi_labels = {'Fp1','Fp2','F3','Fz','F4','C3','Cz','C4'};
end
if ~isfield(opts,'time_windows_ms')
    % Example: early and late HEP windows
    opts.time_windows_ms = [200 350; 350 500];
end

% --- Build subject × state × channel × time array ---
disp('Building subject × state × channel × time array...')
[data, meta] = hep_collect_subjects(HEP);
if isfield(opts,'channelArray')
    tmp = data.hep(:,:,opts.channelArray,:);
    data.hep = tmp;
end

% --- Mass-univariate cluster-based permutation tests ---
disp('Performing Mass-univariate cluster-based permutation tests...')
results_mass = hep_mass_univariate_cluster(data, meta, opts);

% --- ROI/time-window ANOVA-like tests with robust effect sizes ---
disp('Computing ROI/time-window ANOVA-like tests with robust effect sizes...')
results_roi  = hep_roi_anova(data, meta, opts);

% --- Pack everything ---
results.mass = results_mass;
results.roi  = results_roi;
results.meta = meta;
results.opts = opts;

% --- Quick console summary ---
nSubj = numel(meta.group);
nCnt  = sum(meta.group == 1);
nDel  = sum(meta.group == 2);
[~,~,nChan,nTime] = size(data.hep);

fprintf('HEP 2×2 analysis complete.\n');
fprintf('  Subjects: %d (Control=%d, Delirium=%d)\n', nSubj, nCnt, nDel);
fprintf('  Channels: %d, Time points: %d\n', nChan, nTime);
fprintf('  Permutations: %d, cluster alpha (uncorr): %.3f\n', ...
    opts.n_perm, opts.alpha);
end
