%% ============================================================
% Report _ Research course _ Dr. Liu _ Done by Zhenous Hadi Jafari _Fall 2025

%  Longitudinal EEG preprocessing for S1 (PBM/Alzheimer case)
% (preprocess_S1_allSessions.m)


%  Pipeline:
%   - load EDF with pop_fileio
%   - fix T3/T4/T5/T6 labels -> T7/T8/P7/P8
%   - add 10–20 channel locations
%   - filtering (0.5–40 Hz bandpass + 60 Hz notch)
%   - average reference
%   - bad channel removal (by name, per-session)
%   - ICA (extended Infomax)
%   - ICLabel → remove muscle/eye ICs (automatic, threshold-based)
%   - interpolate removed channels back using pre-bad template
%   - save *_clean.set
%% ============================================================

close all; clc;

%% 1. Paths and file lists
dataPath = 'A:\UTA\Fiza Saeed\OneDrive_2025-11-22\EEG data of an AD patient\EEG';
cd(dataPath);

% EDF files in temporal order (baseline → last treatment)
edfFiles = { ...
    'S1_20250409_162506_EEG.edf', ...  % baseline
    'S1_20250516_162423_EEG.edf', ...  % post Tx1
    'S1_20250611_154832_EEG.edf', ...  % post Tx2
    'S1_20250711_162531_EEG.edf', ...  % post Tx3
    'S1_20250827_162848_EEG.edf', ...  % post Tx4
    'S1_20250909_161426_EEG.edf'};     % post Tx5

condNames = { ...
    'baseline', ...
    'postTx1', ...
    'postTx2', ...
    'postTx3', ...
    'postTx4', ...
    'postTx5'};

% channel-location file
locfile = 'C:\Program Files\MATLAB\R2024b\toolbox\eeglab\sample_locs\Standard-10-20-Cap25.ced';

% making sure EEGLAB is on the path and open
if isempty(which('eeglab'))
    error('EEGLAB is not on the MATLAB path. Add it before running this script.');
end
eeglab;  % initializes EEGLAB

%% 2. Per-session bad channel list (by label)
%    I Filled this AFTER I visually inspect each session.
badChanLabelsPerSession = { ...
    {'F4','C4'}, ...  % baseline
    {'C4','T7'}, ...           % postTx1
    {'C3','F3','F4','Cz'}, ... % postTx2
    {'T8','Fp2','F4','F8'}, ...% postTx3
    {'T8','Fp2','Fp1','F4','F8'}, ...% postTx4
    {} };                      % postTx5 = No bad channel inspected

%% 3. Loop over all sessions
for iFile = 1:numel(edfFiles)

    fprintf('Processing %s (%s)\n', edfFiles{iFile}, condNames{iFile});

    %% 3.1 Load EDF
    EEG = pop_fileio(edfFiles{iFile});
    EEG.setname = sprintf('S1_%s_raw', condNames{iFile});
    EEG = eeg_checkset(EEG);

    % I kept a copy before any modifications
    EEG_orig   = EEG;   % original, as loaded
    EEG_preBad = [];    % will fill later (after filtering, reref, etc.)

    %% 3.2 Fix old labels (T3/T4/T5/T6 -> T7/T8/P7/P8)
    for k = 1:EEG.nbchan
        lab = EEG.chanlocs(k).labels;
        switch lab
            case 'T3'
                EEG.chanlocs(k).labels = 'T7';
            case 'T4'
                EEG.chanlocs(k).labels = 'T8';
            case 'T5'
                EEG.chanlocs(k).labels = 'P7';
            case 'T6'
                EEG.chanlocs(k).labels = 'P8';
        end
    end

    %% 3.3 Add channel locations
    EEG = pop_chanedit(EEG, 'lookup', locfile);
    EEG = eeg_checkset(EEG);

    %% 3.4 Filtering: 0.5–40 Hz + 60 Hz notch
    EEG = pop_eegfiltnew(EEG, 0.5, []);
    EEG = eeg_checkset(EEG);

    EEG = pop_eegfiltnew(EEG, [], 40);
    EEG = eeg_checkset(EEG);

    EEG = pop_eegfiltnew(EEG, 59, 61, [], 1);  % notch at 60 Hz
    EEG = eeg_checkset(EEG);

    %% 3.5 Average rereference
    EEG = pop_reref(EEG, []);
    EEG = eeg_checkset(EEG);

    %% 3.6 Save a copy just before bad-channel removal (template for interpolation)
    EEG_preBad = EEG;

    %% 3.7 Remove bad channels (by label, session-specific)
    badLabels = badChanLabelsPerSession{iFile};
    if ~isempty(badLabels)
        badIdx = find(ismember({EEG.chanlocs.labels}, badLabels));
        fprintf('Removing bad channels for %s: ', condNames{iFile});
        fprintf('%s ', badLabels{:});
        fprintf('\n');
        EEG = pop_select(EEG, 'nochannel', badIdx);
        EEG = eeg_checkset(EEG);
    else
        fprintf('No bad channels specified for %s.\n', condNames{iFile});
    end

    %% 3.8 Run ICA
    EEG = pop_runica(EEG, 'extended', 1, 'interrupt', 'on');
    EEG = eeg_checkset(EEG);

    %% 3.9 Run ICLabel
    EEG = pop_iclabel(EEG, 'default');
    EEG = eeg_checkset(EEG);

    %% 3.10 Choose muscle ICs to remove automatically
    labelsIC = EEG.etc.ic_classification.ICLabel.classifications;
    brainProb  = labelsIC(:,1);
    muscleProb = labelsIC(:,2);

    % criteria: high muscle, low brain
    autoBadICs = find(muscleProb > 0.90 & brainProb < 0.20);

    fprintf('Auto muscle ICs for %s: ', condNames{iFile});
    if isempty(autoBadICs)
        fprintf('none\n');
    else
        fprintf('%d ', autoBadICs);
        fprintf('\n');
    end

    % manual ICs removal
    manualExtraICs = [];   % e.g. [4 6] for baseline
    badICs = unique([autoBadICs(:); manualExtraICs(:)]);

    if ~isempty(badICs)
        EEG = pop_subcomp(EEG, badICs, 0);
        EEG = eeg_checkset(EEG);
    end

    %% 3.11 Interpolate removed channels back (use preBad template)
    EEG = pop_interp(EEG, EEG_preBad.chanlocs, 'spherical');
    EEG = eeg_checkset(EEG);

    %% 3.12 Save cleaned dataset
    cleanName = sprintf('S1_%s_clean.set', condNames{iFile});
    EEG.setname  = sprintf('S1_%s_clean', condNames{iFile});
    EEG.filename = cleanName;

    EEG = pop_saveset(EEG, 'filename', cleanName, 'filepath', dataPath);
    fprintf('Saved cleaned dataset: %s\n', cleanName);

end

fprintf('\nAll sessions processed.\n');
