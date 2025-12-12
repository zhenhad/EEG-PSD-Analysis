%% 1. Compute PSD + band power for all 6 sessions
% Paths and session list
dataPath = 'A:\UTA\Fiza Saeed\OneDrive_2025-11-22\EEG data of an AD patient\EEG\clean';  % <-- adjust if needed
cd(dataPath);

sessions = {
    'S1_baseline_clean.set',  'Baseline';
    'S1_postTx1_clean.set',   'PostTx1';
    'S1_postTx2_clean.set',   'PostTx2';
    'S1_noTxMid_clean.set',   'Mid_noTx';
    'S1_postTx4_clean.set',   'PostTx4';
    'S1_postTx5_clean.set',   'PostTx5';
};

% frequency bands (Hz)
bands = struct( ...
    'name',  {'delta','theta','alpha','beta'}, ...
    'range', {[1 4], [4 8], [8 13], [13 30]} );

allBP = struct();   % will hold results for all sessions

%% Loop over sessions
for s = 1:size(sessions,1)

    fprintf('\n=== %s ===\n', sessions{s,2});

    EEG = pop_loadset('filename', sessions{s,1}, 'filepath', dataPath);
    EEG = eeg_checkset(EEG);

    fs   = EEG.srate;
    data = double(EEG.data);   % chans x time
    nCh  = size(data,1);

    % Welch parameters: 2 s window, 50% overlap
    win      = 2*fs;
    noverlap = win/2;
    nfft     = max(1024, 2^nextpow2(win));

    % pwelch expects time x chans, so transpose
    [Pxx, f] = pwelch(data.', win, noverlap, nfft, fs);
    Pxx      = Pxx.';        % back to chans x freqs

    % keep 1–40 Hz
    freqMask = (f >= 1) & (f <= 40);
    fUse     = f(freqMask);
    Puse     = Pxx(:, freqMask);   % chans x freqs

    % total power 1–40 Hz
    totalPow = trapz(fUse, Puse, 2);   % chans x 1

    % store freqs and raw PSD too
    allBP(s).label    = sessions{s,2};
    allBP(s).freqs    = fUse;
    allBP(s).PSD      = Puse;          % absolute PSD (µV^2/Hz)
    allBP(s).chanlocs = EEG.chanlocs;

    % band powers
    for b = 1:numel(bands)
        idx = (fUse >= bands(b).range(1)) & (fUse < bands(b).range(2));

        bandAbs = trapz(fUse(idx), Puse(:, idx), 2);   % absolute µV^2
        bandRel = bandAbs ./ totalPow;                % relative (fraction of 1–40 Hz)

        allBP(s).(bands(b).name).abs = bandAbs;   % nCh x 1
        allBP(s).(bands(b).name).rel = bandRel;   % nCh x 1
    end
end

% save everything for later plotting/analysis
save('S1_bandpower_all.mat', 'allBP', 'bands');
fprintf('\nSaved S1_bandpower_all.mat\n');



%% 2. Example: how to look at alpha changes over time (e.g., at Pz)
load('S1_bandpower_all.mat');

nSess = numel(allBP);
labels = {allBP.label};

% Find index of Pz
chPz = find(strcmpi({allBP(1).chanlocs.labels}, 'Pz'));

alphaPz_rel = zeros(nSess,1);
for s = 1:nSess
    alphaPz_rel(s) = allBP(s).alpha.rel(chPz);
end

figure;
plot(1:nSess, alphaPz_rel, '-o', 'LineWidth', 2);
set(gca, 'XTick', 1:nSess, 'XTickLabel', labels, 'XTickLabelRotation', 45);
ylabel('Relative alpha power at Pz');
title('Alpha (8–13 Hz) at Pz across sessions');
grid on;


% How to read this in an Alzheimer / PBM context:

% AD typically shows reduced posterior alpha and increased slow power (theta/delta).
% If PBM is helping, you’d hope to see:
% Alpha at Pz / O1 / O2 increase from baseline → post-treatment.
% Theta / delta decrease, especially frontally.
% This time course plot gives you a first check:
% Does alpha at Pz trend upward across PostTx1 / PostTx2 / PostTx4 / PostTx5 vs Baseline / Mid_noTx?


%% 3. Example: topoplot of band power or change vs baseline
%3.1 Topoplot of alpha relative power for one session

% pick a session, e.g. PostTx5
sessName = 'PostTx5';
s = find(strcmp(labels, sessName));

alphaMap = allBP(s).alpha.rel;  % 19 x 1

EEGtmp = [];
EEGtmp.chanlocs = allBP(s).chanlocs;

figure;
topoplot(alphaMap, EEGtmp.chanlocs, 'maplimits','maxmin');
colorbar;
title(sprintf('Relative alpha power (%s)', sessName));

%3.2 Topoplot of change vs baseline

baseIdx = find(strcmp(labels, 'Baseline'));
postIdx = find(strcmp(labels, 'PostTx5'));   % choose PostTx1, 2, 4, 5 as you like

alphaDiff = allBP(postIdx).alpha.rel - allBP(baseIdx).alpha.rel;

EEGtmp = [];
EEGtmp.chanlocs = allBP(1).chanlocs;

figure;
topoplot(alphaDiff, EEGtmp.chanlocs, 'maplimits','maxmin');
colorbar;
title('Δ Relative alpha (PostTx5 - Baseline)');

% Interpretation:
% Positive (red) over parietal/occipital → alpha increased there; in an Alzheimer patient, that may indicate improvement / normalization.
% Negative (blue) over frontal → alpha decreased, sometimes also expected if there was abnormal frontal alpha.
% You can do the same for theta or delta:
% thetaDiff = allBP(postIdx).theta.rel - allBP(baseIdx).theta.rel;
% topoplot(thetaDiff, ...)


% Here, a decrease in frontal theta vs baseline would be a good sign (less slowing).


%%
% 2. Build the 3×2 alpha/theta panel (Baseline vs PostTx5):______________________


dataPath = 'C:\Users\Zhenous\PBM_EEG';   % adjust if needed
cd(dataPath);
load('S1_bandpower_all.mat');           % from previous script

labelsSess = {allBP.label};

% ---- choose sessions ----
baselineName = 'Baseline';
postName     = 'PostTx5';   % you can switch to PostTx4 etc if you want

baseIdx = find(strcmp(labelsSess, baselineName));
postIdx = find(strcmp(labelsSess, postName));

if isempty(baseIdx) || isempty(postIdx)
    error('Baseline or Post session label not found in allBP.');
end

% ---- extract alpha/theta relative power ----
alphaBase = allBP(baseIdx).alpha.rel;   % 19 x 1
alphaPost = allBP(postIdx).alpha.rel;
thetaBase = allBP(baseIdx).theta.rel;
thetaPost = allBP(postIdx).theta.rel;

alphaDiff = alphaPost - alphaBase;
thetaDiff = thetaPost - thetaBase;

chanlocs = allBP(1).chanlocs;   % same montage for all sessions

% ---- consistent color limits for baseline/post maps ----
alphaMin = min([alphaBase; alphaPost]);
alphaMax = max([alphaBase; alphaPost]);
thetaMin = min([thetaBase; thetaPost]);
thetaMax = max([thetaBase; thetaPost]);

% symmetric limits for difference maps
alphaAbsMaxDiff = max(abs(alphaDiff));
thetaAbsMaxDiff = max(abs(thetaDiff));

alphaDiffLim = [-alphaAbsMaxDiff alphaAbsMaxDiff];
thetaDiffLim = [-thetaAbsMaxDiff thetaAbsMaxDiff];

% ---- create dummy EEG struct for topoplot ----
EEGtmp = [];
EEGtmp.chanlocs = chanlocs;

figure('Color','w', 'Position', [100 100 900 1000]);

%% Row 1: Baseline alpha / theta
subplot(3,2,1);
topoplot(alphaBase, EEGtmp.chanlocs, 'maplimits',[alphaMin alphaMax], ...
         'electrodes','on');
title(sprintf('Alpha (8–13 Hz) – %s', baselineName), 'FontWeight','bold');
colorbar;

subplot(3,2,2);
topoplot(thetaBase, EEGtmp.chanlocs, 'maplimits',[thetaMin thetaMax], ...
         'electrodes','on');
title(sprintf('Theta (4–8 Hz) – %s', baselineName), 'FontWeight','bold');
colorbar;

%% Row 2: PostTx5 alpha / theta
subplot(3,2,3);
topoplot(alphaPost, EEGtmp.chanlocs, 'maplimits',[alphaMin alphaMax], ...
         'electrodes','on');
title(sprintf('Alpha – %s', postName), 'FontWeight','bold');
colorbar;

subplot(3,2,4);
topoplot(thetaPost, EEGtmp.chanlocs, 'maplimits',[thetaMin thetaMax], ...
         'electrodes','on');
title(sprintf('Theta – %s', postName), 'FontWeight','bold');
colorbar;

%% Row 3: Difference maps (Post – Baseline)
subplot(3,2,5);
topoplot(alphaDiff, EEGtmp.chanlocs, 'maplimits',alphaDiffLim, ...
         'electrodes','on');
title(sprintf('Δ Alpha ( %s - %s )', postName, baselineName), ...
      'FontWeight','bold');
colorbar;

subplot(3,2,6);
topoplot(thetaDiff, EEGtmp.chanlocs, 'maplimits',thetaDiffLim, ...
         'electrodes','on');
title(sprintf('Δ Theta ( %s - %s )', postName, baselineName), ...
      'FontWeight','bold');
colorbar;

sgtitle('S1 – PBM Effects on Alpha and Theta (Relative Power, 1–40 Hz)', ...
        'FontWeight','bold', 'FontSize', 14);


% 
% 3. How to read this clinically
% Row 1: baseline “disease state”
% Expect reduced posterior alpha and elevated frontal theta in Alzheimer.
% Row 2: after full PBM course (PostTx5)
% Look for increased posterior alpha and decreased frontal theta as signs
% of normalization.
% Row 3 (Δ): the clearest story
% Red in alpha Δ over Pz/O1/O2 → alpha increased there (good sign).
% Blue in theta Δ over F3/Fz/F4 → theta decreased frontally (also good).
% This 3×2 panel is something you can literally drop into a slide or figure:
% it tells the before/after story for alpha and theta in a way reviewers 
% understand immediately.

%% alpha(Pz, O1, O2) and theta (z, F3,F4) time course across 6 sessions:


% 2. Helper: get channel indices for ROIs
chanLabels = {allBP(1).chanlocs.labels};

idxPz = find(strcmpi(chanLabels, 'Pz'));
idxO1 = find(strcmpi(chanLabels, 'O1'));
idxO2 = find(strcmpi(chanLabels, 'O2'));

idxF3 = find(strcmpi(chanLabels, 'F3'));
idxFz = find(strcmpi(chanLabels, 'Fz'));
idxF4 = find(strcmpi(chanLabels, 'F4'));

[idxPz, idxO1, idxO2; idxF3, idxFz, idxF4]


% 3. Extract alpha (Pz/O1/O2) and theta (F3/Fz/F4) across sessions
nSess = numel(allBP);

alpha_postROI = zeros(nSess,1);   % posterior (Pz/O1/O2)
theta_frontROI = zeros(nSess,1);  % frontal (F3/Fz/F4);

for s = 1:nSess
    alpha_rel = allBP(s).alpha.rel;   % nCh x 1
    theta_rel = allBP(s).theta.rel;
    
    % average across channels in each ROI
    alpha_postROI(s) = mean(alpha_rel([idxPz, idxO1, idxO2]));
    theta_frontROI(s) = mean(theta_rel([idxF3, idxFz, idxF4]));
end

% 4. Plot the figure: two panels (alpha + theta time course)
figure('Color','w', 'Position', [100 100 900 400]);

% --- Panel A: Posterior alpha over time ---
subplot(1,2,1);
plot(1:nSess, alpha_postROI, '-o', 'LineWidth', 2, 'MarkerSize', 8);
xlim([1 nSess]);
set(gca, 'XTick', 1:nSess, 'XTickLabel', labelsSess, ...
         'XTickLabelRotation', 45);
ylabel('Relative alpha power (Pz/O1/O2)');
title('Posterior alpha (8–13 Hz)', 'FontWeight','bold');
grid on;

% highlight baseline visually (optional)
hold on;
plot(1, alpha_postROI(1), 's', 'MarkerSize', 10, 'LineWidth', 2); % baseline marker
hold off;

% --- Panel B: Frontal theta over time ---
subplot(1,2,2);
plot(1:nSess, theta_frontROI, '-o', 'LineWidth', 2, 'MarkerSize', 8);
xlim([1 nSess]);
set(gca, 'XTick', 1:nSess, 'XTickLabel', labelsSess, ...
         'XTickLabelRotation', 45);
ylabel('Relative theta power (F3/Fz/F4)');
title('Frontal theta (4–8 Hz)', 'FontWeight','bold');
grid on;

% baseline marker
hold on;
plot(1, theta_frontROI(1), 's', 'MarkerSize', 10, 'LineWidth', 2);
hold off;

sgtitle('S1 – PBM effects across sessions (relative band power)', ...
        'FontWeight','bold', 'FontSize', 13);


%% plotting pre post process psd of first and last session:

% ======================= SETTINGS ============================
dataPath_raw   = 'A:\UTA\Fiza Saeed\OneDrive_2025-11-22\EEG data of an AD patient\EEG';
dataPath_clean = 'A:\UTA\Fiza Saeed\OneDrive_2025-11-22\EEG data of an AD patient\EEG\clean';
rawBaseFile = 'S1_20250409_162506_EEG.edf';   % <-- baseline EDF
rawLastFile = 'S1_20250909_161426_EEG.edf';   % <-- PostTx5 EDF
load(fullfile(dataPath_clean,'S1_bandpower_all.mat'), 'allBP');  % loads clean PSDs
% ================== HELPER: Compute PSD =======================
computePSD = @(EEG) pwelch( ...
    double(EEG.data).', ...            % time × channels
    2*EEG.srate, ...                   % window (2 seconds)
    (2*EEG.srate)/2, ...               % 50% overlap
    max(1024,2^nextpow2(2*EEG.srate)), ...
    EEG.srate );
%% ======================= LOAD RAW DATA =========================
EEG_raw_base = pop_biosig(fullfile(dataPath_raw, rawBaseFile));
EEG_raw_last = pop_biosig(fullfile(dataPath_raw, rawLastFile));

[Pbase_raw, fRaw] = computePSD(EEG_raw_base);
[Plast_raw, fRaw2] = computePSD(EEG_raw_last);

Pbase_raw = Pbase_raw.';    % chans × freqs
Plast_raw = Plast_raw.';
%% ======================= LOAD CLEAN DATA =======================
baseClean = allBP(1);          % Baseline clean
lastClean = allBP(end);        % PostTx5 clean
fClean = baseClean.freqs;              % full freq vector
PSD_base_clean = baseClean.PSD;        % chans × freqs
PSD_last_clean = lastClean.PSD;
chanLabels = {baseClean.chanlocs.labels};
nCh = length(chanLabels);

%% =========== UNIQUE COLORS FOR EACH CHANNEL (HSV) =============
colors = hsv(nCh);   % built-in, distinct colors, no toolbox needed
%% ========================== PLOT ===============================
figure('Position',[200 100 1400 800]);
% ---------- 1) Baseline RAW ----------
subplot(2,2,1); hold on;
for ch = 1:nCh
    plot(fRaw, 10*log10(Pbase_raw(ch,:)), 'Color', colors(ch,:));
end
title('Baseline – RAW (EDF)');
xlabel('Freq (Hz)'); ylabel('PSD (dB)');
xlim([0 130]); grid on;
% ---------- 2) PostTx5 RAW ----------
subplot(2,2,2); hold on;
for ch = 1:nCh
    plot(fRaw, 10*log10(Plast_raw(ch,:)), 'Color', colors(ch,:));
end
title('PostTx5 – RAW (EDF)');
xlabel('Freq (Hz)'); ylabel('PSD (dB)');
xlim([0 130]); grid on;
% ---------- 3) Baseline CLEAN ----------
subplot(2,2,3); hold on;
for ch = 1:nCh
    plot(fClean, 10*log10(PSD_base_clean(ch,:)), 'Color', colors(ch,:));
end
title('Baseline – CLEAN');
xlabel('Freq (Hz)'); ylabel('PSD (dB)');
xlim([0 50]); grid on;

% ---------- 4) PostTx5 CLEAN ----------
ax4 = subplot(2,2,4); hold on;
for ch = 1:nCh
    plot(fClean, 10*log10(PSD_last_clean(ch,:)), 'Color', colors(ch,:));
end
title('PostTx5 – CLEAN');
xlabel('Freq (Hz)'); ylabel('PSD (dB)');
xlim([0 50]); grid on;
% ---------- Legend (only once, using bottom-right subplot) ----------
legend(ax4, chanLabels, 'Location','eastoutside');
sgtitle('Baseline vs PostTx5 – PSD (RAW vs CLEAN)', 'FontSize', 18);
plotting pre post process psd of first and last session:

%% ======================= SETTINGS ============================
dataPath_raw   = 'A:\UTA\Fiza Saeed\OneDrive_2025-11-22\EEG data of an AD patient\EEG';
dataPath_clean = 'A:\UTA\Fiza Saeed\OneDrive_2025-11-22\EEG data of an AD patient\EEG\clean';
rawBaseFile = 'S1_20250409_162506_EEG.edf';   % <-- baseline EDF
rawLastFile = 'S1_20250909_161426_EEG.edf';   % <-- PostTx5 EDF
load(fullfile(dataPath_clean,'S1_bandpower_all.mat'), 'allBP');  % loads clean PSDs
%% ================== HELPER: Compute PSD =======================
computePSD = @(EEG) pwelch( ...
    double(EEG.data).', ...            % time × channels
    2*EEG.srate, ...                   % window (2 seconds)
    (2*EEG.srate)/2, ...               % 50% overlap
    max(1024,2^nextpow2(2*EEG.srate)), ...
    EEG.srate );
%% ======================= LOAD RAW DATA =========================
EEG_raw_base = pop_biosig(fullfile(dataPath_raw, rawBaseFile));
EEG_raw_last = pop_biosig(fullfile(dataPath_raw, rawLastFile));

[Pbase_raw, fRaw] = computePSD(EEG_raw_base);
[Plast_raw, fRaw2] = computePSD(EEG_raw_last);

Pbase_raw = Pbase_raw.';    % chans × freqs
Plast_raw = Plast_raw.';
%% ======================= LOAD CLEAN DATA =======================
baseClean = allBP(1);          % Baseline clean
lastClean = allBP(end);        % PostTx5 clean
fClean = baseClean.freqs;              % full freq vector
PSD_base_clean = baseClean.PSD;        % chans × freqs
PSD_last_clean = lastClean.PSD;
chanLabels = {baseClean.chanlocs.labels};
nCh = length(chanLabels);

%% =========== UNIQUE COLORS FOR EACH CHANNEL (HSV) =============
colors = hsv(nCh);   % built-in, distinct colors, no toolbox needed
%% ========================== PLOT ===============================
figure('Position',[200 100 1400 800]);
% ---------- 1) Baseline RAW ----------
subplot(2,2,1); hold on;
for ch = 1:nCh
    plot(fRaw, 10*log10(Pbase_raw(ch,:)), 'Color', colors(ch,:));
end
title('Baseline – RAW (EDF)');
xlabel('Freq (Hz)'); ylabel('PSD (dB)');
xlim([0 130]); grid on;
% ---------- 2) PostTx5 RAW ----------
subplot(2,2,2); hold on;
for ch = 1:nCh
    plot(fRaw, 10*log10(Plast_raw(ch,:)), 'Color', colors(ch,:));
end
title('PostTx5 – RAW (EDF)');
xlabel('Freq (Hz)'); ylabel('PSD (dB)');
xlim([0 130]); grid on;
% ---------- 3) Baseline CLEAN ----------
subplot(2,2,3); hold on;
for ch = 1:nCh
    plot(fClean, 10*log10(PSD_base_clean(ch,:)), 'Color', colors(ch,:));
end
title('Baseline – CLEAN');
xlabel('Freq (Hz)'); ylabel('PSD (dB)');
xlim([0 50]); grid on;

% ---------- 4) PostTx5 CLEAN ----------
ax4 = subplot(2,2,4); hold on;
for ch = 1:nCh
    plot(fClean, 10*log10(PSD_last_clean(ch,:)), 'Color', colors(ch,:));
end
title('PostTx5 – CLEAN');
xlabel('Freq (Hz)'); ylabel('PSD (dB)');
xlim([0 50]); grid on;
% ---------- Legend (only once, using bottom-right subplot) ----------
legend(ax4, chanLabels, 'Location','eastoutside');
sgtitle('Baseline vs PostTx5 – PSD (RAW vs CLEAN)', 'FontSize', 18);
