function step6_raster_psth(dataDir, pcaFolder)
% Step 6: Align finalized single-unit spike trains to tone onset and generate
% frequency-ordered raster plots and PSTHs for every putative single-unit.
%
% Usage:
%   step6_raster_psth(dataDir, pcaFolder)

if nargin < 1 || isempty(dataDir)
    dataDir = uigetdir(pwd, 'Select dataset folder (e.g. Data_Set_5)');
    if isequal(dataDir, 0), return; end
end
if nargin < 2 || isempty(pcaFolder)
    pcaFolder = uigetdir(dataDir, 'Select local_PCA_* results folder');
    if isequal(pcaFolder, 0), return; end
end

%% 1. Load stimulus definitions & trial order from stimuli.m
addpath(dataDir);
clear stimuli
S = stimuli();

% stimulus_ch1 columns:
% 1:stim_num, 2:spkr, 3:attn(dB), 4:rep, 5:len(ms), 6:event, 7:delay(ms),
% 8:tone_Hz, 9:rise_fall_ms, 10:duration_ms
stimDef = S.stimulus_ch1;
trials = unique(S.data(:, 1:2), 'rows', 'stable');  % [stim_num, stim_rep] in presentation order
nTrials = size(trials, 1);

%% 2. Load Open Ephys TTL events and match tone onsets
evFiles = dir(fullfile(dataDir, '*.events'));
assert(~isempty(evFiles), 'No .events file found in %s', dataDir);
[~, evTs, evInfo] = load_open_ephys_data(fullfile(dataDir, evFiles(1).name));
evTs = evTs(:);

if isfield(evInfo, 'eventId') && any(evInfo.eventId == 1) && any(evInfo.eventId == 0)
    onset_s = evTs(evInfo.eventId(:) == 1);
    offset_s = evTs(evInfo.eventId(:) == 0);
else
    onset_s = evTs(1:2:end);
    offset_s = evTs(2:2:end);
end

assert(numel(onset_s) == nTrials, ...
    'Mismatch: %d TTL onsets vs %d trials in stimuli.m.', numel(onset_s), nTrials);

stimNum = trials(:, 1);
stimRep = trials(:, 2);
[ok, loc] = ismember(stimNum, stimDef(:, 1));
assert(all(ok), 'Some stim_num in S.data not found in S.stimulus_ch1.');

freq_Hz = stimDef(loc, 8);
attn_dB = stimDef(loc, 3);
level_dB_SPL = S.ampl_dBSPL_at_1000Hz_0dB_att - attn_dB;
dur_ms = stimDef(loc, 10);

trialTable = table((1:nTrials)', stimNum, stimRep, freq_Hz, attn_dB, level_dB_SPL, ...
    dur_ms, onset_s, offset_s, ...
    'VariableNames', {'Trial', 'StimNum', 'Rep', 'Freq_Hz', 'Attn_dB', ...
    'Level_dB_SPL', 'Duration_ms', 'Onset_s', 'Offset_s'});

% Sort order for raster plot: ascending frequency, then rep
[sortedTrials, sortIdx] = sortrows(trialTable, {'Freq_Hz', 'Rep'});
uniqueFreqs = unique(sortedTrials.Freq_Hz);

%% 3. Load finalized single-units from Step 4
unitFile = fullfile(pcaFolder, 'unit_review', 'events_with_units.csv');
assert(isfile(unitFile), 'Missing %s. Run Step 4 count mode first.', unitFile);
E = readtable(unitFile);
E = E(isfinite(E.unitID), :);
units = sort(unique(E.unitID));

%% 4. Window & PSTH parameters
pre_s = S.pre_stimulus_record_time / 1000;                  % e.g. 0.200 s
toneDur_s = median(dur_ms) / 1000;                          % e.g. 0.200 s
post_s = toneDur_s + S.post_stimulus_record_time / 1000;    % e.g. 0.500 s
bin_s = 0.010;                                              % 10 ms PSTH bins
edges_s = -pre_s : bin_s : post_s;
edges_ms = edges_s * 1000;
binCenters_ms = edges_ms(1:end-1) + 0.5 * bin_s * 1000;

outDir = fullfile(pcaFolder, 'step6_stimulus_alignment');
if ~isfolder(outDir), mkdir(outDir); end

%% 5. Align spikes, build rasters & PSTHs for each unit
unitData = struct([]);
summaryRows = zeros(numel(units), 6);

for u = 1:numel(units)
    uid = units(u);
    spk_s = sort(E.timestamp_s(E.unitID == uid));

    % Collect relative spike times (s) for each trial in presentation order
    relSpikesByTrial = cell(nTrials, 1);
    for t = 1:nTrials
        t0 = trialTable.Onset_s(t);
        inWin = spk_s >= (t0 - pre_s) & spk_s <= (t0 + post_s);
        relSpikesByTrial{t} = spk_s(inWin) - t0;
    end

    allRel_s = vertcat(relSpikesByTrial{:});
    counts = histcounts(allRel_s, edges_s);
    psth_Hz = counts / (nTrials * bin_s);

    baseIdx = binCenters_ms < 0;
    evokedIdx = binCenters_ms >= 0 & binCenters_ms < toneDur_s * 1000;
    baseRate_Hz = mean(psth_Hz(baseIdx));
    evokedRate_Hz = mean(psth_Hz(evokedIdx));
    [peakRate_Hz, pkIdx] = max(psth_Hz(evokedIdx));
    evokedCenters = binCenters_ms(evokedIdx);
    peakLatency_ms = evokedCenters(pkIdx);

    unitData(u).unitID = uid;
    unitData(u).totalSpikes = numel(spk_s);
    unitData(u).relSpikesByTrial = relSpikesByTrial;
    unitData(u).psth_Hz = psth_Hz;
    unitData(u).baseRate_Hz = baseRate_Hz;
    unitData(u).evokedRate_Hz = evokedRate_Hz;
    unitData(u).peakRate_Hz = peakRate_Hz;
    unitData(u).peakLatency_ms = peakLatency_ms;

    summaryRows(u, :) = [uid, numel(spk_s), baseRate_Hz, evokedRate_Hz, ...
        peakRate_Hz, peakLatency_ms];

    % Plot Raster (top) + PSTH (bottom)
    f = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 760 640]);
    tl = tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

    % Top: Frequency-ordered raster
    ax1 = nexttile(tl, 1); hold(ax1, 'on');
    patch(ax1, [0 toneDur_s*1000 toneDur_s*1000 0], [0.5 0.5 nTrials+0.5 nTrials+0.5], ...
        [0.92 0.95 1.0], 'EdgeColor', 'none', 'HandleVisibility', 'off');

    rx = []; ry = [];
    for row = 1:nTrials
        tIdx = sortIdx(row);
        st_ms = relSpikesByTrial{tIdx} * 1000;
        if ~isempty(st_ms)
            rx = [rx; st_ms(:)]; %#ok<AGROW>
            ry = [ry; repmat(row, numel(st_ms), 1)]; %#ok<AGROW>
        end
    end
    if ~isempty(rx)
        plot(ax1, rx, ry, 'k.', 'MarkerSize', 4);
    end
    xline(ax1, 0, 'r--', 'LineWidth', 1);
    xline(ax1, toneDur_s * 1000, 'r--', 'LineWidth', 1);
    xlim(ax1, [-pre_s*1000, post_s*1000]);
    ylim(ax1, [0.5, nTrials + 0.5]);

    % Label y-axis at every 5th frequency to keep ticks readable
    freqTicks = zeros(numel(uniqueFreqs), 1);
    for fi = 1:numel(uniqueFreqs)
        freqTicks(fi) = mean(find(sortedTrials.Freq_Hz == uniqueFreqs(fi)));
    end
    showTick = 1:4:numel(uniqueFreqs);
    yticks(ax1, freqTicks(showTick));
    yticklabels(ax1, arrayfun(@(x) sprintf('%.2f kHz', x/1000), uniqueFreqs(showTick), 'UniformOutput', false));
    ylabel(ax1, 'Tone Frequency');
    title(ax1, sprintf('Unit %d | Total spikes = %d | Baseline = %.1f Hz | Evoked = %.1f Hz', ...
        uid, numel(spk_s), baseRate_Hz, evokedRate_Hz));

    % Bottom: PSTH
    ax2 = nexttile(tl, 2); hold(ax2, 'on');
    yl_max = max([psth_Hz, 1]) * 1.15;
    patch(ax2, [0 toneDur_s*1000 toneDur_s*1000 0], [0 0 yl_max yl_max], ...
        [0.92 0.95 1.0], 'EdgeColor', 'none', 'HandleVisibility', 'off');
    bar(ax2, binCenters_ms, psth_Hz, 1.0, 'FaceColor', [0.2 0.45 0.75], 'EdgeColor', 'none');
    yline(ax2, baseRate_Hz, 'k:', 'LineWidth', 1.2, 'DisplayName', 'Baseline');
    xline(ax2, 0, 'r--', 'LineWidth', 1);
    xline(ax2, toneDur_s * 1000, 'r--', 'LineWidth', 1);
    xlim(ax2, [-pre_s*1000, post_s*1000]);
    ylim(ax2, [0, yl_max]);
    xlabel(ax2, 'Time from tone onset (ms)');
    ylabel(ax2, 'Firing rate (Hz)');
    title(ax2, sprintf('PSTH (%.0f ms bins)', bin_s * 1000));

    linkaxes([ax1, ax2], 'x');
    exportgraphics(f, fullfile(outDir, sprintf('unit_%03d_raster_psth.png', uid)), 'Resolution', 150);
    close(f);
end

summaryTable = array2table(summaryRows, 'VariableNames', ...
    {'UnitID', 'TotalSpikes', 'Baseline_Hz', 'Evoked_Hz', 'PeakEvoked_Hz', 'PeakLatency_ms'});
writetable(summaryTable, fullfile(outDir, 'unit_firing_summary.csv'));

save(fullfile(outDir, 'aligned_units.mat'), ...
    'trialTable', 'sortedTrials', 'sortIdx', 'uniqueFreqs', ...
    'unitData', 'units', 'pre_s', 'post_s', 'toneDur_s', 'bin_s', 'binCenters_ms', '-v7.3');

fprintf('Step 6 complete: %d units saved to %s\n', numel(units), outDir);
end
