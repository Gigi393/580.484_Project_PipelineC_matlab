function step7_frequency_tuning(pcaFolder)
% Step 7: Frequency-response curves, Best Frequency (BF), response threshold
% (via Signal Detection Theory d'), response magnitude, phase-locking
% (synchronization index / vector strength), and population summary plots.
%
% Usage:
%   step7_frequency_tuning(pcaFolder)

if nargin < 1 || isempty(pcaFolder)
    pcaFolder = uigetdir(pwd, 'Select local_PCA_* results folder');
    if isequal(pcaFolder, 0), return; end
end

alignedFile = fullfile(pcaFolder, 'step6_stimulus_alignment', 'aligned_units.mat');
assert(isfile(alignedFile), 'Missing %s. Run step6_raster_psth first.', alignedFile);
D = load(alignedFile);

trialTable = D.trialTable;
unitData = D.unitData;
units = D.units;
uniqueFreqs = sort(D.uniqueFreqs(:));
uniqueLevels = sort(unique(trialTable.Level_dB_SPL));
pre_s = D.pre_s;
toneDur_s = D.toneDur_s;

nUnits = numel(units);
nFreqs = numel(uniqueFreqs);
nLevels = numel(uniqueLevels);

outDir = fullfile(pcaFolder, 'step7_frequency_tuning');
if ~isfolder(outDir), mkdir(outDir); end

% Storage for population summary
propRows = zeros(nUnits, 12);
tuningMatrix = nan(nUnits, nFreqs);
dprimeMatrix = nan(nUnits, nFreqs);

for u = 1:nUnits
    uid = unitData(u).unitID;
    relSpikes = unitData(u).relSpikesByTrial;
    nTrials = numel(relSpikes);

    % Per-trial spontaneous [-pre_s, 0) and evoked [0, toneDur_s) firing rates (Hz)
    spontRates = zeros(nTrials, 1);
    evokedRates = zeros(nTrials, 1);
    evokedSpikesCell = cell(nTrials, 1);
    for t = 1:nTrials
        st = relSpikes{t};
        spontRates(t) = sum(st >= -pre_s & st < 0) / pre_s;
        evMask = st >= 0 & st < toneDur_s;
        evokedRates(t) = sum(evMask) / toneDur_s;
        evokedSpikesCell{t} = st(evMask);
    end

    spontMean = mean(spontRates);
    spontVar = var(spontRates);

    % Frequency-response curve (collapsed across levels if single level, or
    % evaluated at the highest level if multiple levels are present)
    meanEvoked = zeros(nFreqs, 1);
    semEvoked = zeros(nFreqs, 1);
    dprime = zeros(nFreqs, 1);
    vsPerFreq = nan(nFreqs, 1);
    rayleighP = nan(nFreqs, 1);

    for fi = 1:nFreqs
        fHz = uniqueFreqs(fi);
        idx = trialTable.Freq_Hz == fHz;
        r = evokedRates(idx);
        meanEvoked(fi) = mean(r);
        semEvoked(fi) = std(r) / sqrt(numel(r));
        denom = sqrt(0.5 * (var(r) + spontVar));
        if denom > 0
            dprime(fi) = (meanEvoked(fi) - spontMean) / denom;
        else
            dprime(fi) = 0;
        end

        % Vector strength (synchronization index) at frequency fHz
        tSpk = vertcat(evokedSpikesCell{idx});
        if ~isempty(tSpk)
            theta = 2 * pi * fHz * tSpk;
            vsPerFreq(fi) = hypot(sum(cos(theta)), sum(sin(theta))) / numel(tSpk);
            rayleighP(fi) = exp(-numel(tSpk) * vsPerFreq(fi)^2);
        end
    end

    drivenRates = meanEvoked - spontMean;
    tuningMatrix(u, :) = drivenRates(:)';
    dprimeMatrix(u, :) = dprime(:)';

    [peakDriven, bfIdx] = max(drivenRates);
    bestFreq_Hz = uniqueFreqs(bfIdx);
    peakEvoked = meanEvoked(bfIdx);
    [maxDPrime, ~] = max(dprime);
    isResponsive = maxDPrime >= 0.75 && peakDriven > 0;

    % Bandwidth (octaves) at half-max driven rate (for responsive units)
    bwOct = NaN;
    if isResponsive
        aboveHalf = find(drivenRates >= 0.5 * peakDriven);
        if numel(aboveHalf) >= 2
            bwOct = log2(uniqueFreqs(aboveHalf(end)) / uniqueFreqs(aboveHalf(1)));
        else
            bwOct = 0;
        end
    end

    % Response threshold (dB SPL): lowest level with any frequency reaching d' >= 1
    thresh_dB = NaN;
    if nLevels > 1
        for li = 1:nLevels
            lvl = uniqueLevels(li);
            hit = false;
            for fi = 1:nFreqs
                idx = trialTable.Freq_Hz == uniqueFreqs(fi) & trialTable.Level_dB_SPL == lvl;
                if ~any(idx), continue; end
                r = evokedRates(idx);
                dp = (mean(r) - spontMean) / max(sqrt(0.5 * (var(r) + spontVar)), eps);
                if dp >= 0.75 && mean(r) > spontMean
                    hit = true;
                    break
                end
            end
            if hit
                thresh_dB = lvl;
                break
            end
        end
    else
        if isResponsive
            thresh_dB = uniqueLevels(1);   % responsive at tested level (e.g. 50 dB SPL)
        end
    end

    vsBF = vsPerFreq(bfIdx);
    pBF = rayleighP(bfIdx);
    maxVS = max(vsPerFreq, [], 'omitnan');

    propRows(u, :) = [uid, double(isResponsive), bestFreq_Hz, spontMean, ...
        peakEvoked, peakDriven, maxDPrime, bwOct, thresh_dB, vsBF, pBF, maxVS];

    % Individual unit frequency-response + d' figure
    f = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 720 560]);
    tl = tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

    ax1 = nexttile(tl, 1); hold(ax1, 'on');
    errorbar(ax1, uniqueFreqs / 1000, meanEvoked, semEvoked, '-o', ...
        'Color', [0.15 0.45 0.75], 'LineWidth', 1.5, 'MarkerSize', 4, ...
        'MarkerFaceColor', [0.15 0.45 0.75]);
    yline(ax1, spontMean, 'k--', 'LineWidth', 1.2);
    plot(ax1, bestFreq_Hz / 1000, peakEvoked, 'rp', 'MarkerSize', 11, 'MarkerFaceColor', 'r');
    set(ax1, 'XScale', 'log');
    xlim(ax1, [uniqueFreqs(1)/1000 * 0.95, uniqueFreqs(end)/1000 * 1.05]);
    ylabel(ax1, 'Firing rate (Hz)');
    title(ax1, sprintf('Unit %d | BF = %.2f kHz | Mag = %.1f Hz | d''_{max} = %.2f | VS = %.3f', ...
        uid, bestFreq_Hz/1000, peakDriven, maxDPrime, vsBF));
    legend(ax1, {'Evoked (mean \pm SEM)', 'Spontaneous', 'Best Frequency'}, 'Location', 'best');
    grid(ax1, 'on');

    ax2 = nexttile(tl, 2); hold(ax2, 'on');
    plot(ax2, uniqueFreqs / 1000, dprime, '-s', 'Color', [0.85 0.35 0.1], ...
        'LineWidth', 1.3, 'MarkerSize', 4);
    yline(ax2, 0.75, 'r--', 'd'' = 1 threshold', 'LineWidth', 1.1);
    yline(ax2, 0, 'k:');
    set(ax2, 'XScale', 'log');
    xlim(ax2, [uniqueFreqs(1)/1000 * 0.95, uniqueFreqs(end)/1000 * 1.05]);
    xlabel(ax2, 'Tone frequency (kHz)');
    ylabel(ax2, 'Discriminability (d'')');
    grid(ax2, 'on');

    exportgraphics(f, fullfile(outDir, sprintf('unit_%03d_tuning.png', uid)), 'Resolution', 150);
    close(f);
end

%% Save property table
propTable = array2table(propRows, 'VariableNames', { ...
    'UnitID', 'Responsive', 'BestFreq_Hz', 'SpontRate_Hz', 'PeakEvoked_Hz', ...
    'ResponseMagnitude_Hz', 'MaxDPrime', 'Bandwidth_oct', 'Threshold_dB_SPL', ...
    'VectorStrength_BF', 'RayleighP_BF', 'MaxVectorStrength'});
writetable(propTable, fullfile(outDir, 'unit_tuning_properties.csv'));

%% Population Summary Plots (for all sorted single-units)
respMask = logical(propTable.Responsive);
fPop = figure('Visible', 'off', 'Color', 'w', 'Position', [80 80 1100 820]);
tlPop = tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% 1. Best Frequency distribution (responsive units)
ax1 = nexttile(tlPop, 1);
if any(respMask)
    histogram(ax1, propTable.BestFreq_Hz(respMask) / 1000, 12, 'FaceColor', [0.2 0.5 0.8]);
end
xlabel(ax1, 'Best Frequency (kHz)');
ylabel(ax1, 'Unit count');
title(ax1, sprintf('Best Frequency Distribution (%d/%d responsive, d'' \\geq 0.75)', ...
    nnz(respMask), nUnits));
grid(ax1, 'on');

% 2. Response Magnitude vs Spontaneous Rate
ax2 = nexttile(tlPop, 2); hold(ax2, 'on');
scatter(ax2, propTable.SpontRate_Hz(~respMask), propTable.ResponseMagnitude_Hz(~respMask), ...
    28, [0.65 0.65 0.65], 'filled', 'DisplayName', 'Non-responsive (d'' < 0.75)');
scatter(ax2, propTable.SpontRate_Hz(respMask), propTable.ResponseMagnitude_Hz(respMask), ...
    36, [0.85 0.25 0.15], 'filled', 'DisplayName', 'Responsive (d'' \geq 0.75)');
xlabel(ax2, 'Spontaneous firing rate (Hz)');
ylabel(ax2, 'Response magnitude at BF (driven Hz)');
title(ax2, 'Evoked Response Magnitude vs. Spontaneous Rate');
legend(ax2, 'Location', 'best');
grid(ax2, 'on');

% 3. Normalized population tuning heatmap (sorted by BF)
ax3 = nexttile(tlPop, 3);
if any(respMask)
    respIdx = find(respMask);
    [~, bfOrd] = sort(propTable.BestFreq_Hz(respIdx));
    sortedIdx = respIdx(bfOrd);
    normMap = tuningMatrix(sortedIdx, :);
    rowMax = max(abs(normMap), [], 2);
    rowMax(rowMax == 0) = 1;
    normMap = normMap ./ rowMax;
    imagesc(ax3, 1:nFreqs, 1:numel(sortedIdx), normMap);
    colorbar(ax3);
    clim(ax3, [-0.5 1]);
    tickPos = round(linspace(1, nFreqs, 6));
    xticks(ax3, tickPos);
    xticklabels(ax3, arrayfun(@(x) sprintf('%.1f', x/1000), uniqueFreqs(tickPos), 'UniformOutput', false));
    xlabel(ax3, 'Tone frequency (kHz)');
    ylabel(ax3, 'Responsive units (sorted by BF)');
    title(ax3, 'Population Normalized Frequency-Response Map');
else
    text(ax3, 0.2, 0.5, 'No responsive units (d'' >= 1)', 'Units', 'normalized');
end

% 4. Phase-locking (Synchronization Index / Vector Strength at BF)
ax4 = nexttile(tlPop, 4); hold(ax4, 'on');
histogram(ax4, propTable.VectorStrength_BF(isfinite(propTable.VectorStrength_BF)), ...
    linspace(0, 1, 21), 'FaceColor', [0.3 0.65 0.45]);
xlabel(ax4, 'Synchronization Index (Vector Strength at BF)');
ylabel(ax4, 'Unit count');
title(ax4, sprintf('Phase-Locking at BF (median VS = %.3f)', ...
    median(propTable.VectorStrength_BF, 'omitnan')));
grid(ax4, 'on');

sgtitle(tlPop, sprintf('Population Auditory Response Summary (%d sorted single-units)', nUnits));
exportgraphics(fPop, fullfile(outDir, 'population_tuning_summary.png'), 'Resolution', 150);
close(fPop);

save(fullfile(outDir, 'tuning_results.mat'), 'propTable', 'tuningMatrix', 'dprimeMatrix', ...
    'uniqueFreqs', 'uniqueLevels', '-v7.3');

fprintf('Step 7 complete: %d/%d responsive units (d'' >= 0.75). Saved to %s\n', ...
    nnz(respMask), nUnits, outDir);
end
