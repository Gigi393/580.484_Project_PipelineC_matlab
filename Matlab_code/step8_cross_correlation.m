function step8_cross_correlation(pcaFolder, maxLag_ms, bin_ms, zThresh)
% Step 8: Compute cross-correlation histograms (CCH) for all pairs of
% finalized single-units, identify significantly correlated pairs, and plot
% population summary + top correlated pair histograms.
%
% Usage:
%   step8_cross_correlation(pcaFolder)                % defaults: 50 ms lag, 1 ms bin, z >= 4
%   step8_cross_correlation(pcaFolder, 50, 1, 4.0)

if nargin < 1 || isempty(pcaFolder)
    pcaFolder = uigetdir(pwd, 'Select local_PCA_* results folder');
    if isequal(pcaFolder, 0), return; end
end
if nargin < 2 || isempty(maxLag_ms), maxLag_ms = 50; end
if nargin < 3 || isempty(bin_ms), bin_ms = 1; end
if nargin < 4 || isempty(zThresh), zThresh = 4.0; end

unitFile = fullfile(pcaFolder, 'unit_review', 'events_with_units.csv');
revFile = fullfile(pcaFolder, 'unit_review', 'reviewed_units.csv');
assert(isfile(unitFile), 'Missing %s. Run Step 4 count mode first.', unitFile);

E = readtable(unitFile);
E = E(isfinite(E.unitID), :);
units = sort(unique(E.unitID));
nUnits = numel(units);

% Map each unitID to its primary anchor channel (for spatial context)
unitAnchor = nan(nUnits, 1);
if isfile(revFile)
    R = readtable(revFile);
    for u = 1:nUnits
        rows = R.unitID == units(u);
        if any(rows)
            [~, mx] = max(R.Events(rows));
            anchors = R.Anchor(rows);
            unitAnchor(u) = anchors(mx);
        end
    end
end

% Extract sorted spike trains (in ms) per unit
spikes_ms = cell(nUnits, 1);
for u = 1:nUnits
    spikes_ms{u} = sort(E.timestamp_s(E.unitID == units(u)) * 1000);
end

edges = -maxLag_ms - bin_ms/2 : bin_ms : maxLag_ms + bin_ms/2;
lags_ms = -maxLag_ms : bin_ms : maxLag_ms;
centerIdx = find(abs(lags_ms) <= 10);     % search for functional peaks within +/-10 ms
flankMask = abs(lags_ms) >= 20;           % outer flanks (+/-20 to +/-50 ms) for baseline

nPairs = nUnits * (nUnits - 1) / 2;
pairRows = zeros(nPairs, 9);
allCCH = zeros(nPairs, numel(lags_ms));
zMatrix = zeros(nUnits, nUnits);

rowIdx = 0;
for i = 1:nUnits
    ti = spikes_ms{i};
    for j = (i + 1):nUnits
        rowIdx = rowIdx + 1;
        tj = spikes_ms{j};

        % Fast two-pointer cross-correlogram within [-maxLag_ms, +maxLag_ms]
        counts = fastCCH(ti, tj, edges, maxLag_ms + bin_ms/2);
        allCCH(rowIdx, :) = counts;

        baseMean = mean(counts(flankMask));
        baseSD = max([std(counts(flankMask)), sqrt(max(baseMean, 0.25)), 0.5]);
        zVals = (counts - baseMean) / baseSD;

        [peakZ, relIdx] = max(zVals(centerIdx));
        pkIdx = centerIdx(relIdx);
        peakLag = lags_ms(pkIdx);
        peakCount = counts(pkIdx);

        % Normalized correlation index: excess coincidences / geometric mean spikes
        excess = sum(max(0, counts(abs(lags_ms) <= 5) - baseMean));
        corrIndex = excess / max(sqrt(numel(ti) * numel(tj)), 1);

        pairRows(rowIdx, :) = [units(i), units(j), unitAnchor(i), unitAnchor(j), ...
            peakLag, peakCount, baseMean, peakZ, corrIndex];
        zMatrix(i, j) = peakZ;
        zMatrix(j, i) = peakZ;
    end
end

pairTable = array2table(pairRows, 'VariableNames', ...
    {'UnitA', 'UnitB', 'AnchorA', 'AnchorB', 'PeakLag_ms', ...
     'PeakCount', 'BaselineMean', 'PeakZScore', 'CorrIndex'});
pairTable.Significant = pairTable.PeakZScore >= zThresh;

sigTable = sortrows(pairTable(pairTable.Significant, :), 'PeakZScore', 'descend');

outDir = fullfile(pcaFolder, 'step8_cross_correlation');
if ~isfolder(outDir), mkdir(outDir); end

writetable(pairTable, fullfile(outDir, 'all_unit_pairs_cch.csv'));
writetable(sigTable, fullfile(outDir, 'correlated_unit_pairs.csv'));

%% 1. Population summary: Z-score matrix & peak lag distribution
fPop = figure('Visible', 'off', 'Color', 'w', 'Position', [80 80 1100 480]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

ax1 = nexttile(tl, 1);
imagesc(ax1, units, units, zMatrix);
colorbar(ax1);
clim(ax1, [0, max(zThresh * 2, prctile(zMatrix(:), 99))]);
xlabel(ax1, 'Unit ID'); ylabel(ax1, 'Unit ID');
title(ax1, sprintf('Pairwise Peak Cross-Correlation (z-score, %d sig. pairs)', height(sigTable)));

ax2 = nexttile(tl, 2);
if ~isempty(sigTable)
    histogram(ax2, sigTable.PeakLag_ms, -10.5:1:10.5, 'FaceColor', [0.2 0.5 0.75]);
end
xline(ax2, 0, 'r--', 'LineWidth', 1.2);
xlabel(ax2, 'Peak lag (ms, Unit B - Unit A)');
ylabel(ax2, 'Significant pair count');
title(ax2, sprintf('Lag Distribution (z \\geq %.1f)', zThresh));
grid(ax2, 'on');

exportgraphics(fPop, fullfile(outDir, 'population_cch_summary.png'), 'Resolution', 150);
close(fPop);

%% 2. Grid plot of top 12 correlated unit pairs
[~, topOrder] = sort(pairTable.PeakZScore, 'descend');
nShow = min(12, numel(topOrder));
fTop = figure('Visible', 'off', 'Color', 'w', 'Position', [60 60 1200 800]);
tlTop = tiledlayout(3, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
for k = 1:nShow
    r = topOrder(k);
    ax = nexttile(tlTop, k); hold(ax, 'on');
    bar(ax, lags_ms, allCCH(r, :), 1.0, 'FaceColor', [0.2 0.45 0.75], 'EdgeColor', 'none');
    yline(ax, pairTable.BaselineMean(r), 'k--', 'LineWidth', 1);
    xline(ax, 0, 'r:', 'LineWidth', 1);
    xlim(ax, [-maxLag_ms, maxLag_ms]);
    title(ax, sprintf('U%d(CH%d)-U%d(CH%d) | lag=%.0fms, z=%.1f', ...
        pairTable.UnitA(r), pairTable.AnchorA(r), ...
        pairTable.UnitB(r), pairTable.AnchorB(r), ...
        pairTable.PeakLag_ms(r), pairTable.PeakZScore(r)), 'FontSize', 8.5);
    xlabel(ax, 'Lag (ms)'); ylabel(ax, 'Count');
end
sgtitle(tlTop, sprintf('Top %d Correlated Unit Pairs (%.0f ms bins)', nShow, bin_ms));
exportgraphics(fTop, fullfile(outDir, 'top_correlated_pairs.png'), 'Resolution', 150);
close(fTop);

save(fullfile(outDir, 'cch_results.mat'), 'pairTable', 'sigTable', 'zMatrix', 'lags_ms', 'units', '-v7.3');

fprintf('Step 8 complete: %d / %d pairs with PeakZScore >= %.1f. Saved to %s\n', ...
    height(sigTable), nPairs, zThresh, outDir);
end

function counts = fastCCH(ti, tj, edges, maxHalf)
counts = zeros(1, numel(edges) - 1);
if isempty(ti) || isempty(tj), return; end
lo = 1;
nJ = numel(tj);
diffs = cell(numel(ti), 1);
for idx = 1:numel(ti)
    t = ti(idx);
    while lo <= nJ && tj(lo) < t - maxHalf
        lo = lo + 1;
    end
    hi = lo;
    while hi <= nJ && tj(hi) <= t + maxHalf
        hi = hi + 1;
    end
    if hi > lo
        diffs{idx} = tj(lo:hi-1) - t;
    end
end
allDiffs = vertcat(diffs{:});
if ~isempty(allDiffs)
    counts = histcounts(allDiffs, edges);
end
end
