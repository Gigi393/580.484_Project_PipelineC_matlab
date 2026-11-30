% Question 4: Combined unit quality screening and neighbor-pair review
function review_neighbor_units(pcaFolder, mode)
% First run:  review_neighbor_units(pcaFolder)        % or 'screen'
% Edit Decision columns in unit_review/clusters.csv (resolve "pending" to
% keep/uncertain/exclude) and unit_review/pairs.csv (resolve "pending" to
% merge/separate).
% Second run: review_neighbor_units(pcaFolder, 'count')

if nargin < 1 || isempty(pcaFolder)
    pcaFolder = uigetdir(pwd, 'Select local_PCA results folder');
    if isequal(pcaFolder, 0), return; end
end
if nargin < 2, mode = 'screen'; end

out = fullfile(pcaFolder, 'unit_review');
cf = fullfile(out, 'clusters.csv');
pf = fullfile(out, 'pairs.csv');
qf = fullfile(out, 'quality_screen.csv');

if strcmpi(mode, 'count')
    finalize(out, cf, pf, pcaFolder);
    return
end

assert(strcmpi(mode, 'screen'), 'Mode must be screen or count.');
assert(~isfile(cf) && ~isfile(pf), ...
    'Review already exists. Use count mode or move the old review first.');
if ~isfolder(out), mkdir(out); end

summary = readtable(fullfile(pcaFolder, 'neighborhood_summary.csv'));
rng(1);

% Tier-1 screening thresholds
minEvents = 10;
minIntervals = 10;
minShapeCorr = 0.80;
minAnchorFrac = 0.60;
minSilhouette = 0.25;
maxISIViolation = 0.01;

U = struct([]);
stats = zeros(0, 10);
screenStatus = strings(0, 1);
reasons = strings(0, 1);
decisions = strings(0, 1);
skipped = 0;

for ch = summary.AnchorChannel(:)'
    file = fullfile(pcaFolder, sprintf('CH%02d', ch), 'pca.mat');
    if ~isfile(file)
        assert(summary.Events(summary.AnchorChannel == ch) == 0, ...
            'Missing PCA file for CH%d.', ch);
        continue
    end
    A = load(file, 'contactIDs', 'events', 'X', 'offsets', 'scores', 'fs');
    labels = A.events.localCluster;
    groups = unique(labels(isfinite(labels)));
    skipped = skipped + sum(~isfinite(labels));
    L = numel(A.offsets);
    contacts = A.contactIDs(:)';
    ms = A.offsets(:) * 1000 / A.fs;

    % Within-neighborhood separation on the same two PCs used for clustering
    sub = [];
    for k = groups(:)'
        rows = find(labels == k);
        sub = [sub; rows(randperm(numel(rows), min(150, numel(rows))))]; %#ok<AGROW>
    end
    sil = nan(size(sub));
    if numel(groups) > 1
        dist = pdist2(double(A.scores(sub, 1:2)), double(A.scores(sub, 1:2)));
        for j = 1:numel(sub)
            same = labels(sub) == labels(sub(j));
            same(j) = false;
            if ~any(same), continue; end
            a = mean(dist(j, same));
            b = Inf;
            for other = groups(groups ~= labels(sub(j)))'
                b = min(b, mean(dist(j, labels(sub) == other)));
            end
            sil(j) = (b - a) / max([a, b, eps]);
        end
    end

    for k = groups(:)'
        id = numel(U) + 1;
        rows = find(labels == k);
        Xclust = double(A.X(rows, :));
        q = prctile(Xclust, [25 50 75], 1);

        U(id).anchor = ch;
        U(id).contacts = contacts;
        U(id).ms = ms;
        U(id).fs = A.fs;
        U(id).q = reshape(q, 3, L, []);
        U(id).times = A.events(rows, {'segment', 'sample'});

        isi = intervals(U(id).times, A.fs);
        sep = median(sil(labels(sub) == k), 'omitnan');
        fracISI = mean(isi < 2);

        % Waveform consistency & spatial footprint dominance
        T = reshape(median(Xclust, 1), L, []);
        amp = max(T, [], 1) - min(T, [], 1);
        [peakAmp, bestCol] = max(amp);
        strongestContact = contacts(bestCol);
        anchorFrac = amp(contacts == ch) / max(peakAmp, eps);

        cols = (bestCol - 1) * L + (1:L);
        W = Xclust(:, cols) - mean(Xclust(:, cols), 2);
        tmpl = T(:, bestCol) - mean(T(:, bestCol));
        cor = (W * tmpl) ./ (vecnorm(W, 2, 2) * max(norm(tmpl), eps));
        medCorr = median(cor, 'omitnan');

        % Quality flags
        flags = strings(0, 1);
        if numel(rows) < minEvents, flags(end+1) = "few events"; end %#ok<AGROW>
        if ~(medCorr >= minShapeCorr), flags(end+1) = "variable waveform"; end %#ok<AGROW>
        if anchorFrac < minAnchorFrac, flags(end+1) = "check stronger contact"; end %#ok<AGROW>
        if ~(sep >= minSilhouette), flags(end+1) = "weak or unavailable separation"; end %#ok<AGROW>
        if numel(isi) < minIntervals, flags(end+1) = "few within-segment intervals"; end %#ok<AGROW>
        if fracISI > maxISIViolation, flags(end+1) = "short ISIs"; end %#ok<AGROW>

        if isempty(flags)
            status = "passes initial screen";
            reason = "";
        else
            status = "review";
            reason = strjoin(flags, ", ");
        end

        % Two-tier pre-triage: filter obvious junk before pair matching,
        % but keep "check stronger contact" and >=10-event fragments as pending
        % so over-split units can still be matched and merged.
        if numel(rows) < minEvents || ~(medCorr >= minShapeCorr) || fracISI > maxISIViolation
            dec = "exclude";
        elseif ~(sep >= minSilhouette)
            dec = "uncertain";
        else
            dec = "pending";
        end

        stats(end+1, :) = [id, ch, k, numel(rows), numel(isi), fracISI, sep, ...
            medCorr, strongestContact, anchorFrac]; %#ok<AGROW>
        screenStatus(end+1, 1) = status; %#ok<AGROW>
        reasons(end+1, 1) = reason; %#ok<AGROW>
        decisions(end+1, 1) = dec; %#ok<AGROW>

        % Plot cluster summary only for surviving candidates (and reviewable units)
        if dec == "pending"
            f = figure('Visible', 'off');
            tiledlayout('flow');
            for col = 1:numel(contacts)
                nexttile;
                drawBand(ms, U(id).q(:, :, col), [.1 .4 .7]);
                title(sprintf('CH%d', contacts(col)));
                xlabel('ms'); ylabel('uV');
            end
            nexttile;
            histogram(isi, 0:.25:20);
            xline(2, '--');
            xlabel('Within-segment ISI (ms)'); ylabel('Count');
            sgtitle(sprintf('CH%d cluster %d | n=%d | median and IQR', ch, k, numel(rows)));
            exportgraphics(f, fullfile(out, sprintf('cluster_%03d.png', id)));
            close(f);
        end
    end
end

C = array2table(stats, 'VariableNames', { ...
    'ID', 'Anchor', 'LocalCluster', 'Events', 'Intervals', ...
    'FractionISIunder2ms', 'SampledSilhouette', ...
    'MedianShapeCorrelation', 'StrongestContact', 'AnchorFraction'});
C.ScreenStatus = screenStatus;
C.Reason = reasons;
C.Decision = decisions;

% Screen neighboring pairs ONLY among surviving candidate clusters ("pending")
candidates = find(C.Decision == "pending");
metrics = zeros(0, 11);
for idxA = 1:numel(candidates)
    i = candidates(idxA);
    for idxB = (idxA + 1):numel(candidates)
        j = candidates(idxB);
        A = U(i); B = U(j);
        ab = [A.anchor B.anchor];
        if ab(1) == ab(2), continue; end
        [ina, ca] = ismember(ab, A.contacts);
        [inb, cb] = ismember(ab, B.contacts);
        if ~all(ina & inb), continue; end
        assert(isequal(A.ms, B.ms) && A.fs == B.fs, 'Waveform grids differ.');

        ta = reshape(A.q(2, :, ca), [], 2);
        tb = reshape(B.q(2, :, cb), [], 2);
        lagMax = round(.0003 * A.fs);
        mid = (1 + lagMax):(size(ta, 1) - lagMax);
        best = Inf; lag = 0; gain = NaN;
        for shift = -lagMax:lagMax
            x = ta(mid, :);
            y = tb(mid + shift, :);
            x = x - mean(x, 1);
            y = y - mean(y, 1);
            if norm(x(:)) == 0 || norm(y(:)) == 0, continue; end
            g = max(0, dot(x(:), y(:)) / dot(x(:), x(:)));
            err = norm(y(:) - g * x(:)) / norm(y(:));
            if err < best
                best = err;
                lag = shift;
                gain = g;
            end
        end

        combined = [A.times; B.times];
        isi = intervals(combined, A.fs);
        closePairs = crossPairs(A.times, B.times, A.fs);
        flag = best <= .35 && gain >= .5 && gain <= 2;
        metrics(end+1, :) = [i, j, ab, best, gain, lag * 1000 / A.fs, ...
            closePairs, numel(isi), mean(isi < 2), flag]; %#ok<AGROW>

        if flag
            f = figure('Visible', 'off');
            tiledlayout(1, 2);
            for h = 1:2
                nexttile; hold on;
                drawBand(A.ms, A.q(:, :, ca(h)), [.1 .4 .7]);
                drawBand(B.ms - lag * 1000 / A.fs, B.q(:, :, cb(h)), [.85 .35 .1]);
                title(sprintf('CH%d', ab(h)));
                xlabel('Aligned time (ms)'); ylabel('uV');
            end
            ax = findall(f, 'Type', 'axes');
            linkaxes(ax, 'y');
            sgtitle(sprintf('Clusters %d (blue) and %d (orange), measured amplitudes', i, j));
            exportgraphics(f, fullfile(out, sprintf('pair_%03d_%03d.png', i, j)));
            close(f);
        end
    end
end

P = array2table(metrics, 'VariableNames', { ...
    'A', 'B', 'AnchorA', 'AnchorB', 'FitError', 'Gain', 'Shift_ms', ...
    'CrossPairsUnder2ms', 'CombinedIntervals', 'CombinedFractionISIunder2ms', 'Flag'});
P.Decision = repmat("separate", height(P), 1);
P.Decision(logical(P.Flag)) = "pending";

writetable(C, cf);
writetable(C, qf);
writetable(P, pf);

fprintf(['%d total clusters: %d pending review, %d pre-excluded, %d pre-uncertain.\n' ...
    '%d candidate pairs flagged for merge/separate review. %d events had no local cluster label.\n%s\n'], ...
    height(C), nnz(C.Decision == "pending"), nnz(C.Decision == "exclude"), ...
    nnz(C.Decision == "uncertain"), nnz(P.Flag), skipped, out);
end

function drawBand(t, q, color)
hold on;
fill([t; flipud(t)], [q(1, :)'; flipud(q(3, :)')], color, 'FaceAlpha', .16, 'EdgeColor', 'none');
plot(t, q(2, :), 'Color', color, 'LineWidth', 1.4);
end

function isi = intervals(T, fs)
T = sortrows(T, {'segment', 'sample'});
gaps = diff(T.sample);
isi = 1000 * gaps(diff(T.segment) == 0) / fs;
end

function count = crossPairs(A, B, fs)
count = 0;
for seg = intersect(A.segment, B.segment)'
    x = sort(A.sample(A.segment == seg));
    y = sort(B.sample(B.segment == seg));
    lo = 1; hi = 1;
    for t = x(:)'
        while lo <= numel(y) && y(lo) <= t - .002 * fs, lo = lo + 1; end
        hi = max(lo, hi);
        while hi <= numel(y) && y(hi) < t + .002 * fs, hi = hi + 1; end
        count = count + hi - lo;
    end
end
end

function finalize(out, cf, pf, pcaFolder)
C = readtable(cf, 'TextType', 'string');
P = readtable(pf, 'TextType', 'string');
c = lower(strtrim(string(C.Decision)));
p = lower(strtrim(string(P.Decision)));
assert(all(ismember(c, ["keep", "uncertain", "exclude"])), ...
    'Review clusters: use keep, uncertain or exclude (resolve all pending rows).');
assert(all(ismember(p, ["merge", "separate", "uncertain", "pending"])), ...
    'Invalid pair decision.');
keep = c == "keep";
relevant = keep(P.A) & keep(P.B);
assert(~any(relevant & (p == "pending" | p == "uncertain")), ...
    'Resolve pending/uncertain pairs between kept clusters, or mark the affected clusters uncertain.');
assert(~any(p == "merge" & ~relevant), ...
    'A merge requires both clusters to be kept.');
assert(isequal(C.ID, (1:height(C))'), ...
    'Preserve original cluster row order and IDs.');

G = graph(P.A(p == "merge"), P.B(p == "merge"), [], height(C));
component = conncomp(G)';
[~, ~, unit] = unique(component(keep));
C.unitID = nan(height(C), 1);
C.unitID(keep) = unit;

assert(~any(relevant & p == "separate" & C.unitID(P.A) == C.unitID(P.B)), ...
    'Conflicting merge chain: two explicitly separate clusters would share a unit.');
assert(size(unique([C.unitID(keep), C.Anchor(keep)], 'rows'), 1) == nnz(keep), ...
    'Merge chain joins two clusters at the same anchor. Recheck accepted pairs.');

E = readtable(fullfile(pcaFolder, 'event_clusters.csv'));
[ok, loc] = ismember([E.anchorChannel, E.localCluster], [C.Anchor, C.LocalCluster], 'rows');
E.unitID = nan(height(E), 1);
E.unitID(ok) = C.unitID(loc(ok));

writetable(C, fullfile(out, 'reviewed_units.csv'));
writetable(E, fullfile(out, 'events_with_units.csv'));
fprintf('%d reviewed putative units; %d uncertain clusters; %d excluded clusters.\n', ...
    numel(unique(unit)), nnz(c == "uncertain"), nnz(c == "exclude"));
end
