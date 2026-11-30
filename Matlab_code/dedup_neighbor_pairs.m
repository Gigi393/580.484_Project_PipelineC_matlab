function dedup_neighbor_pairs(pcaFolder, minOverlapFrac, maxFitError)
% Auto-screen flagged <2 ms overlapping pairs in unit_review/.
% For each flagged pair (FitError <= maxFitError) where at least
% minOverlapFrac of the smaller cluster's spikes occur within <2 ms of the
% other cluster, marks the cluster with smaller peak-to-peak amplitude as
% "exclude" in clusters.csv and sets its pairs to "separate" in pairs.csv.
%
% Usage:
%   dedup_neighbor_pairs(pcaFolder)              % defaults: 0.50 overlap, 0.35 FitError
%   dedup_neighbor_pairs(pcaFolder, 0.70, 0.35)  % stricter 70% overlap

if nargin < 1 || isempty(pcaFolder)
    pcaFolder = uigetdir(pwd, 'Select local_PCA results folder');
    if isequal(pcaFolder, 0), return; end
end
if nargin < 2 || isempty(minOverlapFrac), minOverlapFrac = 0.50; end
if nargin < 3 || isempty(maxFitError), maxFitError = 0.35; end

out = fullfile(pcaFolder, 'unit_review');
cf = fullfile(out, 'clusters.csv');
pf = fullfile(out, 'pairs.csv');
assert(isfile(cf) && isfile(pf), 'clusters.csv and pairs.csv not found in %s', out);

% Save backups once before modifying
if ~isfile(fullfile(out, 'clusters_before_dedup.csv'))
    copyfile(cf, fullfile(out, 'clusters_before_dedup.csv'));
end
if ~isfile(fullfile(out, 'pairs_before_dedup.csv'))
    copyfile(pf, fullfile(out, 'pairs_before_dedup.csv'));
end

C = readtable(cf, 'TextType', 'string');
P = readtable(pf, 'TextType', 'string');
assert(isequal(C.ID, (1:height(C))'), 'Cluster IDs must be 1..N.');

% Compute true measured peak-to-peak amplitude (uV) on each cluster's strongest contact
peakAmp_uV = nan(height(C), 1);
for ch = unique(C.Anchor(:))'
    A = load(fullfile(pcaFolder, sprintf('CH%02d', ch), 'pca.mat'), ...
        'X', 'events', 'offsets');
    L = numel(A.offsets);
    for i = find(C.Anchor == ch)'
        rows = A.events.localCluster == C.LocalCluster(i);
        T = reshape(median(double(A.X(rows, :)), 1), L, []);
        amp = max(T, [], 1) - min(T, [], 1);
        peakAmp_uV(i) = max(amp);
    end
end
C.PeakToPeak_uV = peakAmp_uV;

% Rank flagged pairs by overlap fraction (highest duplicate confidence first)
minEvents = min(C.Events(P.A), C.Events(P.B));
overlapFrac = P.CrossPairsUnder2ms ./ max(minEvents, 1);
cand = find(logical(P.Flag) & P.FitError <= maxFitError & overlapFrac >= minOverlapFrac);
[~, order] = sort(overlapFrac(cand), 'descend');
cand = cand(order);

excludedCount = 0;
fprintf('\nDuplicate screening (minOverlap=%.0f%%, maxFitError=%.2f):\n', ...
    100 * minOverlapFrac, maxFitError);

for idx = cand(:)'
    a = P.A(idx);
    b = P.B(idx);
    % Skip if either cluster was already excluded/uncertain
    if C.Decision(a) ~= "pending" || C.Decision(b) ~= "pending"
        continue
    end

    ampA = C.PeakToPeak_uV(a);
    ampB = C.PeakToPeak_uV(b);

    % Exclude the smaller-amplitude cluster (tie-break by fewer events)
    if ampA < ampB || (ampA == ampB && C.Events(a) < C.Events(b))
        drop = a; keepCand = b;
    else
        drop = b; keepCand = a;
    end

    C.Decision(drop) = "exclude";
    excludedCount = excludedCount + 1;
    fprintf('  Exclude #%3d (CH%02d, %.1f uV, n=%4d) -> keep #%3d (CH%02d, %.1f uV, n=%4d) | overlap %.0f%% (%d/%d)\n', ...
        drop, C.Anchor(drop), C.PeakToPeak_uV(drop), C.Events(drop), ...
        keepCand, C.Anchor(keepCand), C.PeakToPeak_uV(keepCand), C.Events(keepCand), ...
        100 * overlapFrac(idx), P.CrossPairsUnder2ms(idx), minEvents(idx));
end

% Mark any pair involving an excluded or uncertain cluster as "separate"
nonPending = ismember(C.Decision, ["exclude", "uncertain"]);
resolveSep = (nonPending(P.A) | nonPending(P.B)) & P.Decision == "pending";
P.Decision(resolveSep) = "separate";

writetable(C, cf);
writetable(P, pf);

fprintf('\nSummary:\n');
fprintf('  Auto-excluded duplicates: %d\n', excludedCount);
fprintf('  Clusters remaining pending: %d\n', nnz(C.Decision == "pending"));
fprintf('  Pairs auto-set to separate: %d\n', nnz(resolveSep));
fprintf('  Pairs remaining pending:    %d\n', nnz(P.Decision == "pending"));
end
