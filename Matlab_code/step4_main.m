% question 4 main
% Question 4 main: deduplicate, auto-triage remaining pending clusters/pairs, and finalize units
runFolder = '/Users/fuchuichui/Desktop/Neuroscience/analysis-tools/NeuroData/Data_Set_6/spike_results_tp27da2375_048a_47a0_9746_9e8fb2885f1f';
d = dir(fullfile(runFolder, 'local_PCA_*'));
d = d([d.isdir]);
pcaFolder = fullfile(runFolder, d(end).name);   % verify this is the local_PCA_* folder with unit_review

% 1. Auto-exclude smaller-amplitude duplicate-detection clusters (>=50% <2ms overlap)
dedup_neighbor_pairs(pcaFolder);

% 2. Resolve remaining pending clusters using ScreenStatus
cf = fullfile(pcaFolder, 'unit_review', 'clusters.csv');
C = readtable(cf, 'TextType', 'string');
pend = C.Decision == "pending";
C.Decision(pend & C.ScreenStatus == "passes initial screen") = "keep";
C.Decision(pend & C.ScreenStatus == "review") = "uncertain";
writetable(C, cf);

% 3. Resolve remaining pending pairs between kept clusters
pf = fullfile(pcaFolder, 'unit_review', 'pairs.csv');
P = readtable(pf, 'TextType', 'string');
keep = C.Decision == "keep";

lowISI = P.Decision == "pending" & keep(P.A) & keep(P.B) & P.CombinedFractionISIunder2ms <= 0.01;
if any(lowISI)
    disp('Low-ISI pending pairs between kept clusters:');
    disp(P(lowISI, {'A','B','AnchorA','AnchorB','FitError','Gain','CrossPairsUnder2ms','CombinedFractionISIunder2ms'}));
end

P.Decision(P.Decision == "pending" & keep(P.A) & keep(P.B)) = "separate";
writetable(P, pf);

% 4. Finalize putative single-units
review_neighbor_units(pcaFolder, 'count');