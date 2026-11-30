% Question 3
function outputFolder = local_pca_dataset5(runFolder,mapFile)
% Run local_pca_dataset5, or supply the Dataset 5 results folder and map.
% Requires Statistics and Machine Learning Toolbox.
outputFolder = '';
if nargin < 1
    runFolder = uigetdir(pwd,'Select Dataset 5 spike_results folder');
    if isequal(runFolder,0), return; end
end
if nargin < 2
    [file,folder] = uigetfile('*.mat','Select the probe channel map');
    if isequal(file,0), return; end
    mapFile = fullfile(folder,file);
end
radius_um = 25;               % Includes 20 and 22.36 um immediate neighbors
maxK = 6;                     % Upper bound for model comparison; 0 = PCA only
rng(1);
probe = matfile(fullfile(runFolder,'probe.mat'));
probeChannels = double(probe.channels);
fs = double(probe.fs);
segStart = probe.segStart; segEnd = probe.segEnd;
map = load(mapFile);
use = logical(map.connected(:)) & ismember(map.chanMap(:),probeChannels);
ch = double(map.chanMap(use)); ch = ch(:);
x = double(map.xcoords(use)); y = double(map.ycoords(use));
d = hypot(x(:)-x(:).', y(:)-y(:).');
near = d<=radius_um;
if isfield(map,'kcoords')
    shank = map.kcoords(use); near = near & (shank(:)==shank(:).');
end
[~,columns] = ismember(ch,probeChannels);
D = readtable(fullfile(runFolder,'detection_event_ids.csv'));
S = readtable(fullfile(runFolder,'channel_summary.csv'));
[ok,rows] = ismember(D.channel,S.Channel);
assert(all(ok & ismember(D.channel,ch)),'Channel map, summary and detections must match.');
D.strength = D.peakToPeak_uV ./ S.Noise_uV(rows);
assert(all(isfinite(D.strength)),'Invalid noise or amplitude for detected channel.');
% One anchor per Q2 event. Ties go to the lower channel number.
D = sortrows(D,{'eventID','strength','channel'},{'ascend','descend','ascend'});
[~,first] = unique(D.eventID,'stable');
E = D(first,{'eventID','channel','segment','sample','timestamp_s','strength'});
E.Properties.VariableNames{'channel'} = 'anchorChannel';
half = round(.001*fs);
offsets = -half:half;
L = numel(offsets);
assert(all(E.sample-half>=segStart(E.segment) & E.sample+half<=segEnd(E.segment)), ...
    'Event window crosses a segment boundary. Check the input run.');
outputFolder = tempname(runFolder);
[~,tag] = fileparts(outputFolder);
outputFolder = fullfile(runFolder,['local_PCA_' tag]); mkdir(outputFolder);
fprintf('Writing to %s\n',outputFolder);
allLabels = nan(height(E),1);
counts = zeros(numel(ch),3);
selectedCounts = nan(numel(ch),1);
for c = 1:numel(ch)
    neighbors = find(near(c,:));
    [~,order] = sortrows([d(c,neighbors).' ch(neighbors(:))],[1 2]);
    neighbors = neighbors(order);
    contactIDs = ch(neighbors);
    ix = find(E.anchorChannel==ch(c));
    [~,order] = sort(E.sample(ix)); ix = ix(order);
    events = E(ix,:);
    n = height(events);
    counts(c,:) = [ch(c),numel(neighbors),n];
    if n==0, continue; end

    % Read blocks of at most one second plus snippet margins. The channel
    % blocks in X follow contactIDs; all contacts share the anchor time.
    X = zeros(n,L*numel(neighbors),'single');
    bins = floor((events.sample-1)/round(fs));
    firstRow = [1;find(diff(bins))+1;n+1];
    for b = 1:numel(firstRow)-1
        r = firstRow(b):firstRow(b+1)-1;
        lo = events.sample(r(1))-half; hi = events.sample(r(end))+half;
        block = probe.trace(lo:hi,:); 
        index = events.sample(r)-lo+1+offsets;
        for j = 1:numel(neighbors)
            trace = block(:,columns(neighbors(j)));
            wave = reshape(trace(index),numel(r),L);
            X(r,(j-1)*L+(1:L)) = wave-mean(wave(:,1:half),2);
        end
    end
    assert(all(isfinite(X(:))),'Invalid waveform in neighborhood CH%d.',ch(c));
    scores = []; loadings = []; explained = []; featureMean = [];
    events.localCluster = nan(n,1);
    if n>=3 && any(var(X,0,1)>0)
        [loadings,scores,~,~,explained,featureMean] = pca(X);
    end
    bic = nan(maxK,1);
    selectedK = NaN;
    if maxK>0 && size(scores,2)>=2
        features = double(scores(:,1:2));
        scale = max(var(features,0,1));
        bestBIC = Inf;
        for k = 1:min(maxK,floor((n-1)/6))
            try
                model = fitgmdist(features,k,'RegularizationValue',max(eps,1e-6*scale), ...
                    'Replicates',5,'Options',statset('MaxIter',500));
            catch err
                warning('CH%d: fit for k=%d failed: %s',ch(c),k,err.message);
                continue
            end
            if ~model.Converged, continue; end
            bic(k) = model.BIC;
            if bic(k)<bestBIC
                bestBIC = bic(k);
                selectedK = k;
                events.localCluster = cluster(model,features);
            end
        end
    end
    selectedCounts(c) = selectedK;
    allLabels(ix) = events.localCluster;
    dest = fullfile(outputFolder,sprintf('CH%02d',ch(c))); mkdir(dest);
    save(fullfile(dest,'pca.mat'),'events','contactIDs','offsets','fs','X', ...
        'scores','loadings','explained','featureMean','radius_um','maxK','bic','selectedK','-v7.3');
    if any(isfinite(bic))
        f = figure('Visible','off');
        plot(find(isfinite(bic)),bic(isfinite(bic)),'o-'); hold on;
        plot(selectedK,bic(selectedK),'rp','MarkerSize',12);
        xlabel('Number of Gaussian components'); ylabel('BIC (lower is better)');
        title(sprintf('CH%d: selected k = %d',ch(c),selectedK));
        exportgraphics(f,fullfile(dest,'BIC.png')); close(f);
    end
    if size(scores,2)<2, continue; end
    f = figure('Visible','off');
    if all(isfinite(events.localCluster))
        scatter(scores(:,1),scores(:,2),10,events.localCluster,'filled');
        colormap(lines(selectedK)); clim([.5 selectedK+.5]); colorbar('Ticks',1:selectedK);
    else
        scatter(scores(:,1),scores(:,2),10,'filled');
    end
    xlabel(sprintf('PC1 (%.1f%%)',explained(1))); ylabel(sprintf('PC2 (%.1f%%)',explained(2)));
    title(sprintf('CH%d neighborhood: %d events, %d contacts',ch(c),n,numel(contactIDs)));
    exportgraphics(f,fullfile(dest,'PCA.png')); close(f);
end
E.localCluster = allLabels;
writetable(E,fullfile(outputFolder,'event_clusters.csv'));
writetable(array2table([counts selectedCounts],'VariableNames',{'AnchorChannel','Contacts','Events','SelectedK'}), ...
    fullfile(outputFolder,'neighborhood_summary.csv'));
end
