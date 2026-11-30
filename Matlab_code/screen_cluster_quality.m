% Question 4
function Q = screen_cluster_quality(pcaFolder)
% Run after review_neighbor_units. Writes a separate provisional QC table.
if nargin == 0
    pcaFolder = uigetdir(pwd,'Select the local PCA results folder');
    if isequal(pcaFolder,0), Q = table(); return; end
end
out = fullfile(pcaFolder,'unit_review');
Q = readtable(fullfile(out,'clusters.csv'));
Q.MedianShapeCorrelation = nan(height(Q),1);
Q.StrongestContact = nan(height(Q),1);
Q.AnchorFraction = nan(height(Q),1);
Q.ScreenStatus = strings(height(Q),1);
Q.Reason = strings(height(Q),1);
for ch = unique(Q.Anchor(:))'
    A = load(fullfile(pcaFolder,sprintf('CH%02d',ch),'pca.mat'), ...
        'X','events','contactIDs','offsets');
    for i = find(Q.Anchor==ch)'
        rows = A.events.localCluster==Q.LocalCluster(i);
        assert(nnz(rows)==Q.Events(i),'Cluster count differs from review.');
        X = double(A.X(rows,:));
        T = reshape(median(X,1),numel(A.offsets),[]);
        amp = max(T,[],1)-min(T,[],1);
        [peak,c] = max(amp);
        Q.StrongestContact(i) = A.contactIDs(c);
        Q.AnchorFraction(i) = amp(A.contactIDs==ch)/max(peak,eps);
        cols = (c-1)*size(T,1)+(1:size(T,1));
        W = X(:,cols)-mean(X(:,cols),2);
        t = T(:,c)-mean(T(:,c));
        cor = (W*t)./(vecnorm(W,2,2)*norm(t));
        Q.MedianShapeCorrelation(i) = median(cor,'omitnan');
        flags = strings(0,1);
        if Q.Events(i)<30, flags(end+1)="few events"; end
        if ~(Q.MedianShapeCorrelation(i)>=0.8), flags(end+1)="variable waveform"; end
        if Q.AnchorFraction(i)<0.6, flags(end+1)="check stronger contact"; end
        if ~(Q.SampledSilhouette(i)>=0.25), flags(end+1)="weak or unavailable separation"; end
        if Q.Intervals(i)<50, flags(end+1)="few within-segment intervals"; end
        if Q.FractionISIunder2ms(i)>0.01, flags(end+1)="short ISIs"; end
        if isempty(flags)
            Q.ScreenStatus(i)="passes initial screen";
        else
            Q.ScreenStatus(i)="review";
            Q.Reason(i)=strjoin(flags,", ");
        end
    end
end
writetable(Q,fullfile(out,'quality_screen.csv'));
end
