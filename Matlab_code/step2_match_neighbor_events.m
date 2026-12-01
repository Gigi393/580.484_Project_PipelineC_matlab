function [detections,pairs,neighbors] = match_neighbor_events(runFolder,mapFile)
% Example: match_neighbor_events('Data_Set_5/spike_results_...', 'chanMap (1).mat')
% Alternatively run without arguments to choose the results folder and map.
if nargin < 1
    runFolder = uigetdir(pwd,'Select spike_results folder containing probe.mat');
    if isequal(runFolder,0), return; end
end
if nargin < 2
    [name,folder] = uigetfile('*.mat','Select channel map');
    if isequal(name,0), return; end
    mapFile = fullfile(folder,name);
end
radius_um = 40;
time_ms = 0.3;
maxFitError = 0.35;    % exploratory normalized residual, not a p-value
maxWidthRatio = 2;    % exploratory ratio of negative trough half-depth widths
softAmpRatio = 4;     % flag unusually different amplitudes for review
map = load(mapFile);
probe = matfile(fullfile(runFolder,'probe.mat'));
fs = double(probe.fs);
use = logical(map.connected(:)) & ismember(double(map.chanMap(:)),double(probe.channels));
ch = double(map.chanMap(use)); ch = ch(:);
x = double(map.xcoords(use)); x = x(:);
y = double(map.ycoords(use)); y = y(:);
dist = hypot(x-x.',y-y.');
adj = dist>0 & dist<=radius_um;
if isfield(map,'kcoords')
    shank = map.kcoords(use); adj = adj & (shank(:)==shank(:).');
end
[a,b] = find(triu(adj,1));
neighbors = table(ch(a),ch(b),dist(sub2ind(size(dist),a,b)), ...
    'VariableNames',{'channelA','channelB','distance_um'});

% Assign each original channel-row a unique detection ID; retain clock and segment.
D = cell(numel(ch),1); W = cell(size(D)); ids = cell(size(D)); total = 0;
for c = 1:numel(ch)
    data = load(fullfile(runFolder,sprintf('CH%02d',ch(c)),'candidates.mat'), ...
        'events','waveforms_centered','offsets','fs');
    assert(data.fs==fs,'Inconsistent sampling rate.');
    e = data.events; w = double(data.waveforms_centered); n = height(e);
    assert(size(w,1)==n && issorted(e.aligned_indices),'Unexpected candidate row order.');
    offsets = data.offsets(:).';
    if c==1, expectedOffsets = offsets; end
    assert(isequal(offsets,expectedOffsets),'Waveform time axes differ.');
    ids{c} = total+(1:n)'; total = total+n;
    amp = max(w,[],2)-min(w,[],2);
    width = nan(n,1); bandwidth = nan(n,1);
    taper = 0.5-0.5*cos(2*pi*(0:numel(offsets)-1)/(numel(offsets)-1));
    for k=1:n
        width(k) = halfWidth(w(k,:),find(offsets==0,1),fs);
        % 10th-to-90th percentile spectral-energy span of tapered snippet
        power = abs(fft((w(k,:)-mean(w(k,:))).*taper)).^2;
        power = power(1:floor(numel(offsets)/2)+1);
        if numel(power)>1
            lastDouble = numel(power)-(mod(numel(offsets),2)==0);
            power(2:lastDouble) = 2*power(2:lastDouble);
        end
        if sum(power)>0
            cum = cumsum(power)/sum(power);
            bandwidth(k) = (find(cum>=.90,1)-find(cum>=.10,1))*fs/numel(offsets);
        end
    end
    D{c} = table(ids{c},repmat(ch(c),n,1),(1:n)',e.spike_segment, ...
        e.aligned_indices,e.spike_timestamps,amp,width,bandwidth,'VariableNames', ...
        {'id','channel','channelRow','segment','sample','timestamp_s', ...
        'peakToPeak_uV','halfWidth_ms','bandwidth_Hz'});
    W{c} = w;
end
detections = vertcat(D{:});
% Enumerate each nearby pair once; compare snippets already aligned to their
% respective troughs. The original lag is retained separately.
blocks = cell(numel(a),1); limit = floor(time_ms*fs/1000+1e-9);
for p=1:numel(a)
    u=a(p); v=b(p); left=D{u}; right=D{v}; j=1;
    rows = cell(height(left),1);
    for i=1:height(left)
        while j<=height(right) && right.sample(j)<left.sample(i)-limit
            j=j+1;
        end
        k=j; matches=zeros(0,10);
        while k<=height(right) && right.sample(k)<=left.sample(i)+limit
            if left.segment(i)==right.segment(k)
                f=W{u}(i,:); g=W{v}(k,:);
                f=f-mean(f); g=g-mean(g);
                gain=max(0,dot(f,g)/max(dot(f,f),eps));
                err=norm(g-gain*f)/max(norm(g),eps);
                ratio=right.peakToPeak_uV(k)/left.peakToPeak_uV(i);
                widths=[left.halfWidth_ms(i),right.halfWidth_ms(k)];
                wr=NaN;
                if all(isfinite(widths) & widths>0), wr=max(widths)/min(widths); end
                matches(end+1,:)=[left.id(i),right.id(k),neighbors.distance_um(p), ...
                    (right.sample(k)-left.sample(i))*1000/fs,ratio,gain,err,wr, ...
                    right.bandwidth_Hz(k)-left.bandwidth_Hz(i), ...
                    gain>0 && err<=maxFitError && wr<=maxWidthRatio && ...
                    ratio>=1/softAmpRatio && ratio<=softAmpRatio]; %#ok<AGROW>
            end
            k=k+1;
        end
        rows{i}=matches;
    end
    blocks{p}=reshape(vertcat(rows{:}),[],10);
end
pairs=array2table(reshape(vertcat(blocks{:}),[],10),'VariableNames', ...
    {'idA','idB','distance_um','lag_ms','amplitudeRatio_BoverA','gain_BfromA', ...
    'relativeFitError','halfWidthRatio','bandwidthDifference_Hz','passesScreen'});
pairs.passesScreen=logical(pairs.passesScreen);
% Conservative grouping: merge only if every cross-group pair passed, and
% no group contains two detections from one channel. Do not chain A-B-C.
ok=find(pairs.passesScreen);
link=sparse([pairs.idA(ok);pairs.idB(ok)],[pairs.idB(ok);pairs.idA(ok)], ...
    ones(2*numel(ok),1),total,total);
[~,order]=sort(pairs.relativeFitError(ok));
group=(1:total)'; members=num2cell(group);
for row=reshape(ok(order),1,[])
    m=group(pairs.idA(row)); n=group(pairs.idB(row));
    if m==n, continue; end
    A=members{m}; B=members{n};
    if isempty(intersect(detections.channel(A),detections.channel(B))) && ...
            nnz(link(A,B))==numel(A)*numel(B)
        group(B)=m; members{m}=[A;B]; members{n}=[];
    end
end
[~,~,detections.eventID]=unique(group);
pairs.grouped=detections.eventID(pairs.idA)==detections.eventID(pairs.idB);
writetable(neighbors,fullfile(runFolder,'neighbor_map.csv'));
writetable(pairs,fullfile(runFolder,'coincident_pairs.csv'));
writetable(detections,fullfile(runFolder,'detection_event_ids.csv'));
fprintf('%d contacts, %d temporal pairs, %d provisional events.\n', ...
    numel(ch),height(pairs),numel(unique(group)));
end

function width=halfWidth(w,c,fs)
% Baseline-centered negative trough; interpolate the two half-depth crossings.
width=NaN;
if isempty(c) || w(c)>=0, return; end
level=w(c)/2;
l=find(w(1:c)>level,1,'last'); r=find(w(c:end)>level,1,'first')+c-1;
if isempty(l) || isempty(r), return; end
t1=l+(level-w(l))/(w(l+1)-w(l));
t2=r-1+(level-w(r-1))/(w(r)-w(r-1));
width=(t2-t1)*1000/fs;
end
