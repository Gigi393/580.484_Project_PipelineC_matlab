%% Batch spike detection: run from the directory containing the dataset.
% Question 1 sorting and spike detection
% Requires load_open_ephys_data, Signal Processing Toolbox and (for PCA)
% Statistics and Machine Learning Toolbox. Output rows represent candidates.
clearvars
addpath('/Users/fuchuichui/Desktop/Neuroscience/analysis-tools/NeuroData');
folder = '/Users/fuchuichui/Desktop/Neuroscience/analysis-tools/NeuroData/Data_Set_6';
channels = 1:64;              % Remove known bad contacts here before running
voltage_multiplier = 5;
artifact_cutoff = 400;        % uV
run_clustering = true;
rng(1);
assert(numel(unique(channels))==numel(channels) && numel(channels)>=2);
out = tempname(folder);       % Unique run folder; preserve previous results
[~,tag] = fileparts(out);
out = fullfile(folder,['spike_results_' tag]);
mkdir(out);
fprintf('Results: %s\n',out);

%% Filter once, separately within each continuous segment
for col = 1:numel(channels)
    filename = fullfile(folder, sprintf('100_CH%d.continuous', channels(col)));
    [raw, ts, info] = load_open_ephys_data(filename);
    ts = ts(:);
    if col == 1
        fs = info.header.sampleRate;
        timestamps = ts;
        valid = isfinite(ts);
        adjacent = abs(diff(ts)*fs - 1) < 0.01;
        segStart = find(valid & [true; ~adjacent]);
        segEnd = find(valid & [~adjacent; true]);
        fprintf('Probe: %d continuous timestamp segments.\n',numel(segStart));
        [b,a] = butter(4, [300 3000]/(fs/2), 'bandpass');
        filtered = nan(numel(ts), numel(channels), 'single');
    else
        assert(info.header.sampleRate == fs && isequaln(ts,timestamps), ...
            'Sampling rate or timestamps differ on CH%d.', channels(col));
    end
    for seg = 1:numel(segStart)
        idx = segStart(seg):segEnd(seg);
        if numel(idx) > 3*(max(numel(a),numel(b))-1)
            filtered(idx,col) = single(filtfilt(b,a,double(raw(idx))));
        end
    end
end
clear raw ts
assert(~isempty(segStart),'No finite timestamp segments.');
t = timestamps - timestamps(segStart(1));

% Keep a disk-backed copy of the referenced traces for extracting neighboring
% waveforms later: trace(sampleIndex, column), with column IDs in channels.
n = size(filtered,1);
common_signal = nan(n,1,'single');
bank = matfile(fullfile(out,'probe.mat'),'Writable',true);
bank.trace(n,numel(channels)) = single(0);
for first = 1:100000:n
    rows = first:min(n,first+99999);
    common_signal(rows) = median(filtered(rows,:),2);
    bank.trace(rows,1:numel(channels)) = filtered(rows,:) - common_signal(rows);
end
bank.common_signal = common_signal;
bank.timestamps = timestamps;
bank.channels = channels;
bank.fs = fs;
bank.segStart = segStart;
bank.segEnd = segEnd;
bank.parameters = struct('bandpass_Hz',[300 3000],'bandpass_order',4, ...
    'voltage_multiplier',voltage_multiplier,'artifact_cutoff_uV',artifact_cutoff, ...
    'artifact_padding_s',0.100,'half_window_s',0.001,'grouping_gap_s',0.002);
[~,center] = max(abs(common_signal),[],'omitnan');
centerSegment = find(segStart<=center & segEnd>=center,1);
assert(~isempty(centerSegment) && isfinite(common_signal(center)), ...
    'No valid segment is long enough for filtering.');
zoomRows = max(segStart(centerSegment),center-round(.05*fs)): ...
           min(segEnd(centerSegment),center+round(.05*fs));
summaryRows = zeros(numel(channels),6);
for channelColumn = 1:numel(channels)
    target = channels(channelColumn);
    dest = fullfile(out,sprintf('CH%02d',target));
    mkdir(dest);
    v = double(filtered(:,channelColumn)) - double(common_signal);
    pad = round(0.100*fs);
    artifact = abs(common_signal) > artifact_cutoff | abs(v) > artifact_cutoff;
    halfwin = max(1,round(0.001*fs));
    eligible = false(size(artifact));
    for seg = 1:numel(segStart)
        first = segStart(seg);
        last = segEnd(seg);
        if last-first < 2*halfwin || ~isfinite(v(first))
            continue
        end
        idx = first:last;
        artifact(idx) = movmax(artifact(idx),[pad pad]);
        allowed = ~movmax(artifact(idx),[halfwin halfwin]);
        allowed(1:halfwin) = false;
        allowed(end-halfwin+1:end) = false;
        eligible(idx) = allowed;
    end

    sigma_n = median(abs(v(eligible))) / 0.6745;
    threshold = voltage_multiplier * sigma_n;  % Positive magnitude in uV
    fprintf('Eligible time: %.3f s; noise estimate: %.3f uV.\n', nnz(eligible)/fs,sigma_n);
    if ~isfinite(threshold) || threshold <= 0
        threshold = NaN; % No usable voltage scale: crossings will be empty.
    end
    eventLists = cell(numel(segStart),1);
    segmentIDs = cell(size(eventLists));
    for seg = 1:numel(segStart)
        idx = segStart(seg):segEnd(seg);
        crossings = find(eligible(idx) & v(idx) < -threshold) + segStart(seg)-1;
        if isempty(crossings)
            eventLists{seg} = zeros(0,1);
            segmentIDs{seg} = zeros(0,1);
            continue
        end
        starts = crossings([true; diff(crossings)>round(0.002*fs)]);
        troughs = zeros(size(starts));
        for j = 1:numel(starts)
            first = starts(j)-halfwin;
            [~,offset] = min(v(first:starts(j)+halfwin));
            troughs(j) = first + offset - 1;
        end
        troughs = unique(troughs);
        eventLists{seg} = troughs(eligible(troughs) & v(troughs)<0);
        segmentIDs{seg} = repmat(seg,size(eventLists{seg}));
    end
    aligned_indices = vertcat(eventLists{:});
    spike_segment = vertcat(segmentIDs{:});
    spike_time = t(aligned_indices); % clock relative to first valid sample; resets preserved
    spike_time_in_segment = timestamps(aligned_indices) - timestamps(segStart(spike_segment));
    spike_timestamps = timestamps(aligned_indices);  % original recording clock
    fprintf('CH%d: %d candidates, voltage cutoff -%.2f uV, %.3f s masked.\n', ...
        target,numel(spike_time),threshold,nnz(artifact)/fs);


    % One row per candidate; the same row indexes waveforms and PCA results.
    aligned_indices = aligned_indices(:);
    amplitude_uV = v(aligned_indices);
    recorded_time_s = (aligned_indices-1)/fs;
    events = table(aligned_indices,spike_segment,spike_timestamps,spike_time, ...
        spike_time_in_segment,recorded_time_s,amplitude_uV);
    offsets = -halfwin:halfwin;
    indices = aligned_indices + offsets;
    waveforms = reshape(v(indices),size(indices));
    waveforms_centered = waveforms - mean(waveforms(:,1:halfwin),2);
    pc_features = []; explained = []; coeff = []; C = [];
    cluster_ids = nan(height(events),1);
    if run_clustering && height(events)>=3 && any(var(waveforms_centered,0,1)>0)
        [coeff,score,~,~,explained] = pca(waveforms_centered);
        if size(score,2)>=2
            pc_features = score(:,1:2);
            if size(unique(pc_features,'rows'),1)>=3
                [cluster_ids,C] = kmeans(pc_features,3,'Replicates',5);
            end
        end
    end
    events.cluster_id = cluster_ids;
    validSeconds = nnz(eligible)/fs;
    maskedSeconds = nnz(artifact)/fs;
    % Inclusive sample ranges retain exact detection exposure for later PSTHs.
    edge = diff([false;eligible;false]);
    validRanges = [find(edge==1), find(edge==-1)-1];
    save(fullfile(dest,'candidates.mat'),'target','events','waveforms', ...
        'waveforms_centered','offsets','fs','sigma_n','threshold','validSeconds', ...
        'validRanges','maskedSeconds','pc_features','explained','coeff','C','-v7.3');
    summaryRows(channelColumn,:) = [target,height(events),validSeconds, ...
        height(events)/validSeconds,sigma_n,-threshold];

    f = figure('Visible','off');
    plot(t(zoomRows),[double(filtered(zoomRows,channelColumn)), ...
        double(common_signal(zoomRows)),v(zoomRows)]);
    hold on;
    shown = aligned_indices(aligned_indices>=zoomRows(1) & aligned_indices<=zoomRows(end));
    plot(t(shown),v(shown),'k.');
    xlabel('Recording clock relative to start (s)'); ylabel('Voltage (uV)');
    legend('Before','Probe median','After','Candidates');
    title(sprintf('CH%d around strongest shared deflection',target));
    savePlot(f,dest,'01_reference');

    % Min/max envelope retains brief peaks while keeping full-record plots small.
    f = figure('Visible','off'); hold on;
    for seg = 1:numel(segStart)
        rows = segStart(seg):segEnd(seg);
        width = max(1,ceil(n/4000));
        values = v(rows);
        values(end+1:ceil(numel(values)/width)*width,1) = NaN;
        blocks = reshape(values,width,[]);
        xx = (rows(1)-1+(0:size(blocks,2)-1)*width)/fs;
        xp = [xx;xx;nan(size(xx))];
        yp = [min(blocks,[],1,'omitnan');max(blocks,[],1,'omitnan');nan(size(xx))];
        plot(xp(:),yp(:), ...
            'k','HandleVisibility','off');
    end
    plot(recorded_time_s,amplitude_uV,'r.');
    xlabel('Recorded time (s), gaps excluded'); ylabel('Referenced voltage (uV)');
    title(sprintf('CH%d full trace envelope and %d candidates',target,height(events)));
    savePlot(f,dest,'02_full_trace');

    f = figure('Visible','off'); hold on;
    if ~isempty(aligned_indices)
        footprint = zeros(numel(offsets),numel(channels));
        for other = 1:numel(channels)
            trace = filtered(:,other);
            snippets = reshape(trace(indices),size(indices));
            snippets = snippets - mean(snippets(:,1:halfwin),2);
            footprint(:,other) = median(snippets,1).';
        end
        ms = 1000*offsets/fs;
        plot(ms,footprint,'Color',[.75 .75 .75],'HandleVisibility','off');
        plot(ms,footprint(:,channelColumn),'b','DisplayName','Target before');
        plot(ms,median(waveforms_centered,1),'k--','DisplayName','Target referenced');
        legend('show');
    else
        text(.1,.5,'No retained candidates','Units','normalized');
    end
    xlabel('Time from target trough (ms)'); ylabel('Median voltage (uV)');
    title(sprintf('CH%d events across contacts',target)); savePlot(f,dest,'03_waveforms');

    f = figure('Visible','off');
    if ~isempty(C)
        scatter(pc_features(:,1),pc_features(:,2),10,cluster_ids,'filled'); hold on;
        plot(C(:,1),C(:,2),'kx','MarkerSize',12);
    else
        text(.1,.5,'Clustering unavailable','Units','normalized');
    end
    xlabel('PC1'); ylabel('PC2'); title(sprintf('CH%d candidate clusters',target));
    savePlot(f,dest,'04_clusters');
    f = figure('Visible','off');
    if ~isempty(explained)
        count = min(10,numel(explained));
        plot(1:count,explained(1:count),'-o');
        title(sprintf('CH%d: first two PCs %.1f%%',target,sum(explained(1:min(2,end)))));
    else
        title(sprintf('CH%d: PCA unavailable',target));
    end
    xlabel('Principal component'); ylabel('Variance explained (%)');
    savePlot(f,dest,'05_scree');
end
summary = array2table(summaryRows,'VariableNames',{'Channel','Candidates', ...
    'EligibleSeconds','CandidatesPerSecond','Noise_uV','Cutoff_uV'});
writetable(summary,fullfile(out,'channel_summary.csv'));
disp(summary);
function savePlot(f,dest,name)
    exportgraphics(f,fullfile(dest,[name '.png']),'Resolution',150);
    close(f);
end
