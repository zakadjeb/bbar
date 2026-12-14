function R = bbar_eegEVAL(EEG, varargin)
%BBAR_EEGEVAL Quick visual screening of continuous EEG in microvolts.
%   R = bbar_eegEVAL(EEG)
%   R = bbar_eegEVAL(data, 'fs', 500)
%   R = bbar_eegEVAL(EEG, 'Bandpass', [0.5 80])
%   R = bbar_eegEVAL(EEG, 'Bandpass', [])       % No filtering
%   R = bbar_eegEVAL(EEG, 'Channels', 1:32)    % Select EEG channels
%   R = bbar_eegEVAL(EEG, 'Plot', false)       % Report only
%
% Matrix input must be channels x samples. Requires Signal Processing Toolbox.

p = inputParser;
addParameter(p, 'fs', []);
addParameter(p, 'Channels', []);
addParameter(p, 'Bandpass', [0.1 120]);
addParameter(p, 'PTP', 200);
addParameter(p, 'BridgeCorr', 0.98);
addParameter(p, 'BridgeFraction', 0.5);
addParameter(p, 'Plot', true);
addParameter(p, 'TraceSeconds', 15); % Retained for compatibility
parse(p, varargin{:});
o = p.Results;

if isstruct(EEG)
    x = double(EEG.data);
    fs = EEG.srate;
else
    x = double(EEG);
    fs = o.fs;
end

validateattributes(fs, {'numeric'}, {'scalar','finite','>=',2});
validateattributes(x, {'numeric'}, {'2d','nonempty','real'});
validateattributes(o.PTP, {'numeric'}, {'scalar','positive','finite'});
validateattributes(o.BridgeCorr, {'numeric'}, {'scalar','>',0,'<',1});
validateattributes(o.BridgeFraction, {'numeric'}, {'scalar','>',0,'<=',1});

ch = o.Channels;
if isempty(ch)
    ch = 1:size(x,1);
end
x = x(ch,:);
[nc,ns] = size(x);

labels = arrayfun(@(i) sprintf('Ch%d',i), ch, 'UniformOutput',false);
if isstruct(EEG) && isfield(EEG,'chanlocs') && numel(EEG.chanlocs) >= max(ch)
    labels = {EEG.chanlocs(ch).labels};
end

w = round(fs);
nw = floor(ns/w);
if nw < 2
    error('Provide at least two seconds of continuous EEG.');
end

invalid = any(~isfinite(x),2);
valid = find(~invalid);
if isempty(valid)
    error('All selected channels contain NaN or Inf.');
end

% Check raw flatness before filtering.
rawPTP = nan(nc,nw);
windows = reshape(x(valid,1:nw*w),numel(valid),w,nw);
rawPTP(valid,:) = reshape(max(windows,[],2)-min(windows,[],2), ...
    numel(valid),nw);
flatPct = 100*mean(rawPTP < 0.5,2);
flatPct(invalid) = NaN;

% Optional zero-phase bandpass filter.
y = x;
filterText = 'Unfiltered';
frequencyLimits = [0 fs/2];
if ~isempty(o.Bandpass)
    validateattributes(o.Bandpass, {'numeric'}, ...
        {'vector','numel',2,'positive','finite'});
    band = o.Bandpass(:).';
    if band(1) >= band(2) || band(2) >= fs/2
        error(['Bandpass must satisfy 0 < low < high < fs/2. ' ...
            'Choose a lower upper cutoff or use ''Bandpass'', [].']);
    end
    [z,poles,k] = butter(2,band/(fs/2),'bandpass');
    [sos,g] = zp2sos(z,poles,k);
    y(valid,:) = filtfilt(sos,g,(x(valid,:)-mean(x(valid,:),2)).').';
    filterText = sprintf('%g–%g Hz',band);
    frequencyLimits = band;
end

windows = reshape(y(valid,1:nw*w),numel(valid),w,nw);
ptp = nan(nc,nw);
ptp(valid,:) = reshape(max(windows,[],2)-min(windows,[],2), ...
    numel(valid),nw);
largePct = 100*mean(ptp > o.PTP,2);
largePct(invalid) = NaN;

% Correlation and channel-difference variance in approximately 1 s windows.
% Consistently high positive correlation flags a possible bridge.
cw = nan(nc,nc,nw);
ed = cw;
for t = 1:nw
    samples = (t-1)*w+(1:w);
    a = y(valid,samples).';
    cv = cov(a,1);
    v = diag(cv);
    c = cv./sqrt(v*v.');
    d = max(0,v+v.'-2*cv);
    unusable = rawPTP(valid,t)<0.5 | ptp(valid,t)<0.5 | v<=eps;
    c(unusable,:) = NaN;
    c(:,unusable) = NaN;
    d(unusable,:) = NaN;
    d(:,unusable) = NaN;
    cw(valid,valid,t) = c;
    ed(valid,valid,t) = d;
end

C = median(cw,3,'omitnan');
ED = median(ed,3,'omitnan');
validWindows = sum(isfinite(cw),3);
coverage = validWindows/nw;
fraction = sum(cw >= o.BridgeCorr,3)./validWindows;
suspect = fraction >= o.BridgeFraction & coverage >= 0.5;
suspect(1:nc+1:end) = false;

[i,j] = find(triu(suspect,1));
idx = sub2ind([nc nc],i,j);
R.pairs = table(reshape(labels(i),[],1),reshape(labels(j),[],1), ...
    C(idx),ED(idx),100*fraction(idx),100*coverage(idx), ...
    'VariableNames',{'Channel1','Channel2','MedianCorrelation', ...
    'DifferenceVariance_uV2','HighCorrelation_pct','ValidWindows_pct'});

R.channels = table(labels(:),invalid,flatPct,largePct, ...
    'VariableNames',{'Channel','InvalidData','Flat_pct','LargeAmplitude_pct'});
R.correlation = C;
R.differenceVariance = ED;
R.highCorrelationFraction = fraction;
R.validPairFraction = coverage;
R.options = o;
R.filter = filterText;

% Event counts and recording statistics.
eventTypes = strings(0,1);
eventCount = NaN;
if isstruct(EEG)
    eventCount = 0;
    if isfield(EEG,'event') && ~isempty(EEG.event)
        eventCount = numel(EEG.event);
        eventTypes = repmat("(unspecified)",eventCount,1);
        if isfield(EEG.event,'type')
            for e = 1:eventCount
                value = EEG.event(e).type;
                if ~isempty(value)
                    eventTypes(e) = strjoin(string(value(:)),", ");
                end
            end
        end
    end
end

[types,~,groups] = unique(eventTypes);
counts = zeros(numel(types),1);
if ~isempty(groups)
    counts = accumarray(groups,1,[numel(types),1]);
end
R.events = table(types,counts,'VariableNames',{'Type','Count'});

values = ptp(isfinite(ptp));
large = ptp > o.PTP;
anyLarge = any(large(valid,:),1);
R.statistics = struct( ...
    'Duration_s',ns/fs, ...
    'SamplesPerChannel',ns, ...
    'SamplingRate_Hz',fs, ...
    'SelectedChannels',nc, ...
    'InvalidChannels',nnz(invalid), ...
    'EventCount',eventCount, ...
    'WindowDuration_s',w/fs, ...
    'WindowsPerChannel',nw, ...
    'AnalysedDuration_s',nw*w/fs, ...
    'UnusedTail_s',(ns-nw*w)/fs, ...
    'ValidChannelWindows',numel(values), ...
    'MedianPTP_uV',median(values), ...
    'MaximumPTP_uV',max(values), ...
    'PTPThreshold_uV',o.PTP, ...
    'LargeChannelWindows',nnz(large), ...
    'LargeChannelWindows_pct',100*nnz(large)/numel(values), ...
    'SecondsWithAnyLargeChannel',nnz(anyLarge)*w/fs, ...
    'FlatRawChannelWindows',nnz(rawPTP < 0.5), ...
    'PossibleBridgePairs',numel(i));

ratings = [grade(100*mean(invalid),0,0); ...
    grade(max(flatPct(valid)),1,10); ...
    grade(max(largePct(valid)),1,10); ...
    "Review"; "Good"];
if ~isempty(i)
    ratings(5) = "Check";
end
comments = ["Channels containing NaN or Inf: " + nnz(invalid); ...
    "Worst channel flat time (%), raw: " + max(flatPct(valid)); ...
    "Worst channel large-amplitude time (%): " + max(largePct(valid)); ...
    "Inspect the spectrum for mains peaks and broad excess power."; ...
    "Possible bridge pairs: " + numel(i)];
R.review = table(ratings,comments,'VariableNames',{'Rating','Comment'}, ...
    'RowNames',{'InvalidData','Flatness','Amplitude','Spectrum','Bridging'});

fprintf('\nEEG first look: %d channels, %.1f min (%s)\n',nc,ns/fs/60,filterText);
disp(R.review);
if ~isempty(i)
    disp(R.pairs);
end
if ~o.Plot
    return;
end

% One 600 x 300 pixel figure with four linear-scale panels.
fig = figure('Name','EEG first look','Color','w','Units','pixels', ...
    'Position',[200 200 600 300]);
tl = tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');

% 1. PSD with the fitted 1/f background removed.
ax = nexttile(tl);
hold(ax,'on');

signal = y(valid,:) - mean(y(valid,:),2);
win = min(round(4*fs),ns);
[P,freq] = pwelch(signal.',hamming(win),floor(win/2),win,fs);

% Keep the original PSD summary in the report.
R.psd = table(freq,mean(P,2),std(P,0,2), ...
    'VariableNames',{'Frequency_Hz','Mean_PSD','SD_PSD'});

inView = freq > 0 & freq >= frequencyLimits(1) ...
    & freq <= frequencyLimits(2);

% Stay inside the analysis passband. Exclude the candidate peak region
% when fitting the background, so alpha and theta do not pull up the fit.
fitMask = inView & freq >= 2 & freq <= 40 ...
    & ~(freq >= 4 & freq <= 14);

nValid = numel(valid);
slope = nan(nValid,1);
excessPct = nan(size(P));

for c = 1:nValid
    usable = isfinite(P(:,c)) & P(:,c) > 0;
    fitBins = fitMask & usable;
    if nnz(fitBins) < 6
        continue;
    end

    coefficients = polyfit(log10(freq(fitBins)),log10(P(fitBins,c)),1);
    slope(c) = coefficients(1);

    % Only interpret the correction within the nominal fitting range.
    showBins = inView & freq >= 2 & freq <= 40 & usable;
    background = 10.^polyval(coefficients,log10(freq(showBins)));
    excessPct(showBins,c) = 100*(P(showBins,c)./background - 1);
end

% Find the strongest bin in each band. Assign 8 Hz to alpha only.
bandMasks = {freq >= 4 & freq < 8, freq >= 8 & freq <= 13};
peakHz = nan(nValid,2);
peakPct = nan(nValid,2);

for b = 1:2
    for c = 1:nValid
        bins = find(bandMasks{b} & isfinite(excessPct(:,c)));
        if ~isempty(bins)
            [peakPct(c,b),k] = max(excessPct(bins,c));
            peakHz(c,b) = freq(bins(k));
        end
    end
end

R.spectralPeaks = table(reshape(ch(valid),[],1), ...
    reshape(labels(valid),[],1), ...
    slope,peakHz(:,1),peakPct(:,1),peakHz(:,2),peakPct(:,2), ...
    'VariableNames',{'ChannelIndex','Channel','Slope', ...
    'ThetaHz','ThetaExcess_pct','AlphaHz','AlphaExcess_pct'});

% Group channels by their leading letters.
% Strip a trailing midline Z so FCz joins FC and Cz joins C.
prefix = strings(nValid,1);

for c = 1:nValid
    label = upper(strtrim(string(labels{valid(c)})));
    letters = regexp(char(label),'^[A-Z]+','match','once');

    if isempty(letters)
        prefix(c) = "OTHER";
    else
        prefix(c) = regexprep(string(letters),'Z$','');
        if strlength(prefix(c)) == 0
            prefix(c) = string(letters);
        end
    end
end

groupNames = unique(prefix,'stable');
nGroups = numel(groupNames);
colors = lines(nGroups);

% Use corrected spectra where a background fit was available.
% Otherwise, display the original group PSDs.
useCorrected = any(isfinite(excessPct(:)));
if useCorrected
    spectra = excessPct;
    ylabel(ax,'Above 1/f (%)');
    title(ax,'Group spectra above 1/f');
else
    spectra = P;
    ylabel(ax,'PSD (\muV^2/Hz)');
    title(ax,'Group PSDs');
end

groupMean = nan(numel(freq),nGroups);
groupSD = nan(numel(freq),nGroups);
groupChannels = cell(nGroups,1);
usedChannels = cell(nGroups,1);

for g = 1:nGroups
    members = find(prefix == groupNames(g));
    groupChannels{g} = reshape(labels(valid(members)),[],1);

    % Exclude channels with no usable spectrum from this group mean.
    usableMembers = members(any(isfinite(spectra(:,members)),1));
    usedChannels{g} = reshape(labels(valid(usableMembers)),[],1);

    if isempty(usableMembers)
        continue;
    end

    groupMean(:,g) = mean(spectra(:,usableMembers),2,'omitnan');
    groupSD(:,g) = std(spectra(:,usableMembers),0,2,'omitnan');

    Lower = groupMean(:,g)-groupSD(:,g);
    Upper = groupMean(:,g)+groupSD(:,g);
    if ~useCorrected
        Lower = max(0,Lower);
    end

    show = isfinite(groupMean(:,g)) & isfinite(groupSD(:,g));
    fGroup = freq(show);

    fill(ax,[fGroup; flipud(fGroup)], ...
        [Lower(show); flipud(Upper(show))],colors(g,:), ...
        'FaceAlpha',0.12,'EdgeColor','none', ...
        'HandleVisibility','off');

    plot(ax,freq,groupMean(:,g), ...
        'Color',colors(g,:),'LineWidth',1.4, ...
        'DisplayName',sprintf('%s (n=%d)', ...
        char(groupNames(g)),numel(usableMembers)));
end

if useCorrected
    yline(ax,0,'k-','HandleVisibility','off');
    for edge = [4 8 13]
        if edge >= frequencyLimits(1) && edge <= frequencyLimits(2)
            xline(ax,edge,':','HandleVisibility','off');
        end
    end
end

xlim(ax,[0 40]);
set(ax,'XScale','linear','YScale','linear');
xlabel(ax,'Frequency (Hz)');
grid(ax,'on');
% legend(ax,'Location','best','Interpreter','none','FontSize',6);

% Return group membership and spectra.
R.psdGroups.Names = groupNames;
R.psdGroups.Channels = groupChannels;
R.psdGroups.UsedChannels = usedChannels;
R.psdGroups.Frequency_Hz = freq;
R.psdGroups.Mean = groupMean;
R.psdGroups.SD = groupSD;
R.psdGroups.AperiodicCorrected = useCorrected;

% 2. Median channel correlation, with possible bridges marked.
ticks = 1:max(1,ceil(nc/8)):nc;
ax = nexttile(tl);
plotCorrelation = C;
plotCorrelation(1:nc+1:end) = NaN;
h = imagesc(ax,plotCorrelation,[-1 1]);
set(h,'AlphaData',isfinite(plotCorrelation));
axis(ax,'image');
hold(ax,'on');
colorbar(ax);
[rows,cols] = find(suspect);
plot(ax,cols,rows,'ks','MarkerSize',5);
set(ax,'XTick',ticks,'YTick',ticks,'XTickLabel',labels(ticks), ...
    'YTickLabel',labels(ticks),'XTickLabelRotation',45, ...
    'TickLabelInterpreter','none');
title(ax,'Cross-coupling (squares: possible bridges)');

% 3. Median peak-to-peak amplitude per channel.
ax = nexttile(tl);
bar(ax,median(ptp,2,'omitnan'));
hold(ax,'on');
yline(ax,o.PTP,'r--');
set(ax,'XTick',ticks,'XTickLabel',labels(ticks), ...
    'XTickLabelRotation',45,'TickLabelInterpreter','none');
ylabel(ax,'Peak-to-peak (\muV)');
title(ax,'Median amplitude by channel');
grid(ax,'on');

% 4. Peak-to-peak amplitude distribution across channel-windows.
ax = nexttile(tl);
histogram(ax,values,30);
hold(ax,'on');
xline(ax,o.PTP,'r--');
xlabel(ax,'Peak-to-peak (\muV)');
ylabel(ax,'Channel-windows');
title(ax,'Amplitude distribution');
grid(ax,'on');
end

function rating = grade(value,good,ok)
if value <= good
    rating = "Good";
elseif value <= ok
    rating = "OK";
else
    rating = "Bad";
end
end