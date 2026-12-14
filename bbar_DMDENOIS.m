
function [EEG, EEGnoise, fig] = bbar_DMDENOIS(EEG, opt)
% BBAR_DMDENOIS  Training-free EEG denoising using SENSAI Dynamics only.
% Adapted from DMDSENSAI.m (Zakaria Djebbara, BBAR).
%
%   EEGclean = bbar_DMDENOIS(EEG);
%   [EEGclean, EEGnoise] = bbar_DMDENOIS(EEG, opt);
%   [EEGclean, EEGnoise, fig] = bbar_DMDENOIS(EEG, opt);
%
% Input: continuous EEGLAB EEG structure, before ICA.
% Both outputs are EEGLAB structures in common-average reference, with
% unchanged channels, samples, sampling rate and event timing. Their data
% sum to the common-average-referenced input, not necessarily the raw input.
% The noise output is the estimated removed signal (not known artifact GT).
%
% Optional settings (defaults match the original SENSAI Dynamics model):
%   opt.windowLength = 180;     % seconds
%   opt.overlap      = 0.5;     % fraction
%   opt.stacking     = 1;       % delay-embedding blocks
%   opt.delay        = 1;       % samples; only used for stacking > 1
%   opt.rank         = 'auto';  % rank of average-referenced recording
%   opt.leadfieldFile = '';     % explicit path to LeadfieldModel.mat
%   opt.visualize    = false;   % defaults to true if third output requested
%   opt.verbose      = true;
%
% Uses the original bbar_dmd if available on the MATLAB path. Otherwise,
% uses the local standard exact-DMD implementation (a warning is issued).
% The leadfield is loaded from LeadfieldModel.mat or constructed from the
% original FieldTrip templates if no saved model is found.
% No ground truth, JR, GEDAI, flexible models or supervised training.

if nargin < 2 || isempty(opt), opt = struct(); end
assert(isstruct(opt) && isscalar(opt),'opt must be a scalar struct.');
defaults = struct('windowLength',180,'overlap',0.5,'stacking',1,'delay',1,...
    'rank','auto','leadfieldFile','','visualize',nargout>=3,'verbose',true);
names = fieldnames(defaults);
assert(all(ismember(fieldnames(opt),names)),'Unrecognized DMDENOIS option.');
for k = 1:numel(names)
    if ~isfield(opt,names{k}), opt.(names{k}) = defaults.(names{k}); end
end
validateattributes(opt.windowLength,{'numeric'},{'real','scalar','finite','positive'});
validateattributes(opt.overlap,{'numeric'},{'real','scalar','>=',0,'<',1});
validateattributes(opt.stacking,{'numeric'},{'real','scalar','integer','positive','finite'});
validateattributes(opt.delay,{'numeric'},{'real','scalar','integer','positive','finite'});
validateattributes(opt.visualize,{'logical','numeric'},{'scalar','binary'});
validateattributes(opt.verbose,{'logical','numeric'},{'scalar','binary'});
assert(isstruct(EEG) && isfield(EEG,'data') && isfield(EEG,'srate') && ...
    isfield(EEG,'chanlocs') && isfield(EEG,'trials'),'Expected an EEGLAB EEG structure.');
assert(EEG.trials==1 && ismatrix(EEG.data),'DMDENOIS requires continuous EEG.');
validateattributes(EEG.data,{'numeric'},{'real','finite','nonempty','2d'});
validateattributes(EEG.srate,{'numeric'},{'real','scalar','finite','positive'});
[nChan,nSamples] = size(EEG.data);
assert(nChan>=4 && nSamples>=2,'At least four channels and two samples are required.');
labels = string({EEG.chanlocs.labels})';
assert(numel(labels)==nChan && numel(unique(lower(labels)))==nChan && ...
    all(strlength(labels)>0),'Each EEG channel requires a unique label.');

% Use the same common-average reference and anatomical subspace as the study.
P = eye(nChan)-ones(nChan)/nChan;
Uref = leadfieldSubspace(labels,P,opt.leadfieldFile);
X = P*double(EEG.data);
fs = double(EEG.srate);
stacking = opt.stacking;
delay = opt.delay;
if strcmpi(string(opt.rank),'auto')
    r = rank(X);
else
    validateattributes(opt.rank,{'numeric'},{'scalar','integer','positive','finite'});
    r = opt.rank;
end
useBBAR = exist('bbar_dmd','file')~=0;
if ~useBBAR
    warning('bbar_DMDENOIS:ExactDMDFallback', ...
        'bbar_dmd not found. Using local exact DMD; benchmark equivalence is not guaranteed.');
end

% Cover the entire recording, including the final samples and short recordings.
% Unlike the exploratory study, do not subsample windows via maxWindows.
win = min(nSamples,max(2,round(opt.windowLength*fs)));
nCols = win-(stacking-1)*delay;
assert(nCols>=2 && (stacking==1 || delay<=nCols), ...
    'Window is too short for the specified stacking/delay.');
hop = max(1,round(win*(1-opt.overlap)));
starts = unique([1:hop:nSamples-win+1,nSamples-win+1],'stable');
nWindows = numel(starts);
% Positive, smooth overlap-add taper: normalization prevents edge attenuation.
taper = sin(pi*((0:win-1)+0.5)/win).^2;
Xclean = zeros(nChan,nSamples);
coverage = zeros(1,nSamples);

% Keep only lightweight, ground-truth-independent diagnostics.
thresholds = 0.05:0.05:0.95;
D = nan(nWindows,7); % threshold, SENSAI, raw SSI, clean SSI, noise SSI, Es, En
nModes = zeros(nWindows,1);
fallback = false(nWindows,1);
tStart = tic;
for w = 1:nWindows
    samples = starts(w)+(0:win-1);
    Xwin = X(:,samples);
    mu = mean(Xwin,2);
    Z = Xwin-mu; % original benchmark fits DMD to temporally centered EEG
    if r==0 || ~any(Z(:))
        Y = Z;
        fallback(w) = true;
    else
        H = hankelEmbed(Z,stacking,delay);
        [phi,omega,lambda] = fitDMD(H,fs,r,useBBAR);
        if isempty(lambda)
            Y = Z;
            fallback(w) = true;
        else
            [groups,groupIndex,growth] = groupDMDModes(lambda,omega);
            nModes(w) = numel(groups);
            W = pinv(phi);
            compact = stacking==1;
            if compact
                % Exact time-axis compression: preserves all covariance and
                % energy terms of the already centered data. Do NOT recenter.
                [~,T] = qr(Z.',0);
                Xscore = T.';
                aScore = W*Xscore;
            else
                Xscore = Z;
                aScore = W*H;
            end
            [g,D(w,:),fallback(w)] = selectDynamics(phi,aScore,groupIndex,...
                growth,Xscore,P,Uref,stacking,delay,compact,thresholds);
            % Reconstruct the selected full-resolution signal only once.
            if compact
                Y = real(phi*((W*H).*g(groupIndex)));
            else
                Y = inverseHankel(real(phi*(aScore.*g(groupIndex))),nChan,stacking,delay);
            end
            Y = P*Y;
        end
    end
    % Restore window means; the original benchmark did not evaluate DC.
    % This avoids an additional, unintended high-pass operation.
    Xclean(:,samples) = Xclean(:,samples)+(Y+mu).*taper;
    coverage(samples) = coverage(samples)+taper;
    if opt.verbose
        fprintf('DMDENOIS %d/%d | modes %d | SENSAI %.3f\n',w,nWindows,nModes(w),D(w,2));
    end
end
assert(all(coverage>0),'Internal error: uncovered EEG samples.');
Xclean = Xclean./coverage;
assert(all(isfinite(Xclean(:))),'DMD reconstruction contains non-finite samples.');
Xnoise = X-Xclean;

% Preserve continuous EEG metadata, but invalidate any pre-existing ICA.
EEG.data = Xclean;
EEG.ref = 'average';
EEG.nbchan = nChan;
EEG.pnts = nSamples;
for name = {'icaact','icaweights','icasphere','icawinv','icachansind','specdata','specicaact'}
    if isfield(EEG,name{1}), EEG.(name{1}) = []; end
end
if isfield(EEG,'dipfit') && isstruct(EEG.dipfit) && isfield(EEG.dipfit,'model')
    EEG.dipfit.model = [];
end
if ~isfield(EEG,'etc') || ~isstruct(EEG.etc), EEG.etc = struct(); end
if isfield(EEG.etc,'ic_classification'), EEG.etc = rmfield(EEG.etc,'ic_classification'); end
EEG.etc.DMDENOIS = struct('method','SENSAI Dynamics','settings',opt,'rank',r,...
    'starts',starts,'windowSamples',win,'nModes',nModes,'fallback',fallback,...
    'threshold',D(:,1),'SENSAI',D(:,2),'SSIraw',D(:,3),'SSSI',D(:,4),'NSSI',D(:,5),...
    'retainedEnergy',D(:,6),'removedEnergy',D(:,7),'runtimeSeconds',toc(tStart));
if nargout>=2
    EEGnoise = EEG;
    EEGnoise.data = Xnoise;
    if isfield(EEGnoise,'setname'), EEGnoise.setname = [char(EEGnoise.setname) ' - DMDENOIS removed']; end
end

% This plot reports observed-data diagnostics, not GT recovery or suppression.
fig = [];
if opt.visualize
    time = ((starts-1)+(win-1)/2)/fs/60;
    fig = figure('Color','w','Name','DMDENOIS - SENSAI Dynamics');
    tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
    nexttile; plot(time,D(:,1),'.-'); ylim([0 1]); title('Selected threshold');
    xlabel('Time (min)'); ylabel('Percentile threshold'); grid on; box off;
    nexttile; plot(time,D(:,2),'.-'); ylim([-1 1]); title('SENSAI');
    xlabel('Time (min)'); ylabel('SSSI - NSSI'); grid on; box off;
    nexttile; plot(time,D(:,3:5),'.-'); ylim([0 1]);
    legend('Input','Retained','Removed','Location','best'); title('Subspace similarity');
    xlabel('Time (min)'); ylabel('SSI'); grid on; box off;
    nexttile; plot(time,100*D(:,6:7),'.-');
    legend('Retained','Removed','Location','best'); title('Window energy ratios');
    xlabel('Time (min)'); ylabel('% of centered input energy'); grid on; box off;
    sgtitle('DMDENOIS | SENSAI Dynamics (no ground truth)');
end
end

function Uref = leadfieldSubspace(labels,P,filename)
% Reuse the saved model when possible; otherwise generate the same BEM prior.
assert(ischar(filename) || (isstring(filename) && isscalar(filename)), ...
    'leadfieldFile must be a filename.');
filename = char(filename);
if isempty(filename)
    filename = which('LeadfieldModel.mat');
    if isempty(filename)
        candidate = fullfile(fileparts(mfilename('fullpath')),'LeadfieldModel.mat');
        if isfile(candidate), filename = candidate; end
    end
else
    assert(exist(filename,'file')~=0,'Specified leadfield file not found: %s',filename);
end
persistent cachedLabels cachedUref
if ~isempty(filename)
    LF = load(filename,'L','labels');
    assert(isfield(LF,'L') && isfield(LF,'labels'),'Leadfield file must contain L and labels.');
    L = LF.L;
    modelLabels = string(LF.labels(:));
else
    if isequal(lower(labels),cachedLabels) && ~isempty(cachedUref)
        Uref = cachedUref; return
    end
    assert(exist('ft_prepare_leadfield','file')~=0 && exist('ft_version','file')~=0,...
        'Provide opt.leadfieldFile or initialize FieldTrip (ft_defaults).');
    [~,ftPath] = ft_version;
    headmodel = ft_read_headmodel(fullfile(ftPath,'template','headmodel','standard_bem.mat'));
    elec = ft_read_sens(fullfile(ftPath,'template','electrode','standard_1005.elc'));
    tmp = load(fullfile(ftPath,'template','sourcemodel','standard_sourcemodel3d10mm.mat'));
    [found,idx] = ismember(lower(labels),lower(string(elec.label(:))));
    assert(all(found),'Some EEG labels are missing from the FieldTrip template.');
    cfg = struct();
    cfg.elec = ft_convert_units(elec,'mm');
    cfg.headmodel = ft_convert_units(headmodel,'mm');
    cfg.sourcemodel = ft_convert_units(tmp.sourcemodel,'mm');
    cfg.channel = elec.label(idx);
    cfg.reducerank = 3;
    cfg.normalize = 'no';
    LF = ft_prepare_leadfield(cfg);
    L = cat(2,LF.leadfield{LF.inside});
    modelLabels = string(LF.label(:));
end
[found,idx] = ismember(lower(labels),lower(modelLabels));
assert(all(found) && numel(modelLabels)==numel(labels) && ...
    numel(unique(idx))==numel(labels) && size(L,1)==numel(modelLabels), ...
    'Leadfield and EEG channel sets do not match. Generate a matching leadfield.');
L = double(L(idx,:));
assert(mod(size(L,2),3)==0,'Expected three orientations per source location.');
invalid = any(reshape(any(~isfinite(L),1),3,[]),1);
L = P*L(:,repelem(~invalid,3));
C = L*L';
assert(all(isfinite(C(:))) && trace(C)>0,'Invalid leadfield covariance.');
C = C/trace(C);
[U,d] = eig((C+C')/2,'vector');
[d,idx] = sort(d,'descend');
assert(d(3)>d(1)*1e-10,'Leadfield covariance has insufficient rank.');
Uref = U(:,idx(1:3));
if isempty(filename)
    cachedLabels = lower(labels);
    cachedUref = Uref;
end
end

function H = hankelEmbed(X,stacking,delay)
if stacking==1, H = X; return; end
[nChan,nSamples] = size(X);
nCols = nSamples-(stacking-1)*delay;
H = zeros(nChan*stacking,nCols);
for k = 1:stacking
    H((k-1)*nChan+(1:nChan),:) = X(:,(k-1)*delay+(1:nCols));
end
end

function X = inverseHankel(H,nChan,stacking,delay)
if stacking==1, X = H; return; end
nCols = size(H,2);
nSamples = nCols+(stacking-1)*delay;
X = zeros(nChan,nSamples);
count = zeros(1,nSamples);
for k = 1:stacking
    cols = (k-1)*delay+(1:nCols);
    X(:,cols) = X(:,cols)+H((k-1)*nChan+(1:nChan),:);
    count(cols) = count(cols)+1;
end
X = X./count;
end

function [phi,omega,lambda] = fitDMD(H,fs,r,useBBAR)
X1 = H(:,1:end-1);
X2 = H(:,2:end);
r = min([r,size(X1)]);
if useBBAR
    % Preserve the exact DMD backend used in the original benchmark.
    [phi,omega,lambda] = bbar_dmd(X1,X2,r,1/fs);
else
    % Standard exact DMD, self-contained fallback (not verified equivalent
    % to the user's external bbar_dmd implementation).
    [U,S,V] = svd(X1,'econ');
    s = diag(S);
    r = min(r,nnz(s>max(size(X1))*eps(max(s))));
    if r==0, phi = []; omega = []; lambda = []; return; end
    U = U(:,1:r); V = V(:,1:r); S = S(1:r,1:r);
    F = (X2*V)/S;
    [B,lambda] = eig(U'*F,'vector');
    phi = F*B;
    omega = log(complex(lambda))*fs;
end
lambda = lambda(:); omega = omega(:);
assert(size(phi,2)==numel(lambda) && numel(omega)==numel(lambda) && ...
    all(isfinite(phi(:))) && all(isfinite(lambda)), 'Invalid DMD decomposition.');
end

function [groups,groupIndex,growth] = groupDMDModes(lambda,omega)
% One common real-valued retention weight per conjugate pair.
available = true(numel(lambda),1);
groups = cell(numel(lambda),1);
groupIndex = zeros(numel(lambda),1);
growth = nan(numel(lambda),1);
nGroups = 0;
for i = 1:numel(lambda)
    if ~available(i), continue; end
    available(i) = false;
    group = i;
    if imag(lambda(i))~=0
        candidates = find(available);
        assert(~isempty(candidates),'Missing conjugate DMD mode.');
        [distance,j] = min(abs(lambda(candidates)-conj(lambda(i))));
        j = candidates(j);
        assert(distance<=1e-8*max(1,abs(lambda(i))),'Missing conjugate DMD mode.');
        group = [i j];
        available(j) = false;
    end
    nGroups = nGroups+1;
    groups{nGroups} = group;
    groupIndex(group) = nGroups;
    [~,j] = max(imag(lambda(group)));
    growth(nGroups) = real(omega(group(j)));
end
groups = groups(1:nGroups);
growth = growth(1:nGroups);
assert(~any(isnan(growth)),'Invalid DMD growth rates.');
end

function [g,diagnostic,fallback] = selectDynamics(phi,a,groupIndex,growth,X,P,Uref,stacking,delay,compact,thresholds)
% Original monotonic percentile-ranked instability and SENSAI search.
% Tied ranks implemented directly to avoid a Statistics Toolbox dependency.
[~,~,j] = unique(abs(growth(:)));
counts = accumarray(j,1);
q = (cumsum(counts)-0.5*counts)/numel(growth);
q = q(j);
W = 1./(1+exp((q-thresholds)/0.1));
Xref = P*X;
Etotal = norm(Xref,'fro')^2;
rawSSI = subspaceSimilarity(Xref,Uref,compact);
g = ones(numel(growth),1);
fallback = true;
diagnostic = [NaN NaN rawSSI NaN NaN NaN NaN];
best = -Inf;
if Etotal<=0, return; end
for k = 1:numel(thresholds)
    weights = W(:,k);
    Xs = real(phi*(a.*weights(groupIndex)));
    if ~compact, Xs = inverseHankel(Xs,size(X,1),stacking,delay); end
    Xs = P*Xs;
    Xn = Xref-Xs;
    Es = norm(Xs,'fro')^2/Etotal;
    En = norm(Xn,'fro')^2/Etotal;
    if Es<0.05 || Es>1 || En<0.01, continue; end % unchanged safeguards
    SSSI = subspaceSimilarity(Xs,Uref,compact);
    NSSI = subspaceSimilarity(Xn,Uref,compact);
    score = SSSI-NSSI;
    if isfinite(score) && score>best
        best = score;
        g = weights;
        diagnostic = [thresholds(k) score rawSSI SSSI NSSI Es En];
        fallback = false;
    end
end
% If no candidate is admissible, retain all DMD modes, as in the study.
end

function s = subspaceSimilarity(X,Uref,compact)
if ~compact, X = X-mean(X,2); end
C = X*X';
[U,d] = eig((C+C')/2,'vector');
[d,idx] = sort(d,'descend');
p = size(Uref,2);
s = NaN;
if d(1)<=0 || nnz(d>d(1)*1e-10)<p, return; end
s = prod(min(max(svd(Uref'*U(:,idx(1:p))),0),1));
end


