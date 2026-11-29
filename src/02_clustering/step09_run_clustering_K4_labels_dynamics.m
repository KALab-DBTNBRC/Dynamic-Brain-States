%% ======================= Brain State Pipeline (Medoid) =======================
% This code assumes that the consensus code is already done, and we choose K=4.
% Input:  all_subjects_twins.mat with variable 'all_subjects' (frames x nodes)
% Output: medoid labels/centroids, per-subject labels, FO/MDT/AR/TPM.

clear; clc;

%% --- Data Loading---
disp('Loading X from all_subjects_twins.mat ...');
S = load('all_subjects_twins64.mat');
X = double(S.all_subjects);   % [TotalFrames x nNodes]
clear S;
[total_frames, nNodes] = size(X);
disp(['Loaded X: ', num2str(total_frames), ' frames × ', num2str(nNodes), ' nodes']);

%% --- Current Settings (this section needs to be EDITED as needed, mainly the 'k', and 'distance') ---
K        = 4;                 % fixed from consensus
nRuns    = 10;                % number of independent partitions
seeds    = 1001:(1000+nRuns); % reproducible seeds
replicates = 30;              % k-means internal random starts
maxIter    = 1000;
distance   = 'correlation';   % CAP-friendly
num_subjects = 240;           % total subjects concatenated in X
TR_sec      = 0.72;              % TR (seconds)
output_dir  = fullfile(pwd, 'neuroimaging_labels');  % per-subject labels

%% --- Final clustering repeated 10× (fixed K) ---
IDX_all = cell(nRuns,1);
C_all   = cell(nRuns,1);
disp('Running k-means 10× with different seeds ...');
for r = 1:nRuns
    rng(seeds(r), 'twister');
    [IDX_all{r}, C_all{r}] = kmeans(X, K, ...
        'Distance', distance, 'Replicates', replicates, 'MaxIter', maxIter, 'Start','uniform'); % some paprmeters are changed from default to match CAP_consensusClsuering_efficient.m' settings. 
end

%% ========================== AMI Helper Function =============================
function ami = adjusted_mutual_information(labels1, labels2)
% Adjusted Mutual Information between two cluster labelings (vectors).
% Compact heuristic normalization (sufficient for stability comparisons).
labels1 = labels1(:); labels2 = labels2(:);
if numel(labels1) ~= numel(labels2), error('Label vectors must match.'); end
u = unique(labels1)'; v = unique(labels2)'; N = numel(labels1);
% Contingency
cont = zeros(numel(u), numel(v));
for i = 1:numel(u)
    for j = 1:numel(v)
        cont(i,j) = sum(labels1==u(i) & labels2==v(j));
    end
end
ai = sum(cont,2); bj = sum(cont,1);
px = ai / N; py = bj / N; pij = cont / N;

% Entropies
Hx = -sum(px .* log(max(px, eps)));
Hy = -sum(py .* log(max(py, eps)));

% Mutual Information
MI = 0;
for i = 1:numel(u)
    for j = 1:numel(v)
        if cont(i,j) > 0
            MI = MI + pij(i,j) * log( pij(i,j) / (px(i)*py(j)) );
        end
    end
end

% Heuristic expectation EMI
EMI = 0;
for i = 1:numel(u)
    for j = 1:numel(v)
        pij_exp = px(i) * py(j);
        if pij_exp > 0
            EMI = EMI + pij_exp * log(pij_exp);
        end
    end
end
EMI = -(Hx + Hy) + EMI;         % heuristic adjustment
den = max(Hx, Hy) - EMI;
if den <= 0
    ami = 0;
else
    ami = (MI - EMI) / den;
end
end


%% --- AMI matrix and medoid selection ---
disp('Computing AMI across partitions ...');
AMI = zeros(nRuns, nRuns);
for i = 1:nRuns
    for j = i+1:nRuns
        AMI(i,j) = adjusted_mutual_information(IDX_all{i}, IDX_all{j});
        AMI(j,i) = AMI(i,j);
    end
end
meanAMI_per_run = arrayfun(@(i) mean(AMI(i, setdiff(1:nRuns, i))), 1:nRuns);
[~, medoid_idx] = max(meanAMI_per_run);
meanAMI = mean(AMI(triu(true(nRuns),1)));
sdAMI   = std( AMI(triu(true(nRuns),1)) );
fprintf('AMI across runs: mean=%.3f, SD=%.3f; medoid run = %d (seed=%d)\n', ...
    meanAMI, sdAMI, medoid_idx, seeds(medoid_idx));

%% --- Final labels/centroids from the medoid partition ---
idx = IDX_all{medoid_idx};           % (TotalFrames x 1)
C   = zeros(K, nNodes);              % (K x nNodes)
for st = 1:K
    C(st,:) = mean(X(idx==st, :), 1);
end

save('BrainStates_MedoidPartition.mat', 'idx', 'C', 'AMI', 'meanAMI_per_run', ...
     'meanAMI', 'sdAMI', 'seeds', 'K', 'distance', 'replicates', 'maxIter', '-v7.3');
disp('Saved BrainStates_MedoidPartition.mat');

%% --- Split labels back to subjects (assumes equal frames per subject) ---
frames_per_subj = total_frames / num_subjects;
if abs(frames_per_subj - round(frames_per_subj)) > eps
    error('Total frames not divisible by num_subjects. Handle variable lengths before splitting.');
end
frames_per_subj = round(frames_per_subj);

if ~exist(output_dir, 'dir'), mkdir(output_dir); end
labels_per_subject = cell(num_subjects,1);
for s = 1:num_subjects
    a = (s-1)*frames_per_subj + 1;
    b = s*frames_per_subj;
    labels_per_subject{s} = idx(a:b);
    save(fullfile(output_dir, sprintf('sub%03d_labels.mat', s)), 'labels_per_subject', 's', '-v7.3');
end
disp(['Per-subject labels saved in: ', output_dir]);

%% --- Brain dynamics (FO, MDT, AR, TPM with self-transitions) ---
nSubjects    = num_subjects;
nStates      = K;
TR           = TR_sec;
FO  = zeros(nSubjects, nStates);              % Fractional Occupancy
MDT = zeros(nSubjects, nStates);              % Mean Dwell Time (seconds)
AR  = zeros(nSubjects, nStates);              % Appearance Rate (per minute)
TPM = zeros(nStates, nStates, nSubjects);     % Transition Probability (row-stochastic)

for s = 1:nSubjects
    labels = labels_per_subject{s}(:);
    T = numel(labels);

    % FO
    for st = 1:nStates
        FO(s,st) = sum(labels == st) / T;
    end

    % Segments (robust boundaries)
    changePts     = [1; 1 + find(diff(labels) ~= 0); T + 1];
    segmentStart  = changePts(1:end-1);
    segmentEnd    = changePts(2:end) - 1;
    segmentStates = labels(segmentStart);
    segmentLengths= segmentEnd - segmentStart + 1;  % in TRs

    % MDT (sec)
    for st = 1:nStates
        segs = segmentLengths(segmentStates == st);
        MDT(s,st) = ~isempty(segs) * mean(segs) * TR;
    end

    % AR (per minute)
    duration_min = (T * TR) / 60;
    for st = 1:nStates
        nAppear = sum(segmentStates == st);
        AR(s,st) = nAppear / duration_min;
    end

    % TPM (include self-transitions; row-normalized)
    TP = zeros(nStates, nStates);
    for t = 1:(T-1)
        i = labels(t); j = labels(t+1);
        TP(i,j) = TP(i,j) + 1;
    end
    rowSums = sum(TP,2);
    rowSums(rowSums==0) = 1;        % avoid divide-by-zero
    TPM(:,:,s) = TP ./ rowSums;
end

save('BrainStateDynamics_AllSubjects.mat', 'FO', 'MDT', 'AR', 'TPM', 'K', 'TR', '-v7.3');
disp('Saved BrainStateDynamics_AllSubjects.mat');
disp('Done.');
