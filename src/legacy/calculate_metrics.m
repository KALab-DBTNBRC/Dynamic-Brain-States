% --- Script: calculate_metrics.m ---

% Ensure the Consensus variable is loaded (if not already)
if ~exist('Consensus', 'var')
    disp('Loading ConsensusResults_downsampled10.mat...');
    load ConsensusResults_downsampled10.mat;
end

% --- Parameters ---
K_range = 2:20; 
N_K = length(K_range);
M = size(Consensus, 1);

% Indices for the upper triangle (excluding the diagonal), where non-redundant consensus values are stored
I = find(triu(ones(M), 1)); 

% --- Storage Arrays ---
% Bins for the CDF calculation (from 0 to 1, in 0.01 steps)
h_values = (0:0.01:1)'; % Ensure h_values is a column vector (101x1)
N_h = length(h_values);

% CDF_K is now 101 rows high
CDF_K = zeros(N_h, N_K); 
AUC_K = zeros(N_K, 1);

disp('Calculating Consensus Clustering Stability Metrics (CDF and AUC)...');

% --- Main Calculation Loop ---
for k = 1:N_K
    
    % 1. Extract the current Consensus Matrix
    C = Consensus(:,:,k);

    % 2. Extract the upper triangular elements
    Consensus_values = C(I);

    % 3. Calculate the empirical CDF
    
    % Use histcounts to count occurrences of consensus values in the bins
    % We include 1.01 to ensure the last bin captures values exactly equal to 1.0
    [counts, edges] = histcounts(Consensus_values, [h_values; 1.01]);
    
    % Normalized counts is a row vector (1x101)
    normalized_counts = counts / sum(counts); 
    
    % FIX 1: Use all 101 counts and transpose the cumulative sum to get a 101x1 column vector.
    CDF_K(:, k) = cumsum(normalized_counts)'; 

    % 4. Calculate the Area Under the CDF Curve (AUC) using trapezoidal integration
    % FIX 2: Since h_values and CDF_K(:, k) are now the same size (101x1), 
    % we can use them directly in trapz for the area under the curve from h=0 to h=1.
    AUC_K(k) = trapz(h_values, CDF_K(:, k));
end

% --- Final Metrics and Display ---

% Calculate Delta K (the rate of change of AUC)
% This metric is used to find the optimal K (often the K preceding the largest drop or where Delta K stabilizes)
Delta_K = diff(AUC_K); 

disp('Stability Metrics Calculated.');
disp('----------------------------------------------------');
disp('K_range: ');
disp(K_range);
disp(' ');
disp('AUC_K (Area Under the CDF Curve):');
disp(AUC_K');
disp(' ');
disp('Delta_K (Change in AUC) for K=3 to K=20:');
disp(Delta_K');
disp('----------------------------------------------------');

% Save the metrics for later plotting
save('ConsensusMetrics.mat', 'CDF_K', 'AUC_K', 'Delta_K', 'K_range');
disp('Stability Metrics saved to ConsensusMetrics.mat');