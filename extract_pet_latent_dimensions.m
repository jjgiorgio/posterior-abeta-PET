%% extract_pet_latent_dimensions.m
% Project new amyloid (Abeta) PET scans into the latent ICA/PCA space
% learnt on the IDEAS cohort and assign each scan to an Abeta-PET cluster.
%
% Companion code for:
%   Giorgio et al., "An anterior-to-posterior gradient in amyloid-β PET 
% binding is associated with clinical impairment, APOE-ε4 frequency, and 
% cerebral amyloid angiopathy ".
%
% REQUIREMENTS
%   - MATLAB R2023b or later
%   - Statistics and Machine Learning Toolbox (pdist2)
%   - SPM12 on the MATLAB path (spm_vol, spm_data_read, spm_select)
%
% REQUIRED FILES (same folder as this script)
%   - MODEL_PARAMETERS.mat : fitted model parameters (struct: model_params)
%   - ICA_COMPONENTS.nii.gz : spatial ICA component maps (4D; unzipped on first run)
%   - MASK.nii             : binary CSF+GM+WM mask in MNI space
%
% INPUT
%   - One or more amyloid PET SUVR images in MNI space, selected
%     interactively. Images should be pre-processed as described in the
%     Methods, in MNI space with whole-cerebellum SUVR normalisation.
%     (e.g. via rPOP: https://github.com/leoiacca/rPOP)
%
% OUTPUT
%   - NEWDATA_PCS      : [nScans x nPCs] PC scores in the IDEAS subspace
%   - NEWDATA_CLUSTER  : [nScans x 1]    assigned cluster ID per scan
%   - pet_cluster_assignments.csv : table of scan / cluster / PC1 / PC2
%   - A diagnostic bar plot of the standardised IC scores for the last scan
%
% NOTE ON TRACERS
%   model_params.IC_SCALING_F18 holds the scaling (mean, std) derived from
%   the IDEAS [18F] tracers. For [11C]-PiB data (e.g. the UCSF cohort) the
%   Methods re-derive component means/SDs within-sample. To project PiB
%   data, replace IC_SCALING_F18 below with PiB-specific scaling.
% -------------------------------------------------------------------------

%% Load model parameters and reference images
if ~exist('ICA_COMPONENTS.nii','file'), gunzip('ICA_COMPONENTS.nii.gz'); end   % SPM12 cannot read .nii.gz
reqFiles = {'MODEL_PARAMETERS.mat','ICA_COMPONENTS.nii','MASK.nii'};
for f = 1:numel(reqFiles)
    assert(exist(reqFiles{f},'file')==2, ...
        'Required file not found on path: %s', reqFiles{f});
end

load('MODEL_PARAMETERS.mat','model_params');
ICA_CP = spm_data_read(spm_vol('ICA_COMPONENTS.nii'));
MASK   = spm_data_read(spm_vol('MASK.nii'));

%% Reshape and mask the ICA components
nVox     = numel(MASK);
maskIdx  = MASK(:) ~= 0;
ICA_RESHAPE = reshape(ICA_CP, [nVox, size(ICA_CP,4)]);
ICA_RESHAPE = ICA_RESHAPE(maskIdx, :);

% Pre-compute the pseudo-inverse once.
ICA_PINV = pinv(ICA_RESHAPE);

%% Optional: map numeric cluster IDs to the labels reported in the paper.
CLUSTER_LABELS = {'Abeta-negative','Abeta+(posterior)','Abeta+(typical)'};

%% Select amyloid PET scan(s) to project
PET_LIST = spm_select(Inf, 'image', 'Select Amyloid PET to process');
assert(~isempty(PET_LIST), 'No PET images selected.');
nScans   = size(PET_LIST, 1);

%% Preallocate outputs
nPCs            = size(model_params.PCA_COEFF, 2);
NEWDATA_PCS     = nan(nScans, nPCs);
NEWDATA_CLUSTER = nan(nScans, 1);
IC_SCORES       = [];   % retained after the loop for the diagnostic plot

%% Project each scan and assign a cluster
for img_in = 1:nScans
    % Load PET volume and check it is on the model grid
    PET_VOL = spm_data_read(spm_vol(PET_LIST(img_in, :)));
    assert(isequal(size(PET_VOL), size(MASK)), ...
        '%s is %s, expected [101 116 96] (2 mm MNI). Reslice to MASK.nii before running (see README).', ...
        strtrim(PET_LIST(img_in, :)), mat2str(size(PET_VOL)));
    
    % Reshape, apply mask, zero out NaNs
    PET_RESHAPE = reshape(PET_VOL, [nVox, 1]);
    PET_RESHAPE = PET_RESHAPE(maskIdx);
    PET_RESHAPE(isnan(PET_RESHAPE)) = 0;

    % Project into ICA scores, then standardise with IDEAS [18F] scaling
    IC_SCORES = ICA_PINV * (PET_RESHAPE - mean(PET_RESHAPE));
    IC_SCORES = (IC_SCORES - model_params.IC_SCALING_F18(:,1)) ...
                ./ model_params.IC_SCALING_F18(:,2);
    
    % Grey-matter component scores used downstream
    GM_SCORES = IC_SCORES(model_params.IC_INDS, :)';
    
    % Project into the IDEAS PC subspace
    PCs = GM_SCORES * model_params.PCA_COEFF;
    
    % Assign to nearest cluster centroid (squared Euclidean)
    [~, CLUSTER] = pdist2(model_params.CLUSTER_CENTROIDS, GM_SCORES, ...
                          'squaredeuclidean', 'Smallest', 1);
    NEWDATA_PCS(img_in, :)  = PCs;
    NEWDATA_CLUSTER(img_in) = CLUSTER;
end

%% Save results
scanNames = string(cellstr(PET_LIST));
RESULTS = table(scanNames, NEWDATA_CLUSTER, NEWDATA_PCS(:,1), NEWDATA_PCS(:,2), ...
    'VariableNames', {'Scan','Cluster','PC1','PC2'});

if ~isempty(CLUSTER_LABELS)
    RESULTS.ClusterLabel = string(CLUSTER_LABELS(NEWDATA_CLUSTER))';
end

writetable(RESULTS, 'pet_cluster_assignments.csv');
fprintf('Processed %d scan(s). Results written to pet_cluster_assignments.csv\n', nScans);

%% Diagnostic plot (standardised IC scores for the last processed scan)
figure
bar(IC_SCORES(model_params.IC_INDS));
set(gca, 'xticklabel', model_params.IC_NAMES)
ylabel('standard deviations from IDEAS mean')
title(['Last scan in cluster: ',CLUSTER_LABELS{NEWDATA_CLUSTER(end)},sprintf('  |  PC1=%.2f, PC2=%.2f', ...
     NEWDATA_PCS(end,1), NEWDATA_PCS(end,2))])
