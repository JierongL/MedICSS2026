%% Electro-magnetic Properties Mapping for in-vivo brain MRI
% This is an example script for processing complex ME-GRE MRI data and subsequently
% generating the conductivity and susceptibility maps. It is a general method of 
% quantitative susceptibility mapping (QSM) and electrical properties tomography (EPT) 
% for in-vivo brain MRI and it includes the typical steps of processing. 
% However, the method is not optimised for the particular clinical
% data, and tests and optimisation should be performed for optimal results.

%% Set up paths and dependencies
% set up current working path
cwp = pwd;

% set up paths to functions and toolboxes required for QSM/EPT
addpath(fullfile(cwp, 'toolboxes'))
addpath(genpath(fullfile(cwp, 'toolboxes', 'UCL_MREPT_v2.3')))
addpath(genpath(fullfile(cwp, 'toolboxes', 'dicm2nii')))
addpath(genpath(fullfile(cwp, 'toolboxes', 'MEDI_toolbox')))
addpath(genpath(fullfile(cwp, 'toolboxes', 'FANSI_toolbox')))
addpath(genpath(fullfile(cwp, 'toolboxes', 'SEGUE_28012021')))
spmPath = fullfile(cwp, 'toolboxes', 'spm12');
addpath(spmPath)
addpath(fullfile(cwp, 'functions'))

% create a folder for output
dataPath = fullfile(cwp, 'MedICSS2026_data_3T_GRE', 'dataset_1');
outputPath = fullfile(cwp, 'output');
if ~isfolder(outputPath)
    mkdir(outputPath)
end
%% Load data & acquisition parameters
% Load and scale nifti MRI data

magnitudeFile = fullfile(dataPath, '00003-MR-GENFI3-3DGE_p3_1mm_5TE_elliptical_PF7_8.nii.gz'); % magnitude data
phaseFile = fullfile(dataPath, '00004-MR-GENFI3-3DGE_p3_1mm_5TE_elliptical_PF7_8_ph.nii.gz'); % phase data
magnitude_nii = nii_tool('load', magnitudeFile);
phase_nii = nii_tool('load', phaseFile);

magnitude = double(magnitude_nii.img);
phase = double(phase_nii.img);
phase = rescale(phase, -pi, pi);
complexData = magnitude.*exp(-1i*phase);

% Set up acquisition parameters
parameters.B0 = 3; % external magnetic field strength in [Tesla]
parameters.B0direction = [0 0 1]; % unit vector representing direction of B0 field for [x,y,z]
parameters.gamma = 42.576; % gyromagnetic ratio for 1H in [MHz/T]
parameters.VoxelSize = [1 1 1]; % 3D [x,y,z] voxel size (resolution) in [MILLI-meter]
parameters.matrixSize = size(magnitude, 1:3); % matrix size in [voxel]
parameters.nTE = size(magnitude, 4); % number of echoes
parameters.TEs = [4.92 9.84 14.76 19.68 24.6] * 1e-3; % echo time in [second]
parameters.dTE = mean(diff(parameters.TEs)); % echo spacing in [second]

% [x,y,z] location for viewing
viewLocation = round(parameters.matrixSize * 1.1 / 2);

% show magnitude and phase image
figure;
subplot(1,2,1)
imagesc(rot90(magnitude(:,:,viewLocation(3),end)));
colormap('gray')
colorbar; axis equal; axis off

subplot(1,2,2)
imagesc(rot90(phase(:,:,viewLocation(3),end)));
colormap('gray')
colorbar; axis equal; axis off

%% Phase preprocessing
%% create brain mask
mask = BET(magnitude(:,:,:,2), parameters.matrixSize(1:3), parameters.VoxelSize, 0.5);
for layer = 1:2 % 2 layer eroded
    ind = bwperim(mask, 6);
    mask(ind) = 0;
end

% view brain mask
figure;
imagesc(rot90(mask(:,:,viewLocation(3))));
colormap('gray')
colorbar; axis equal; axis off

%% complex fitting and unwrapping of fieldmap
[fieldMap, noise, ~, ~] = Fit_ppm_complex_TE(complexData, parameters.TEs);

% view fieldmap
figure;
imagesc(rot90(fieldMap(:,:,viewLocation(3))));
colormap('gray')
colorbar; axis equal; axis off

%% unwrap field map using SEGUE
unwrap_inputs.Phase = fieldMap;
unwrap_inputs.Mask = mask;
fieldmap_unwrapped.img = SEGUE(unwrap_inputs); clear unwrap_inputs

% view and save unwrapped fieldmap
figure;
imagesc(rot90(fieldmap_unwrapped.img(:,:,viewLocation(3))));
colormap('gray')
colorbar; axis equal; axis off

% save fieldmap as nifti
fieldmap_unwrapped.hdr = phase_nii.hdr;
nii_tool('save', fieldmap_unwrapped, fullfile(outputPath, 'uw_fieldmap.nii.gz'))

%% calculate phi0 (phase at TE = 0) for EPT
% extrapolate unwrapped fieldmap from complex image for all echoes
complexOffset = zeros(size(complexData));
for echo = 1:parameters.nTE
    complexOffset(:,:,:,echo) = complexData(:,:,:,echo) .* ...
        exp( 1i * fieldmap_unwrapped.img / parameters.dTE * parameters.TEs(echo));
end
% average phi0
phi0 = mean(complexOffset, 4);
phi0 = -angle(phi0) .* mask;
clear complexOffset

% unwrap phi0
unwrap_inputs.Phase = phi0;
unwrap_inputs.Mask = mask;
phi0_unwrapped.img = SEGUE(unwrap_inputs); clear unwrap_inputs

% view and save unwrapped phi0
figure;
imagesc(rot90(phi0_unwrapped.img(:,:,viewLocation(3))));
colormap('gray')
c = colorbar; c.Label.String = 'rad';
axis equal; axis off

% save phi0map as nifti
phi0_unwrapped.hdr = phase_nii.hdr;
nii_tool('save', phi0_unwrapped, fullfile(outputPath, 'uw_phi0map.nii.gz'))

%% calculate local field for QSM
% Background field removasl using Projection onto Dipole Fields
localField.img = PDF(fieldmap_unwrapped.img, noise, mask, parameters.matrixSize, parameters.VoxelSize, parameters.B0direction);

% view and save local field
figure;
imagesc(rot90(localField.img(:,:,viewLocation(3))));
colormap('gray')
c = colorbar; c.Label.String = 'rad';
axis equal; axis off

% save local filed map as nifti
localField.hdr = phase_nii.hdr;
nii_tool('save', localField, fullfile(outputPath, 'localfieldmap.nii.gz'))

%% Create weight and segmentations for QSM/EPT
% combine magnitude echo images for QSM/EPT weight
mag_combined = CombineMagMEfMRI(magnitude_nii, parameters.TEs);
magnitude.img = double(magnitude.img);

% show and save the magnitude weight
figure
imagesc(rot90(mag_combined.img(:,:,viewLocation(3))));
colormap('gray')
colorbar; axis equal; axis off

% save the weightmap
mag_combined.hdr.file_name = fullfile(outputPath, 'magnitude_w.nii.gz');
nii_tool('save', mag_combined)

% create tissue segmentations using spm
segmentations = SPMsegment_tool(mag_combined.hdr.file_name, outputPath, spmPath);

% show segmentations
figure
imagesc(rot90(segmentations(:,:,viewLocation(3))));
c = colorbar; c.Ticks = [0 1 2 3]; c.TickLabels = {'', 'GM', 'WM', 'CSF'};
axis equal; axis off

%% EPT
% EPT reconstruction parameters
parameters.kDiffSize = [9 9 9]; % 3D [x,y,z] kernel size (diameter) for differentiation in [VOXEL]
parameters.kIntegralSize = [17 17 17]; % 3D [x,y,z] kernel size (diameter) for integration in [VOXEL]

% run MagSeg EPT
conductivity.img = conductivityMapping(phi0_unwrapped.img/2, mask, parameters, ...
    'magnitude', magnitude, 'segmentation', segmentations);

% show conductivity
figure
imagesc(rot90(conductivity.img(:,:,viewLocation(3))), [0 2.5]);
colormap('turbo')
c = colorbar; c.Label.String = 'S/m';
axis equal; axis off

% save conductivity/EPT map as nifti
conductivity.hdr = phase_nii.hdr;
nii_tool('save', conductivity, fullfile(outputPath, 'conductivity_magseg.nii.gz'))

%% QSM
% create the magnetic dipole kernel
K = dipole_kernel_angulated(parameters.matrixSize, parameters.VoxelSize, parameters.B0direction);

% scale the field map
tissueField = localField.img / (parameters.gamma * parameters.dTE * 2*pi * parameters.B0);

% Calculate the 2nd mask thresholding throughout brain
mask2 = erode3d(mask, noise);

% Set Parameters for FANSI QSM
Parameters.K = K;
Parameters.maxOuterIter = 1000;
Parameters.tol_update = 0.1;
Parameters.precond = true;
a = 2e-4; % alpha value for regularisation
Parameters.alpha1 = a;
Parameters.mu1 = 100*a;
Parameters.isGPU = gpuDeviceCount>0;

% Calculate weights for FANSI
Weights = min(2 * mask .* mag_combined.img ./ max(mag_combined.img), 1.0);

Parameters.input = tissueField .* mask;
Parameters.weight = Weights;

% Non-linear TV for QSM dipole invresion
QSM_nlTV_Pass1 = nlTV(Parameters);

% view and save 1-pass mask QSM
QSM_nlTV_Pass1_nii.hdr = phase_nii.hdr;
QSM_nlTV_Pass1_nii.img = QSM_nlTV_Pass1.x .* mask;
nii_tool('save', QSM_nlTV_Pass1_nii, fullfile(outputPath, 'susceptibility_1pass.nii.gz'))

figure
imagesc(rot90(QSM_nlTV_Pass1_nii.img(:,:,viewLocation(3))), [-0.15 0.15]);
colormap('gray')
c = colorbar; c.Label.String = 'ppm';
axis equal; axis off

% Calculate weights for FANSI
Weights = min(2 * mask2.* mag_combined.img ./ max(mag_combined.img), 1.0);

Parameters.input = tissueField .* mask2;
Parameters.weight = Weights;
% Non-linear TV
QSM_nlTV_Pass2 = nlTV(Parameters);

% Combine the 1 pass and 2 pass QSMs
QSM_nlTV_Pass1_nii.img(mask2 == 1) = 0;
QSM_nlTV_Pass2_nii.img = QSM_nlTV_Pass2.x .* mask2;
QSM_nlTV_Pass2_nii.img = QSM_nlTV_Pass2_nii.img + QSM_nlTV_Pass1_nii.img;

% view and save 1-pass mask QSM
QSM_nlTV_Pass2_nii.hdr = phase_nii.hdr;
nii_tool('save', QSM_nlTV_Pass2_nii, fullfile(outputPath, 'susceptibility_2pass.nii.gz'))

figure
imagesc(rot90(QSM_nlTV_Pass2_nii.img(:,:,viewLocation(3))), [-0.15 0.15]);
colormap('gray')
c = colorbar; c.Label.String = 'ppm';
axis equal; axis off