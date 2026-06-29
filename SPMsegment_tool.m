function varargout = SPMsegment_tool(mag_dir, output_dir, spm_dir, ...
    mask, biasfwhm)
% Script to call SPM segmentation tool to segment GM, WM and CSF from input
% magnitude data. It is more stable than SPMsegmentation.m, by including 
% magnitude header informtion and produces smoother tissue segmentations.
% Dependency: spm12, dcm2nii
% 
%
% J.Luo
% 18 Sep 2024

% Inputs:
% mag_dir  - directory to nii or nii.gz magnitude image, require unmasked
%            (skull included) images
% mask     - brain mask, can leave empty, i.e. []
% save_dir - directory to save tissue probability maps and segmentations
% spm_dir  - SPM directory
%
% Outputs:
% seg      - segmentation matrix, with GM(1), WM(2), CSF(3) and
%            non-brain region(0)
% mask     - 3D or 4D binary brain mask; if no mask is provided as an input, 
%            the output mask is the sum region of GM, WM, and CSF

if nargin < 5
    biasfwhm = 60; % spm default 
end
if nargin < 4
    mask = [];
end
% load nifti
mag_nii = nii_tool('load', mag_dir);

% check format
[~, fname, ext] = fileparts(mag_dir);
if strcmp(ext, '.gz')
    disp(['Unzipping and loading ', fname, ext])
elseif strcmp(ext, '.nii')
    disp(['Loading ', fname, ext]) 
    % update file name
    fname = [fname, ext];
else
    error('Only accept .nii and .nii.gz format.')
end

% update directory 
mag_dir = fullfile(output_dir, fname);
% save (unzipped) magnitude
mag_nii.hdr.file_name = mag_dir;
nii_tool('save', mag_nii)

% calling SPM segment tool
spm('defaults', 'FMRI');
tpm_dir = fullfile(spm_dir,'tpm','TPM.nii'); 

matlabbatch{1}.spm.spatial.preproc.channel.vols = {mag_dir};
matlabbatch{1}.spm.spatial.preproc.channel.biasreg = 0.001;
matlabbatch{1}.spm.spatial.preproc.channel.biasfwhm = biasfwhm;
matlabbatch{1}.spm.spatial.preproc.channel.write = [1 1]; % save bias-field corrected magnitude
matlabbatch{1}.spm.spatial.preproc.tissue(1).tpm = {[tpm_dir,',1']};
matlabbatch{1}.spm.spatial.preproc.tissue(1).ngaus = 1;
matlabbatch{1}.spm.spatial.preproc.tissue(1).native = [1 0];
matlabbatch{1}.spm.spatial.preproc.tissue(1).warped = [0 0];
matlabbatch{1}.spm.spatial.preproc.tissue(2).tpm = {[tpm_dir,',2']};
matlabbatch{1}.spm.spatial.preproc.tissue(2).ngaus = 1;
matlabbatch{1}.spm.spatial.preproc.tissue(2).native = [1 0];
matlabbatch{1}.spm.spatial.preproc.tissue(2).warped = [0 0];
matlabbatch{1}.spm.spatial.preproc.tissue(3).tpm = {[tpm_dir,',3']};
matlabbatch{1}.spm.spatial.preproc.tissue(3).ngaus = 2;
matlabbatch{1}.spm.spatial.preproc.tissue(3).native = [1 0];
matlabbatch{1}.spm.spatial.preproc.tissue(3).warped = [0 0];
matlabbatch{1}.spm.spatial.preproc.tissue(4).tpm = {[tpm_dir,',4']};
matlabbatch{1}.spm.spatial.preproc.tissue(4).ngaus = 3;
matlabbatch{1}.spm.spatial.preproc.tissue(4).native = [1 0];
matlabbatch{1}.spm.spatial.preproc.tissue(4).warped = [0 0];
matlabbatch{1}.spm.spatial.preproc.tissue(5).tpm = {[tpm_dir,',5']};
matlabbatch{1}.spm.spatial.preproc.tissue(5).ngaus = 4;
matlabbatch{1}.spm.spatial.preproc.tissue(5).native = [1 0];
matlabbatch{1}.spm.spatial.preproc.tissue(5).warped = [0 0];
matlabbatch{1}.spm.spatial.preproc.tissue(6).tpm = {[tpm_dir,',6']};
matlabbatch{1}.spm.spatial.preproc.tissue(6).ngaus = 2;
matlabbatch{1}.spm.spatial.preproc.tissue(6).native = [0 0];
matlabbatch{1}.spm.spatial.preproc.tissue(6).warped = [0 0];
matlabbatch{1}.spm.spatial.preproc.warp.mrf = 1;
matlabbatch{1}.spm.spatial.preproc.warp.cleanup = 1;
matlabbatch{1}.spm.spatial.preproc.warp.reg = [0 0.001 0.5 0.05 0.2];
matlabbatch{1}.spm.spatial.preproc.warp.affreg = 'mni';
matlabbatch{1}.spm.spatial.preproc.warp.fwhm = 0;
matlabbatch{1}.spm.spatial.preproc.warp.samp = 3;
matlabbatch{1}.spm.spatial.preproc.warp.write = [1 1];
matlabbatch{1}.spm.spatial.preproc.warp.vox = NaN;
matlabbatch{1}.spm.spatial.preproc.warp.bb = [NaN NaN NaN
                                              NaN NaN NaN];

spm_jobman('run', matlabbatch) ;

% Load segmentation probability maps
gm = nii_tool('load', fullfile(output_dir, ['c1', fname]));
gm = double(gm.img);

wm = nii_tool('load', fullfile(output_dir, ['c2', fname]));
wm = double(wm.img);

csf = nii_tool('load', fullfile(output_dir, ['c3', fname]));
csf = double(csf.img);

% assign segmentations
if isempty(mask)
    seg = zeros(size(mag_nii.img));
    seg(and(gm>wm,gm>csf)) = 1; % grey matter
    seg(and(wm>gm,wm>csf)) = 2; % white matter
    seg(and(csf>wm,csf>gm)) = 3; % csf
    mask = double(imfill(logical(seg), 18, 'holes'));
    seg((seg==0)&(mask==1)) = NaN;
else
    mask = double(mask);
    seg = 4 * mask;
    seg(and(gm>wm,gm>csf)) = 1; % grey matter
    seg(and(wm>gm,wm>csf)) = 2; % white matter
    seg(and(csf>wm,csf>gm)) = 3; % csf
    seg = seg .* mask;
    seg(seg==4) = NaN;   
end
seg = fillmissing(seg, 'nearest', 3);

% save segmentations
seg_nii = mag_nii;
seg_nii.img = int16(seg);
seg_nii.hdr.glmax = max(seg(:));
seg_nii.hdr.glmin = min(seg(:));
seg_nii.hdr.file_name = fullfile(output_dir, ['Segmentations_' fname]);
nii_tool('save', seg_nii);

varargout{1} = seg;
if nargout > 1
    varargout{2} = mask;
end

end 