function CombinedMag = CombineMagMEfMRI(Magnitude, TEs)
% DESCRIPTION
%               Function that appropriately combines multi-echo magnitude
%               images for functional MRI analyses for optimal CNR based on
%               https://doi.org/10.1016/j.neuroimage.2009.01.007
%
% INPUTS
%               Magnitude = nifti struct containing all magnitude echoes
%			 .img = [Nx x Ny x Nz x Nechoes] matrix
%		TEs = [Nechoes x 1] vector of echo times in seconds
% TODO:check TE seconds & t2s code scaling is correct!!
%
% OUTPUTS
%               CombinedMag = 3D nifti struct with combined magnitude image
%
% Author:
%               MRI Group, University College London, London, 
%               United Kingdom
%
% Version 1.0

Nte = length(TEs);
sz = size(Magnitude.img);

% Calculate T2* map 
[~, ~, T2s] = t2s(double(Magnitude.img), TEs);

denom = zeros(sz);
for echo = 1:Nte
    denom(:,:,:,echo) = (TEs(echo).*exp(-TEs(echo)./T2s));
end

CombinedMag = Magnitude;
CombinedMag.hdr.dime.dim(5) = 1;
CombinedMag.hdr.dime.pixdim(5) = 1;

originalClass = class(CombinedMag.img);

CombinedMag.img = zeros(sz(1:3));

weight = zeros(sz);
for echo = 1:Nte
    weight(:,:,:,echo) = (TEs(echo).*exp(-TEs(echo)./T2s))./sum(denom, 4);
    if echo == 1
        weight_to_norm = max(weight(:));
    end
    weight(:,:,:,echo) = weight(:,:,:,echo)./weight_to_norm;
    
    % Combine the magnitudes
    CombinedMag.img = CombinedMag.img + weight(:,:,:,echo).*double(Magnitude.img(:,:,:,echo));
end

CombinedMag.img = cast(CombinedMag.img, originalClass);

CombinedMag.hdr.dime.glmax = max(CombinedMag.img(:));
end

%--------------------------------------------------------------------------------------------------
function [ M0, R2s, T2s ] = t2s( MV, TE, weight )
% [M0, R2s, T2s] = t2s( MV, TE, weight) Computes T2star map by nonlinear fitting of 
% the exponential decay of the magnitude images
%
% MV:       [Nx Ny Nz Nechoes]: Magnitude volumes at each echo time
% TE:       [Nechoes]: Vector of echo times (in milli-seconds)
% weight:   [Nx Ny Nz Nechoes]: Spatial weighting of the fit (e.g. noise matrix)
%
% M0:       [Nx Ny Nz]: initial magnetisation M0 or residual of the fit
% R2s:      [Nx Ny Nz]: R2star or decay rate
% T2s:      [Nx Ny Nz]: T2star or decay time
%
% Original code from FANSI toolbox [https://gitlab.com/cmilovic/FANSI-toolbox]
%
if nargin<3
    W = ones(size(MV));
else
    W = weight.*weight;
end

lMV = W.*log(MV+eps);

N = size(MV(:,:,:,1));
f1 = zeros(N,'double');
f2 = zeros(N,'double');

a11 = zeros(N,'double');
a22 = zeros(N,'double');
a21 = zeros(N,'double');
a12 = zeros(N,'double');

for c = 1:length(TE)
    a11 = a11 + TE(c)*TE(c)*W(:,:,:,c) ;
    a21 = a21 - TE(c)*W(:,:,:,c);    
    a22 = a22 - W(:,:,:,c);

    f1 = f1-TE(c)*lMV(:,:,:,c);
    f2 = f2-lMV(:,:,:,c);
end
a12 = -a21;
dA = eps+a11.*a22 - a21.*a12;

R2s = ((a22.*f1-a21.*f2) ./ (dA));
M0 = exp( (-a12.*f1+a11.*f2) ./ dA );
T2s = 1.0 ./ (R2s+eps);
end
