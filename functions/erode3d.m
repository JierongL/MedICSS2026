function Mask = erode3d(Mask, Noise)
    %DESCRIPTION:
    %   Function to carry out 3D mask erosion based on a noise-based threshold.
    %
    %INPUTS:
    %   Parameters(struct): Inputs.Mask(double array) - input binary mask image
    %                       Inputs.N_std(double array) - standard deviation of noise map 
    %                                                   (from fit_complex_ppm.m MEDI toolbox function)
    %
    %OUTPUT
    %   Mask = eroded mask
     
    % obtain the mask using Anita's method 
    Mask_noise = 1./Noise;
    Mask_noise(isnan(Mask_noise) | isinf(Mask_noise)) = 0;
    thresh = mean(Mask_noise(Mask_noise~=0));
    
    Mask = Mask_noise.*Mask;

    Mask(Mask < thresh) = 0;
    Mask(Mask ~= 0 ) = 1; % or Mask = Mask > 0;
end