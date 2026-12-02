%***********************************************************************
%     CHALLENGE : runs fdtd2D_challenge (lossless spheres) for
%       - the references (no sphere) in air, water, oil   : 3 runs
%       - 1 and 3 spheres x 3 media                        : 6 runs
%     Each run saves resch_<medium>_<nbsph>sph_lossless.mat ;
%     then spectrum_challenge computes and plots the spectra
%***********************************************************************

clear
showplots=0;
absorb=1;
for nbsph=[0 1 3]
  for medium=1:3
    fdtd2D_challenge
  end
end
spectrum_challenge
