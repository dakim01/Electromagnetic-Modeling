%***********************************************************************
%     STEP 5 : runs fdtd2D_step5 (lossless spheres) in air, water, oil,
%     for the two beams (flatbeam = 0 : Gaussian of the sheet, 1 : flat top) :
%       - reference without sphere                    : 3 runs
%       - one isolated sphere (= infinite gap)        : 3 runs
%       - two spheres, gap = 0, 0.25, 0.5, 1, 2 um    : 15 runs
%     -> 21 runs per beam, 42 runs in total
%     flatbeam = 1 : flat-top beam (uniform illumination of both spheres,
%                    30 um box) ; flatbeam = 0 : Gaussian beam of the sheet
%     Each run saves res5_[flat_]<medium>_<nbsph>sph_g<gap>nm.mat ;
%     then analysis_step5 plots the results versus the gap
%***********************************************************************

clear
showplots=0;
absorb=1;
for flatbeam=[0 1]                      %0 : Gaussian beam, 1 : flat-top beam
for medium=1:3
  gap=0;
  nbsph=0; fdtd2D_step5                 %reference
  nbsph=1; fdtd2D_step5                 %isolated sphere
  nbsph=2;
  for gap=[0 0.25 0.5 1 2]*1e-6       %(written here : the simulation clears other variables)
    fdtd2D_step5
  end
end
end
flatbeam=0; analysis_step5              %Gaussian beam
flatbeam=1; analysis_step5              %flat-top beam
