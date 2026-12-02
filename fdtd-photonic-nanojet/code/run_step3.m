%***********************************************************************
%     STEP 3 : runs fdtd2D_step3 for 0 (reference), 1 and 3 spheres,
%     each in the 3 background media (air, water, oil) : 9 runs.
%     Each run saves results_<medium>_<nbsph>sph.mat ; then the
%     enhancement maps are plotted by enhancement_step3
%***********************************************************************

clear
for nbsph=[0 1 3]
  for medium=1:3
    fdtd2D_step3
  end
end
enhancement_step3
