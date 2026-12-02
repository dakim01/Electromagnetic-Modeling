%***********************************************************************
%     Runs fdtd2D_step2 for 1 sphere and 3 spheres, each in the
%     3 background media (air, water, oil) : 6 runs.
%     Each run saves results_<medium>_<nbsph>sph.mat ; then compare_media
%***********************************************************************

clear
for nbsph=[1 3]
  for medium=1:3
    fdtd2D_step2
  end
end
compare_media
