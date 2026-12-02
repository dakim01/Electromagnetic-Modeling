%***********************************************************************
%     STEP 4 : runs fdtd2D_step4 for
%       - the references (no sphere) in air, water, oil      :  3 runs
%       - 1 and 3 spheres x 3 media x 3 absorptions           : 18 runs
%     The animation is switched off (showplots=0) to save time.
%     Each run saves res4_<medium>_<nbsph>sph_<absorption>.mat ;
%     then analysis_step4 plots the Joule heating and the nanojet criterion
%***********************************************************************

clear
showplots=0;
nbsph=0; absorb=1;
for medium=1:3
  fdtd2D_step4
end
for nbsph=[1 3]
  for absorb=1:3
    for medium=1:3
      fdtd2D_step4
    end
  end
end
analysis_step4
