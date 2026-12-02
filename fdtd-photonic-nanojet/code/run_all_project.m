%***********************************************************************
%     Nanophotonic 2D FDTD project - Option 2 : photonic nanojet
%     Runs the whole project in the order of the report and makes the
%     figures of the report. Total : ~80 FDTD runs (see README).
%***********************************************************************

clear
fdtd2D_step1          %step 1   : pulse in vacuum (animation), saves results_step1.mat
run_step3             %steps 2-3: 0, 1, 3 spheres x air, water, oil (9 runs)
compare_media         %step 2   : jet parameters versus medium (figures + table)
run_step4             %step 4   : absorbing spheres, Joule heating (21 runs)
run_challenge         %challenge: spectra along the jet axis (9 runs)
run_step5             %step 5   : two spheres versus gap, 2 beams (42 runs)
make_report_figures   %the 6 figures of the report (fig1 ... fig6 .png)
