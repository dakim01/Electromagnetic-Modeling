%***********************************************************************
%     Figures of the report (one figure per step), from the saved results
%
%     fig1 : step 1    - Ey and Ex in vacuum           (results_step1.mat)
%     fig2 : step 2    - fluence, 1 sphere, 3 media    (results_<m>_1sph.mat)
%     fig3 : step 3    - enhancement, 3 spheres, air   (results_air_0sph/3sph.mat)
%     fig4 : step 4    - Joule heating maps            (res4_*.mat)
%     fig5 : challenge - spectral enhancement G(x,l)   (resch_*.mat)
%     fig6 : step 5    - two spheres versus gap        (res5_flat_water_*.mat,
%                                                       step5_summary_*.mat)
%     Each figure is also saved as a .png file.
%
%     Needs the results of fdtd2D_step1, run_step3, run_step4,
%     run_challenge and run_step5 (see README).
%***********************************************************************

clear
namevec={'air','water','oil'};
nbvec=[1.0 1.33 1.515];
colvec={'b','r','k'};
LB=flipud(lbmap(256,'RedBlue'));
theta=linspace(0,2*pi,200);
thresh=0.05;                                %mask : reference < 5 % of its max

%***********************************************************************
%     fig1 : step 1, Gaussian pulse in vacuum
%***********************************************************************

load('results_step1.mat');
figure('Position',[50 50 1000 400],'Name','fig1 : step 1')
subplot(1,2,1),imagesc(xc*1e6,yc*1e6,eyc');
colormap(gca,LB); caxis([-E0 E0]); axis image; axis xy; colorbar
xlabel('x (\mum)'); ylabel('y (\mum)');
title(['E_y (time step ',num2str(n),')']);
subplot(1,2,2),imagesc(xc*1e6,yc*1e6,exc');
colormap(gca,LB); caxis([-0.05 0.05]*E0); axis image; axis xy; colorbar
xlabel('x (\mum)'); ylabel('y (\mum)');
title('E_x (zoomed colour scale \pm0.05)');
print(gcf,'fig1_vacuum.png','-dpng','-r200');

%***********************************************************************
%     fig2 : step 2, fluence behind one sphere in the 3 media
%***********************************************************************

figure('Position',[50 50 1300 400],'Name','fig2 : step 2')
for m=1:3
  S=load(['results_',namevec{m},'_1sph.mat']);
  subplot(1,3,m),imagesc(S.xc*1e6,S.yc*1e6,S.fluence'/S.F0);
  colormap(gca,hot); caxis([0 7]); axis image; axis xy
  hold on
  plot((S.icenter*S.dx+0.5*S.Dsph*cos(theta))*1e6,(S.jsph*S.dy+0.5*S.Dsph*sin(theta))*1e6,'w','LineWidth',1);
  hold off
  xlabel('x (\mum)'); ylabel('y (\mum)');
  title([namevec{m},' (n_b = ',num2str(nbvec(m)),'), m = ',num2str(S.nsph/nbvec(m),'%4.2f')]);
  if m==3, h=colorbar; ylabel(h,'\int|E|^2dt / incident'); end
end
print(gcf,'fig2_media.png','-dpng','-r200');

%***********************************************************************
%     fig3 : step 3, enhancement with 3 spheres in air
%***********************************************************************

R=load('results_air_0sph.mat'); S=load('results_air_3sph.mat');
Fref=R.fluence; mask=Fref>=thresh*max(Fref(:));
maps={S.fluence./Fref, S.fluencey./Fref, S.fluencex./Fref};
titles={'fluence enhancement (with / without spheres)', ...
        '\int E_y^2dt / reference','\int E_x^2dt / reference'};
figure('Position',[50 50 1300 420],'Name','fig3 : step 3')
for c=1:3
  M=maps{c}; M(~mask)=NaN;
  subplot(1,3,c),h=imagesc(S.xc*1e6,S.yc*1e6,M');
  set(h,'AlphaData',~isnan(M')); set(gca,'Color',[0.6 0.6 0.6]);
  colormap(gca,hot); caxis([0 8]); axis image; axis xy
  hold on
  for k=1:S.nbsph
    plot((S.icenter*S.dx+0.5*S.Dsph*cos(theta))*1e6,(S.jsph(k)*S.dy+0.5*S.Dsph*sin(theta))*1e6,'c','LineWidth',1);
  end
  hold off
  if c>1, axis([7.5 20 3.5 16.5]); end
  xlabel('x (\mum)'); ylabel('y (\mum)'); title(titles{c});
  if c==3, h=colorbar; ylabel(h,'enhancement'); end
end
print(gcf,'fig3_enhancement.png','-dpng','-r200');

%***********************************************************************
%     fig4 : step 4, Joule heating density (1 sphere)
%***********************************************************************

cases={'air','weak','air, weak (\kappa = 0.01)'; ...
       'oil','weak','oil, weak (\kappa = 0.01)'; ...
       'air','strong','air, strong (\kappa = 0.1)'};
figure('Position',[50 50 1300 400],'Name','fig4 : step 4')
for c=1:3
  R=load(['res4_',cases{c,1},'_0sph_lossless.mat']);
  S=load(['res4_',cases{c,1},'_1sph_',cases{c,2},'.mat']);
  Phi=R.fluence(round(S.icenter),round(S.je/2))*R.nb/R.etaz;   %incident energy per area
  subplot(1,3,c),imagesc(S.xc*1e6,S.yc*1e6,S.Ujoule'/Phi*1e-6);
  colormap(gca,hot); axis image; axis xy
  hold on
  plot((S.icenter*S.dx+0.5*S.Dsph*cos(theta))*1e6,(S.jsph*S.dy+0.5*S.Dsph*sin(theta))*1e6,'c','LineWidth',1);
  hold off
  axis([7.7 12.3 7.7 12.3]);
  h=colorbar; ylabel(h,'U / \Phi_{inc} (\mum^{-1})');
  xlabel('x (\mum)'); ylabel('y (\mum)'); title(cases{c,3});
end
print(gcf,'fig4_joule.png','-dpng','-r200');

%***********************************************************************
%     fig5 : challenge, spectral enhancement G(x,lambda) on the axis
%***********************************************************************

figure('Position',[50 50 1300 400],'Name','fig5 : challenge')
for m=1:3
  R=load(['resch_',namevec{m},'_0sph_lossless.mat']);
  S=load(['resch_',namevec{m},'_1sph_lossless.mat']);
  Nfft=2^nextpow2(4*S.ntr);
  freq=(0:Nfft-1)/(Nfft*S.dtr);
  xrec=S.xc(S.irec);
  xsurf=S.icenter*S.dx+0.5*S.Dsph;
  isurfr=find(xrec>=xsurf,1);
  P =abs(fft(squeeze(S.trEy(:,1,:)),Nfft,2)).^2+abs(fft(squeeze(S.trEx(:,1,:)),Nfft,2)).^2;
  Pr=abs(fft(squeeze(R.trEy(:,1,:)),Nfft,2)).^2+abs(fft(squeeze(R.trEx(:,1,:)),Nfft,2)).^2;
  half=1:Nfft/2;
  band=half(Pr(1,half)>0.01*max(Pr(1,half)));
  lam=S.cc./freq(band);
  G=P(:,band)./Pr(:,band);
  [~,ipk]=max(G(isurfr:end,:),[],1);
  subplot(1,3,m),imagesc(xrec*1e6,lam*1e9,G');
  colormap(gca,hot); caxis([0 10]); axis xy
  hold on
  plot(xrec(ipk+isurfr-1)*1e6,lam*1e9,'c','LineWidth',1.5);
  plot([1 1]*xsurf*1e6,[min(lam) max(lam)]*1e9,'w--');
  hold off
  xlabel('x on the axis (\mum)'); ylabel('\lambda (nm)'); title([namevec{m},' : G(x,\lambda)']);
  if m==3, h=colorbar; ylabel(h,'G = |E(\omega)|^2 / |E_{ref}(\omega)|^2'); end
end
print(gcf,'fig5_spectrum.png','-dpng','-r200');

%***********************************************************************
%     fig6 : step 5, two spheres in water (flat beam) and peak versus gap
%***********************************************************************

figure('Position',[50 50 1350 420],'Name','fig6 : step 5')
R=load('res5_flat_water_0sph_g0nm.mat');
Fref=R.fluence; mask=Fref>=thresh*max(Fref(:));
gshow=[0 2000];                             %gaps shown (nm)
for c=1:2
  S=load(['res5_flat_water_2sph_g',num2str(gshow(c)),'nm.mat']);
  E=S.fluence./Fref; E(~mask)=0;
  subplot(1,3,c),imagesc(S.xc*1e6,S.yc*1e6,E');
  colormap(gca,hot); caxis([0 8]); axis image; axis xy
  hold on
  for k=1:S.nbsph
    plot((S.icenter*S.dx+0.5*S.Dsph*cos(theta))*1e6,(S.jsph(k)*S.dy+0.5*S.Dsph*sin(theta))*1e6,'c','LineWidth',1);
  end
  hold off
  axis([7.5 20 8 22]);
  xlabel('x (\mum)'); ylabel('y (\mum)');
  title(['water, gap = ',num2str(gshow(c)/1000),' \mum (flat beam)']);
end
F=load('step5_summary_flat.mat'); Gs=load('step5_summary_gauss.mat');
subplot(1,3,3)
leg={};
for m=1:3
  plot(F.gapvec*1e6,F.peak(m,2:end)/F.peak(m,1),[colvec{m} 'o-'],'LineWidth',1.5); hold on
  plot(Gs.gapvec*1e6,Gs.peak(m,2:end)/Gs.peak(m,1),[colvec{m} 's--'],'LineWidth',1);
  leg=[leg,{[namevec{m},', flat beam'],[namevec{m},', Gaussian beam']}];
end
plot([0 2],[1 1],'g:'); hold off; grid on
ylim([0.85 1.35]);
xlabel('gap (\mum)'); ylabel('jet peak / isolated sphere');
legend(leg,'Location','northwest','FontSize',7);
title('peak of each jet versus gap');
print(gcf,'fig6_gap.png','-dpng','-r200');

disp('Figures saved : fig1_vacuum.png ... fig6_gap.png');
