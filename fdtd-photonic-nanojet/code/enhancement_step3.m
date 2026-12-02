%***********************************************************************
%     STEP 3 : local electric field enhancement
%
%     For each configuration (1 sphere, 3 spheres) and each medium,
%     the fields with spheres are divided point by point by the fields
%     of the reference run (same beam, same medium, no sphere) :
%
%       fluence enhancement  = int|E|^2 dt / int|E|^2 dt (reference)
%       peak enhancement     = max_t |E|^2 / max_t |E|^2 (reference)
%       components           = int Ey^2 dt and int Ex^2 dt, divided by
%                              the reference fluence (same scale)
%
%     Outside the beam the reference is ~0 and the ratio is meaningless :
%     points where the reference fluence < 5 % of its max are masked (grey).
%
%     Needs results_<medium>_<nbsph>sph.mat for nbsph = 0, 1, 3
%     (produced by run_step3)
%***********************************************************************

clear
namevec={'air','water','oil'};
Emaxplot=8;                                 %upper limit of the colour scales
thresh=0.05;                                %mask : reference < 5 % of its max

for config=[1 3]                            %number of spheres

figure('Position',[30 30 1500 900],'Name',[num2str(config),' sphere(s) : enhancement'])

for m=1:3

%     reference run (no sphere) in the same medium
load(['results_',namevec{m},'_0sph.mat']);
Fref=fluence;
I2ref=I2max;
mask=Fref>=thresh*max(Fref(:));             %points inside the beam

%     run with spheres
load(['results_',namevec{m},'_',num2str(config),'sph.mat']);
EnhF=fluence./Fref;                         %fluence enhancement
EnhI=I2max./I2ref;                          %peak intensity enhancement
EnhY=fluencey./Fref;                        %Ey contribution
EnhX=fluencex./Fref;                        %Ex contribution
EnhF(~mask)=NaN; EnhI(~mask)=NaN;           %masked outside the beam
EnhY(~mask)=NaN; EnhX(~mask)=NaN;

%     outlines of the spheres (in um)
theta=linspace(0,2*pi,200)';
xcirc=(icenter*dx+0.5*Dsph*cos(theta))*1e6*ones(1,nbsph);
ycirc=(ones(200,1)*jsph*dy+0.5*Dsph*sin(theta)*ones(1,nbsph))*1e6;

%     zoom window : from the front of the spheres to the end of the box
xzoom=[icenter*dx-0.5*Dsph-0.5e-6, ie*dx]*1e6;
yzoom=[min(jsph)*dy-0.5*Dsph-0.5e-6, max(jsph)*dy+0.5*Dsph+0.5e-6]*1e6;

maps={EnhF,EnhY,EnhX,EnhI};
titles={'fluence enhancement','\int E_y^2dt / ref','\int E_x^2dt / ref','peak |E|^2 enhancement'};
for c=1:4
  subplot(3,4,4*(m-1)+c),h=imagesc(xc*1e6,yc*1e6,maps{c}');
  set(h,'AlphaData',~isnan(maps{c}'));     %masked points transparent
  set(gca,'Color',[0.6 0.6 0.6]);           %... on a grey background
  colormap(gca,hot);
  shading flat;
  caxis([0 Emaxplot]);
  axis image; axis xy
  hold on; plot(xcirc,ycirc,'c','LineWidth',1); hold off
  if c>1
    axis([xzoom yzoom]);                    %zoom on the jets
  end
  xlabel('x (\mum)'); ylabel('y (\mum)');
  colorbar
  title([namevec{m},' : ',titles{c}]);
end

%     enhancement of the jet of each sphere : max behind the sphere,
%     inside the band |y - ysph| < radius
isurf=round(icenter+0.5*Dsph/dx);
rad=round(0.5*Dsph/dy);
for k=1:nbsph
  jband=max(1,round(jsph(k))-rad):min(je,round(jsph(k))+rad);
  zoneF=EnhF(isurf:ie,jband);
  zoneI=EnhI(isurf:ie,jband);
  zoneF(isnan(zoneF))=0; zoneI(isnan(zoneI))=0;
  [maxF(m,k),ind]=max(zoneF(:));
  [ipk,jpk]=ind2sub(size(zoneF),ind);
  xpk(m,k)=xc(ipk+isurf-1);
  maxI(m,k)=max(zoneI(:));
  %     share of Ex in the jet : region where EnhF > half of its max
  jet=zoneF>=maxF(m,k)/2;
  zx=fluencex(isurf:ie,jband); zt=fluence(isurf:ie,jband);
  shareEx(m,k)=sum(zx(jet))/sum(zt(jet));
  %     on the axis Ex is 0 (odd in y) : value at the peak for comparison
  shareExaxis(m,k)=fluencex(ipk+isurf-1,jpk+jband(1)-1)/fluence(ipk+isurf-1,jpk+jband(1)-1);
end

end

%     summary in the command window
disp(' ');
disp([num2str(config),' sphere(s) : enhancement of each jet (with/without sphere)']);
disp('medium  sphere  fluence_enh  peak|E|^2_enh  x_peak(um)  Ex share in jet  Ex share at peak');
for m=1:3
  for k=1:nbsph
    fprintf('%-6s    %d      %6.2f        %6.2f       %6.2f        %5.1f %%          %5.1f %%\n', ...
      namevec{m},k,maxF(m,k),maxI(m,k),xpk(m,k)*1e6,100*shareEx(m,k),100*shareExaxis(m,k));
  end
end

%     bar chart of the enhancements (middle sphere)
kmid=ceil(nbsph/2);
figure('Position',[60 60 700 450],'Name',[num2str(config),' sphere(s) : summary'])
bar([maxF(:,kmid) maxI(:,kmid)]);
set(gca,'XTickLabel',namevec);
grid on
legend('fluence enhancement','peak |E|^2 enhancement','Location','northeast');
ylabel('enhancement (with / without sphere)');
title([num2str(config),' sphere(s) : jet of the middle sphere']);

clear maxF maxI xpk shareEx shareExaxis

end
