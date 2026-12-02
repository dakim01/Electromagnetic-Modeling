%***********************************************************************
%     STEP 5 : interaction between two spheres versus the gap
%
%     For each medium, the two-sphere runs (gap = 0 ... 2 um) are compared
%     with one isolated sphere and with the reference (no sphere) :
%       - fluence enhancement map  EnhF = fluence / fluence(reference)
%       - jet of each sphere (lower sphere ; the upper one is symmetric),
%         measured on its "ridge" (max across the sphere band for each x) :
%           peak, FWHM, distance to the surface, length (criterion of
%           step 4 : EnhF > Xcrit and FWHM < lambda), tilt angle
%       - interference on the symmetry axis y = y0 (between the spheres) :
%         maximum enhancement behind the spheres and its position
%
%     flatbeam = 1 (default) : flat-top illumination, both spheres receive
%     the same light -> only the coupling between the spheres is seen.
%     flatbeam = 0 : Gaussian beam of the sheet (5 um), centered between the
%     spheres -> each sphere is lit more on its inner side (gradient).
%
%     Needs res5_[flat_]<medium>_<nbsph>sph_g<gap>nm.mat (see run_step5)
%***********************************************************************

clearvars -except flatbeam
if ~exist('flatbeam','var')
  flatbeam=1;
end
if flatbeam==1, bname='flat_'; btitle='flat-top beam'; else, bname=''; btitle='Gaussian beam'; end
namevec={'air','water','oil'};
colvec={'b','r','k'};
gapvec=[0 0.25 0.5 1 2]*1e-6;
ng=length(gapvec);
Xcrit=2;                                    %nanojet criterion (step 4)
thresh=0.05;                                %mask : reference < 5 % of its max

figure('Position',[20 20 1600 850],'Name',['Step 5 : enhancement maps versus gap, ',btitle])

for m=1:3

load(['res5_',bname,namevec{m},'_0sph_g0nm.mat']);
Fref=fluence;
mask=Fref>=thresh*max(Fref(:));

for c=0:ng                                  %c=0 : isolated sphere, c>0 : two spheres

if c==0
  load(['res5_',bname,namevec{m},'_1sph_g0nm.mat']);
else
  load(['res5_',bname,namevec{m},'_2sph_g',num2str(round(gapvec(c)*1e9)),'nm.mat']);
end

EnhF=fluence./Fref;
EnhF(~mask)=0;
radc=round(0.5*Dsph/dx);
isurf=round(icenter+0.5*Dsph/dx);
jc=round(je/2);                             %symmetry axis

%     ---- jet of the lower sphere (k=1), on its ridge
jband=max(1,round(jsph(1))-radc):min(je,round(jsph(1))+radc);
ridge=zeros(1,ie); fwhm=inf(1,ie); jr=zeros(1,ie);
for i=isurf:ie
  [ridge(i),jj]=max(EnhF(i,jband));
  jr(i)=jband(jj);
  half=fluence(i,jr(i))/2;
  jl=jr(i); while jl>1  && fluence(i,jl)>=half, jl=jl-1; end
  jh=jr(i); while jh<je && fluence(i,jh)>=half, jh=jh+1; end
  fwhm(i)=(jh-jl)*dy;
end
[pk,ip]=max(ridge);
cond=(ridge>=Xcrit)&(fwhm<lambda);
if cond(ip)                                 %jet region around the peak
  i1=ip; while i1>isurf && cond(i1-1), i1=i1-1; end
  i2=ip; while i2<ie    && cond(i2+1), i2=i2+1; end
  jlen(m,c+1)=(i2-i1+1)*dx;
else                                        %no nanojet : half-max region for the tilt
  i1=ip; while i1>isurf && ridge(i1-1)>=pk/2, i1=i1-1; end
  i2=ip; while i2<ie    && ridge(i2+1)>=pk/2, i2=i2+1; end
  jlen(m,c+1)=0;
end
peak(m,c+1)=pk;
jfwhm(m,c+1)=fwhm(ip);
dist(m,c+1)=xc(ip)-(icenter*dx+0.5*Dsph);
%     tilt of the jet : slope of the ridge, positive = away from the other sphere
p=polyfit(xc(i1:i2),yc(jr(i1:i2)),1);
if c==0
  tilt(m,c+1)=0;                            %isolated sphere : symmetric
else
  tilt(m,c+1)=-atand(p(1));                 %lower sphere : outward = -y
end

%     ---- interference on the symmetry axis (between the two spheres)
if c==0
  cpeak(m,c+1)=NaN; cpos(m,c+1)=NaN;
else
  [cpeak(m,c+1),ic]=max(EnhF(isurf:ie,jc));
  cpos(m,c+1)=xc(ic+isurf-1)-(icenter*dx+0.5*Dsph);
end

%     ---- map
subplot(3,ng+1,(m-1)*(ng+1)+c+1)
h=imagesc(xc*1e6,yc*1e6,EnhF');
colormap(gca,hot);
shading flat;
caxis([0 8]);
axis image; axis xy
axis([icenter*dx*1e6-2.5 xc(end)*1e6 yc(jc)*1e6-7 yc(jc)*1e6+7]);
theta=linspace(0,2*pi,100)';
hold on
for k=1:nbsph
  plot((icenter*dx+0.5*Dsph*cos(theta))*1e6,(jsph(k)*dy+0.5*Dsph*sin(theta))*1e6,'c','LineWidth',1);
end
hold off
if c==0
  title([namevec{m},' : isolated sphere']);
else
  title([namevec{m},' : gap = ',num2str(gapvec(c)*1e6),' \mum']);
end
if c==ng, colorbar; end

end
end

%***********************************************************************
%     Figure 2 : jet parameters versus gap
%***********************************************************************

figure('Position',[60 60 1400 800],'Name',['Step 5 : jet parameters versus gap, ',btitle])
g=gapvec*1e6;
for m=1:3
  subplot(2,3,1),plot(g,peak(m,2:end)/peak(m,1),[colvec{m} 'o-'],'LineWidth',1.5); hold on
  subplot(2,3,2),plot(g,jfwhm(m,2:end)*1e6,[colvec{m} 'o-'],'LineWidth',1.5); hold on
                 plot([g(1) g(end)],[1 1]*jfwhm(m,1)*1e6,[colvec{m} ':']);
  subplot(2,3,3),plot(g,dist(m,2:end)*1e6,[colvec{m} 'o-'],'LineWidth',1.5); hold on
                 plot([g(1) g(end)],[1 1]*dist(m,1)*1e6,[colvec{m} ':']);
  subplot(2,3,4),plot(g,tilt(m,2:end),[colvec{m} 'o-'],'LineWidth',1.5); hold on
  subplot(2,3,5),plot(g,cpeak(m,2:end),[colvec{m} 'o-'],'LineWidth',1.5); hold on
  subplot(2,3,6),plot(g,jlen(m,2:end)*1e6,[colvec{m} 'o-'],'LineWidth',1.5); hold on
                 plot([g(1) g(end)],[1 1]*jlen(m,1)*1e6,[colvec{m} ':']);
end
subplot(2,3,1); plot([g(1) g(end)],[1 1],'g--'); hold off; grid on
xlabel('gap (\mum)'); ylabel('peak / peak of isolated sphere');
legend(namevec,'Location','best'); title('peak enhancement of each jet');
subplot(2,3,2); plot([g(1) g(end)],[1 1]*lambda*1e6,'g--'); hold off; grid on
xlabel('gap (\mum)'); ylabel('FWHM (\mum)');
title('FWHM at the peak (dotted : isolated, green : \lambda)');
subplot(2,3,3); hold off; grid on
xlabel('gap (\mum)'); ylabel('distance to the surface (\mum)');
title('position of the peak (dotted : isolated)');
subplot(2,3,4); hold off; grid on
xlabel('gap (\mum)'); ylabel('tilt (deg), > 0 : outward');
title('tilt of the jets');
subplot(2,3,5); hold off; grid on
xlabel('gap (\mum)'); ylabel('max enhancement on y = y_0');
title('interference between the spheres (symmetry axis)');
subplot(2,3,6); hold off; grid on
xlabel('gap (\mum)'); ylabel('length (\mum)');
title(['nanojet length (enh > ',num2str(Xcrit),', FWHM < \lambda ; dotted : isolated)']);

%***********************************************************************
%     Table in the command window
%***********************************************************************

disp(' ');
disp(['Step 5 (',btitle,') : jet of each sphere (lower one) and symmetry axis, versus gap']);
disp('medium   gap(um)  peak  peak/iso  FWHM(um)  dist(um)  length(um)  tilt(deg)  axis peak  axis dist(um)');
for m=1:3
  fprintf('%-6s  isolated  %5.2f   1.00     %5.2f     %5.2f     %5.2f        -          -          -\n', ...
    namevec{m},peak(m,1),jfwhm(m,1)*1e6,dist(m,1)*1e6,jlen(m,1)*1e6);
  for c=1:ng
    fprintf('%-6s    %4.2f    %5.2f   %4.2f     %5.2f     %5.2f     %5.2f      %5.1f      %5.2f      %5.2f\n', ...
      namevec{m},gapvec(c)*1e6,peak(m,c+1),peak(m,c+1)/peak(m,1),jfwhm(m,c+1)*1e6, ...
      dist(m,c+1)*1e6,jlen(m,c+1)*1e6,tilt(m,c+1),cpeak(m,c+1),cpos(m,c+1)*1e6);
  end
end

%     summary saved for make_report_figures
if flatbeam==1, sname='step5_summary_flat.mat'; else, sname='step5_summary_gauss.mat'; end
save(sname,'gapvec','namevec','peak','jfwhm','dist','tilt','cpeak','cpos','jlen');
disp(['Summary saved in ',sname]);
