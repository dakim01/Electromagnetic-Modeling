%***********************************************************************
%     STEP 4 : quantitative analysis
%
%     1) Joule heating in the absorbing spheres
%        U(x,y) = int sigma E^2 dt       (J/m^3, heating density)
%        W      = sum U dx dy             (J/m, absorbed energy per unit
%                                          length of the 2D "sphere")
%        Absorption efficiency of each sphere :
%        Qabs = W / (incident energy crossing its diameter D)
%        incident energy per unit area = int E x H dt = (nb/eta0) int E^2 dt,
%        taken from the reference run (no sphere) at the sphere position.
%
%     2) Nanojet criterion (on the "ridge" of each jet : for each x behind
%        the sphere, the maximum across the sphere band) :
%          - fluence enhancement (with / without sphere) > Xcrit
%          - transverse FWHM < lambda
%        The jet is the continuous region around the peak satisfying both.
%        Length, minimum FWHM, peak and working distance (start of the jet
%        - shadow surface of the sphere) are measured.
%
%     Needs res4_<medium>_<nbsph>sph_<absorption>.mat (see run_step4)
%***********************************************************************

clear
namevec={'air','water','oil'};
absname={'lossless','weak','strong'};
colvec={'b','r','k'};
Xcrit=2;                                    %intensity criterion (x incident)
thresh=0.05;                                %mask : reference < 5 % of its max

for config=[1 3]                            %number of spheres

for m=1:3

%     reference run (no sphere) in this medium
load(['res4_',namevec{m},'_0sph_lossless.mat']);
Fref=fluence;
mask=Fref>=thresh*max(Fref(:));

for a=1:3

load(['res4_',namevec{m},'_',num2str(config),'sph_',absname{a},'.mat']);

radc=round(0.5*Dsph/dx);                    %radius in cells
isurf=round(icenter+0.5*Dsph/dx);           %shadow surface (x index)
icen=round(icenter);                        %center of the spheres (x index)
EnhF=fluence./Fref;
EnhF(~mask)=0;

for k=1:nbsph
  jband=max(1,round(jsph(k))-radc):min(je,round(jsph(k))+radc);

  %     ---- 1) Joule heating of sphere k
  Uk=Ujoule(:,jband);
  W(m,a,k)=sum(Uk(:))*dx*dy;                         %J/m
  Winc(m,a,k)=sum(Fref(icen,jband))*dy*nb/etaz;      %J/m (incident on D)
  Qabs(m,a,k)=W(m,a,k)/Winc(m,a,k);

  %     ---- 2) nanojet criterion on the ridge of the jet
  ridge=zeros(1,ie); fwhm=inf(1,ie);
  for i=isurf:ie
    [ridge(i),jj]=max(EnhF(i,jband));
    jr=jband(jj);
    half=fluence(i,jr)/2;
    jl=jr; while jl>1  && fluence(i,jl)>=half, jl=jl-1; end
    jh=jr; while jh<je && fluence(i,jh)>=half, jh=jh+1; end
    fwhm(i)=(jh-jl)*dy;
  end
  ridgeall{config,m,a,k}=ridge;
  fwhmall{config,m,a,k}=fwhm;
  peak(m,a,k)=max(ridge);
  cond=(ridge>=Xcrit)&(fwhm<lambda);
  if any(cond)
    [~,ip]=max(ridge.*cond);                %highest point satisfying both
    i1=ip; while i1>isurf && cond(i1-1), i1=i1-1; end
    i2=ip; while i2<ie    && cond(i2+1), i2=i2+1; end
    isjet(m,a,k)=1;
    jlen(m,a,k)=(i2-i1+1)*dx;
    jfwhm(m,a,k)=min(fwhm(i1:i2));
    jwd(m,a,k)=xc(i1)-(icenter*dx+0.5*Dsph);
  else
    isjet(m,a,k)=0; jlen(m,a,k)=0; jfwhm(m,a,k)=min(fwhm); jwd(m,a,k)=NaN;
  end
end

%     heating maps kept for the figure
Umap{m,a}=Ujoule;
Phi0(m)=Fref(icen,round(je/2))*nb/etaz;     %incident energy per area on axis

end
end

%***********************************************************************
%     Figure 1 : Joule heating density, normalized by the incident
%     energy per unit area on the beam axis (unit : 1/um)
%***********************************************************************

theta=linspace(0,2*pi,200)';
xcirc=(icenter*dx+0.5*Dsph*cos(theta))*1e6*ones(1,nbsph);
ycirc=(ones(200,1)*jsph*dy+0.5*Dsph*sin(theta)*ones(1,nbsph))*1e6;
xzoom=[icenter*dx-0.5*Dsph-0.3e-6, icenter*dx+0.5*Dsph+0.3e-6]*1e6;
yzoom=[min(jsph)*dy-0.5*Dsph-0.3e-6, max(jsph)*dy+0.5*Dsph+0.3e-6]*1e6;

figure('Position',[30 30 1000 900],'Name',[num2str(config),' sphere(s) : Joule heating'])
for m=1:3
  for a=2:3
    Un=Umap{m,a}/Phi0(m)*1e-6;              %heating / incident fluence (1/um)
    Umaxa=max(max([Umap{1,a}(:)/Phi0(1) Umap{2,a}(:)/Phi0(2) Umap{3,a}(:)/Phi0(3)]))*1e-6;
    subplot(3,2,2*(m-1)+a-1),imagesc(xc*1e6,yc*1e6,Un');
    colormap(gca,hot);
    shading flat;
    caxis([0 Umaxa]);                       %same scale for the 3 media
    axis image; axis xy
    axis([xzoom yzoom]);
    hold on; plot(xcirc,ycirc,'c','LineWidth',1); hold off
    xlabel('x (\mum)'); ylabel('y (\mum)');
    colorbar
    title([namevec{m},', ',absname{a},' (\kappa = ',num2str(0.01*10^(a-2)), ...
           ') : U / \Phi_{inc} (\mum^{-1})']);
  end
end

%***********************************************************************
%     Figure 2 : absorption efficiency Qabs
%***********************************************************************

figure('Position',[60 60 1200 420],'Name',[num2str(config),' sphere(s) : absorption'])
kmid=ceil(nbsph/2);
for a=2:3
  subplot(1,3,a-1)
  bar(squeeze(Qabs(:,a,kmid)));
  set(gca,'XTickLabel',namevec);
  grid on
  ylabel('Q_{abs} = W / W_{inc}');
  title([num2str(config),' sphere(s), ',absname{a},' : middle sphere']);
end
if nbsph>1
  subplot(1,3,3)
  bar([squeeze(Qabs(:,2,:)) squeeze(Qabs(:,3,:))]);
  set(gca,'XTickLabel',namevec);
  grid on
  legend('weak, sphere 1','weak, sphere 2','weak, sphere 3', ...
         'strong, sphere 1','strong, sphere 2','strong, sphere 3','Location','northeastoutside');
  ylabel('Q_{abs}');
  title('3 spheres : each sphere');
end

%***********************************************************************
%     Figure 3 : nanojet criterion along the ridge of the middle jet
%***********************************************************************

figure('Position',[90 90 1400 700],'Name',[num2str(config),' sphere(s) : nanojet criterion'])
for m=1:3
  subplot(2,3,m)
  for a=1:3
    plot(xc*1e6,ridgeall{config,m,a,kmid},colvec{a},'LineWidth',1.5); hold on
  end
  plot([xc(1) xc(end)]*1e6,[Xcrit Xcrit],'g--','LineWidth',1);
  hold off; grid on
  xlim([(icenter*dx+0.5*Dsph)*1e6-0.5, xc(end)*1e6]);
  xlabel('x (\mum)'); ylabel('enhancement (ridge)');
  legend([absname,{'criterion'}],'Location','northeast');
  title([num2str(config),' sphere(s), ',namevec{m},' : peak of the jet']);

  subplot(2,3,m+3)
  for a=1:3
    plot(xc*1e6,fwhmall{config,m,a,kmid}/lambda,colvec{a},'LineWidth',1.5); hold on
  end
  plot([xc(1) xc(end)]*1e6,[1 1],'g--','LineWidth',1);
  hold off; grid on
  xlim([(icenter*dx+0.5*Dsph)*1e6-0.5, xc(end)*1e6]); ylim([0 3]);
  xlabel('x (\mum)'); ylabel('FWHM / \lambda');
  legend([absname,{'FWHM = \lambda'}],'Location','northeast');
  title([namevec{m},' : transverse width of the jet']);
end

%***********************************************************************
%     Table in the command window
%***********************************************************************

disp(' ');
disp([num2str(config),' sphere(s) : criterion enhancement > ',num2str(Xcrit), ...
      ' and FWHM < lambda = ',num2str(lambda*1e9),' nm']);
disp('medium absorption sphere  peak  minFWHM(um) length(um) dist(um) nanojet  Qabs');
for m=1:3
  for a=1:3
    for k=1:nbsph
      if isjet(m,a,k)
        fprintf('%-6s %-9s   %d   %5.2f    %5.2f      %5.2f     %5.2f    yes   %5.3f\n', ...
          namevec{m},absname{a},k,peak(m,a,k),jfwhm(m,a,k)*1e6,jlen(m,a,k)*1e6, ...
          max(jwd(m,a,k),0)*1e6,Qabs(m,a,k));
      else
        fprintf('%-6s %-9s   %d   %5.2f      -          -         -      no    %5.3f\n', ...
          namevec{m},absname{a},k,peak(m,a,k),Qabs(m,a,k));
      end
    end
  end
end

clear W Winc Qabs peak isjet jlen jfwhm jwd Umap Phi0

end
