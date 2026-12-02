%***********************************************************************
%     CHALLENGE : Fourier spectrum of the electric field along the
%     nanojet axis, and frequency-dependent field enhancement
%
%     For each point x of the axis :
%        Ey(w,x) = FFT of the time trace Ey(t,x)  (same for Ex)
%        G(w,x)  = (|Ey(w,x)|^2 + |Ex(w,x)|^2) / (same in the reference run)
%     G is the spectral intensity enhancement : the spectrum of the
%     source cancels in the ratio, only the response of the spheres stays.
%     Only the band where the source spectrum is > 1 % of its max is used.
%
%     Scale invariance : without material dispersion, Maxwell's equations
%     only depend on D/lambda. A wavelength lambda with D = 4 um gives the
%     same result as lambda = 800 nm with an "equivalent" diameter
%        Deq = D * 800 nm / lambda
%     -> the spectrum of the 10 fs pulse (~710-920 nm) scans the sphere
%        size from ~3.5 to ~4.5 um at 800 nm.
%     The refractive index contrast is m = nsph / nb (air, water, oil).
%
%     Needs resch_<medium>_<nbsph>sph_lossless.mat (see run_challenge)
%***********************************************************************

clear
namevec={'air','water','oil'};
colvec={'b','r','k'};
lamsel=[750 800 850]*1e-9;                  %wavelengths for the table

for config=[1 3]                            %number of spheres

if config==1
  rows=1;                                   %axis of the (middle) sphere
else
  rows=[1 2];                               %middle sphere, lower sphere
end

for m=1:3

%     reference run and run with spheres
R=load(['resch_',namevec{m},'_0sph_lossless.mat']);
S=load(['resch_',namevec{m},'_',num2str(config),'sph_lossless.mat']);

%     frequency axis (zero padding x4 for a smooth spectrum)
Nfft=2^nextpow2(4*S.ntr);
freq=(0:Nfft-1)/(Nfft*S.dtr);
xrec=S.xc(S.irec);                          %x of the recorded points
isurfr=find(xrec>=S.icenter*S.dx+0.5*S.Dsph,1);   %first point behind the sphere

for r=rows

  Ey =squeeze(S.trEy(:,r,:)); Ex =squeeze(S.trEx(:,r,:));
  Eyr=squeeze(R.trEy(:,r,:)); Exr=squeeze(R.trEx(:,r,:));

  P =abs(fft(Ey ,Nfft,2)).^2+abs(fft(Ex ,Nfft,2)).^2;   %spectral intensity
  Pr=abs(fft(Eyr,Nfft,2)).^2+abs(fft(Exr,Nfft,2)).^2;   %reference

  %     useful band : source spectrum (reference, first point) > 1 % of max
  half=1:Nfft/2;
  band=half(Pr(1,half)>0.01*max(Pr(1,half)));
  lam=S.cc./freq(band);                     %vacuum wavelength

  G=P(:,band)./Pr(:,band);                  %spectral enhancement G(x,lambda)

  %     jet behind the sphere : max of G over x for each wavelength
  [Gmax,ipk]=max(G(isurfr:end,:),[],1);
  dpk=xrec(ipk+isurfr-1)-(S.icenter*S.dx+0.5*S.Dsph);   %distance to surface

  res{config,m,r}.lam=lam;
  res{config,m,r}.G=G;
  res{config,m,r}.Gmax=Gmax;
  res{config,m,r}.dpk=dpk;
  res{config,m,r}.xrec=xrec;
  res{config,m,r}.nb=S.nb;

end
Dsph=S.Dsph; nsph=S.nsph; xsurf=S.icenter*S.dx+0.5*S.Dsph;
end

%***********************************************************************
%     Figure 1 : spectral enhancement map G(x,lambda) along the axis
%     of the middle sphere, with the position of the maximum
%***********************************************************************

figure('Position',[30 30 1500 450],'Name',[num2str(config),' sphere(s) : G(x,lambda)'])
for m=1:3
  q=res{config,m,1};
  subplot(1,3,m),imagesc(q.xrec*1e6,q.lam*1e9,q.G');
  colormap(gca,hot);
  shading flat;
  caxis([0 10]);
  axis xy
  hold on
  plot((xsurf+q.dpk)*1e6,q.lam*1e9,'c','LineWidth',1.5);          %position of the max
  plot([1 1]*xsurf*1e6,[min(q.lam) max(q.lam)]*1e9,'w--');        %shadow surface
  hold off
  xlabel('x (\mum)'); ylabel('\lambda (nm)');
  colorbar
  title([num2str(config),' sphere(s), ',namevec{m},' : G(x,\lambda) on the axis']);
end

%***********************************************************************
%     Figure 2 : peak enhancement and jet position versus wavelength,
%     equivalent sphere size and index contrast
%***********************************************************************

figure('Position',[60 60 1300 850],'Name',[num2str(config),' sphere(s) : spectra'])
for m=1:3
  q=res{config,m,1};
  Deq=Dsph*800e-9./q.lam;                   %equivalent diameter at 800 nm

  subplot(2,2,1),plot(q.lam*1e9,q.Gmax,colvec{m},'LineWidth',1.5); hold on
  subplot(2,2,2),plot(q.lam*1e9,q.dpk*1e6,colvec{m},'LineWidth',1.5); hold on
  subplot(2,2,3),plot(Deq*1e6,q.Gmax,colvec{m},'LineWidth',1.5); hold on
  if config==3                              %lower sphere, dashed
    q2=res{config,m,2};
    subplot(2,2,1),plot(q2.lam*1e9,q2.Gmax,[colvec{m} '--'],'LineWidth',1);
    subplot(2,2,2),plot(q2.lam*1e9,q2.dpk*1e6,[colvec{m} '--'],'LineWidth',1);
    subplot(2,2,3),plot(Dsph*800e-9./q2.lam*1e6,q2.Gmax,[colvec{m} '--'],'LineWidth',1);
  end
end
if config==3
  leg={'air, middle','air, outer','water, middle','water, outer','oil, middle','oil, outer'};
else
  leg=namevec;
end
subplot(2,2,1); hold off; grid on
xlabel('\lambda (nm)'); ylabel('max_x G(x,\lambda)');
legend(leg,'Location','best');
title('peak spectral enhancement of the jet');
subplot(2,2,2); hold off; grid on
xlabel('\lambda (nm)'); ylabel('distance to the surface (\mum)');
legend(leg,'Location','best');
title('position of the jet maximum');
subplot(2,2,3); hold off; grid on
xlabel('equivalent diameter D_{eq} = D \times 800 nm / \lambda (\mum)');
ylabel('max_x G');
legend(leg,'Location','best');
title('size dependence (scale invariance), at \lambda = 800 nm');

%     index contrast : peak enhancement at 3 wavelengths
subplot(2,2,4)
mvec=zeros(1,3); Gsel=zeros(3,length(lamsel));
for m=1:3
  q=res{config,m,1};
  mvec(m)=nsph/q.nb;
  for l=1:length(lamsel)
    [~,il]=min(abs(q.lam-lamsel(l)));
    Gsel(m,l)=q.Gmax(il);
  end
end
plot(mvec,Gsel,'o-','LineWidth',1.5);
grid on
xlabel('index contrast m = n_{sphere} / n_b');
ylabel('max_x G');
legend('\lambda = 750 nm','\lambda = 800 nm','\lambda = 850 nm','Location','northwest');
title('peak enhancement versus index contrast');

%***********************************************************************
%     Table in the command window
%***********************************************************************

disp(' ');
disp([num2str(config),' sphere(s) : spectral enhancement of the jet (max over x)']);
disp('medium  sphere   m    lambda(nm)  Deq(um)   Gmax   dist(um)');
for m=1:3
  for r=rows
    q=res{config,m,r};
    if r==1, sname='middle'; else, sname='outer '; end
    for l=1:length(lamsel)
      [~,il]=min(abs(q.lam-lamsel(l)));
      fprintf('%-6s  %s  %4.2f    %5.0f      %4.2f    %5.2f    %5.2f\n', ...
        namevec{m},sname,nsph/q.nb,q.lam(il)*1e9,Dsph*800e-9/q.lam(il)*1e6, ...
        q.Gmax(il),q.dpk(il)*1e6);
    end
  end
end

end
