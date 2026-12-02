%***********************************************************************
%     Comparison of the nanojets for the 3 background media,
%     one figure for 1 sphere and one figure for 3 spheres
%     (needs results_<medium>_<nbsph>sph.mat, produced by fdtd2D_step2
%      with medium = 1, 2, 3 and nbsph = 1, 3 : see run_all_media)
%***********************************************************************

clear
namevec={'air','water','oil'};
colvec={'b','r','k'};

for config=[1 3]                            %number of spheres

figure('Position',[50 50 1400 800],'Name',[num2str(config),' sphere(s)'])

for m=1:3

load(['results_',namevec{m},'_',num2str(config),'sph.mat']);
F=fluence/F0;                               %fluence normalized to the incident one

%     outlines of the spheres (in um)
theta=linspace(0,2*pi,200)';
xcirc=(icenter*dx+0.5*Dsph*cos(theta))*1e6*ones(1,nbsph);
ycirc=(ones(200,1)*jsph*dy+0.5*Dsph*sin(theta)*ones(1,nbsph))*1e6;

%     fluence maps, same colour scale for the 3 media
subplot(2,3,m),imagesc(xc*1e6,yc*1e6,F');
colormap(gca,hot);
shading flat;
caxis([0 7]);
axis image; axis xy
hold on; plot(xcirc,ycirc,'w','LineWidth',1); hold off
xlabel('x (\mum)'); ylabel('y (\mum)');
colorbar
title([num2str(nbsph),' sphere(s), ',namevec{m},' (n_b = ',num2str(nb),')']);

%     nanojet of the middle sphere : axis and transverse profiles
jmid=round(jsph(ceil(nbsph/2)));            %row of the axis of the middle sphere
isurf=round(icenter+0.5*Dsph/dx);           %shadow surface of the sphere
Fax=F(:,jmid);                              %fluence along the axis
[Fmax,imax]=max(Fax(isurf:end));            %peak behind the sphere
imax=imax+isurf-1;
Ftr=F(imax,:);                              %transverse profile at the peak

%     FWHM (transverse) and length (along x) at half maximum
jl=jmid; while jl>1  && Ftr(jl)>=Fmax/2, jl=jl-1; end
jr=jmid; while jr<je && Ftr(jr)>=Fmax/2, jr=jr+1; end
il=imax; while il>1  && Fax(il)>=Fmax/2, il=il-1; end
ir=imax; while ir<ie && Fax(ir)>=Fmax/2, ir=ir+1; end
fwhm(m)=(jr-jl)*dy;
jlength(m)=(ir-il)*dx;
peak(m)=Fmax;
nbs(m)=nb;
xpeak(m)=xc(imax);
dsurf(m)=xc(imax)-(icenter*dx+0.5*Dsph);   %distance from the shadow surface

subplot(2,3,4),plot(xc*1e6,Fax,colvec{m},'LineWidth',1.5); hold on
subplot(2,3,5),plot((yc-yc(jmid))*1e6,Ftr,colvec{m},'LineWidth',1.5); hold on

end

subplot(2,3,4)
plot([1 1]*(icenter*dx-0.5*Dsph)*1e6,[0 7],'k--',[1 1]*(icenter*dx+0.5*Dsph)*1e6,[0 7],'k--');
hold off; grid on
xlabel('x (\mum)'); ylabel('\int|E|^2dt / incident');
legend(namevec,'Location','northwest');
title('fluence along the axis of the middle sphere');

subplot(2,3,5)
hold off; grid on; xlim([-3 3]);
xlabel('y - y_{axis} (\mum)'); ylabel('\int|E|^2dt / incident');
legend(namevec);
title('transverse profile at the jet maximum');

%     summary of the nanojet parameters
subplot(2,3,6)
bar([peak; fwhm/lambda; jlength/lambda; dsurf/lambda]');
set(gca,'XTickLabel',namevec);
grid on
legend('peak / incident','FWHM / \lambda','length / \lambda','distance to surface / \lambda', ...
       'Location','northwest');
title([num2str(nbsph),' sphere(s) : n_{sphere} = ',num2str(nsph),', D = ',num2str(Dsph*1e6),' \mum']);

%     table in the command window
disp(' ');
disp([num2str(nbsph),' sphere(s) - nanojet of the middle sphere']);
disp('medium   n_b    peak   x_peak(um)  dist_surf(um)  FWHM(um)  length(um)');
for m=1:3
  fprintf('%-6s  %5.3f  %5.2f   %7.2f      %7.2f      %6.2f    %6.2f\n', ...
          namevec{m},nbs(m),peak(m),xpeak(m)*1e6,dsurf(m)*1e6,fwhm(m)*1e6,jlength(m)*1e6);
end

end   %loop on the configurations
