%***********************************************************************
%     2-D FDTD TE code with PML absorbing boundary conditions
%***********************************************************************
%
%     Program author: Susan C. Hagness
%                     Department of Electrical and Computer Engineering
%                     University of Wisconsin-Madison
%                     1415 Engineering Drive
%                     Madison, WI 53706-1691
%                     hagness@engr.wisc.edu
%
%     Copyright 2005
%
%     Modified for the Nanophotonic 2D project (JP Colombier, M2)
%
%     OPTION 2 : Photonic nanojet induced by a dielectric sphere
%
%     STEP 1 : propagation of a Gaussian laser pulse (in time and in y)
%              in vacuum along the x-direction. TE mode : Ey, Ex, Hz.
%              Plot of the E, H fields and of the intensity.
%     STEP 2 : dielectric spheres (circles in 2D = infinite cylinders along z)
%              at the center of the box : 3 touching spheres stacked
%              vertically (along y), or a single sphere (nbsph = 1).
%              Time-integrated intensity
%              (fluence) to visualize the nanojets.
%              Background medium : 1 = air, 2 = water, 3 = immersion oil
%              (the PML is matched to the background medium)
%     STEP 3 : local electric field enhancement. During the run we store
%              - fluence  = int |E|^2 dt      (total)
%              - fluencex = int Ex^2 dt, fluencey = int Ey^2 dt (components)
%              - I2max    = max over time of |E|^2 (peak intensity)
%              nbsph = 0 gives the reference run (same beam, no sphere) :
%              enhancement = (with spheres) / (reference), point by point.
%     STEP 4 : absorbing spheres and Joule heating. The sphere keeps n = 1.6
%              and gets an extinction coefficient kappa :
%                 eps = (n + i kappa)^2  ->  epsr = n^2 - kappa^2
%                                            sigma = 2 n kappa omega eps0
%              absorb = 1 : lossless, 2 : weak (kappa = 0.01),
%                       3 : strong (kappa = 0.1)
%              Joule heating density accumulated during the run
%              (real time-domain fields : U = int sigma E^2 dt, the 1/2
%              of the sheet belongs to the phasor form)
%
%     lambda = 800 nm, pulse duration deltat = 10 fs, beam width deltay = 5 um
%     Grid : 400 x 400 cells, dx = dy = lambda/16 = lambda/(10*nsph)
%     Boundary conditions : split-field Berenger PML (Hagness code)
%
%     CHALLENGE : Fourier spectrum of the electric field along the nanojet
%              axis. The time traces of Ey and Ex are recorded along two
%              lines y = const (axis of the middle sphere, axis of the
%              lower sphere), from the center of the spheres to the end
%              of the box, every nskip time steps. The same lines are
%              recorded in the reference run (nbsph = 0).
%              -> spectrum_challenge computes the spectral enhancement
%                 G(lambda,x) = |E(w,x)|^2 / |Eref(w,x)|^2
%
%     STEP 5 : interaction between spheres. The spheres of the column are
%              separated by a gap (edge to edge) : distance between the
%              centers = Dsph + gap. Two spheres (nbsph = 2), side by side
%              along y, the beam centered between them ; gap = 0 to 2 um.
%              -> analysis_step5 : peak, FWHM, position and tilt of each
%                 jet, and the interference on the symmetry axis, versus gap.
%
%     To execute this M-file, type "fdtd2D_step5" at the MATLAB prompt.
%     Step 5 : type "run_step5", then "analysis_step5".
%     Challenge : type "run_challenge", then "spectrum_challenge".
%     Step 4 : type "run_step4" (all media, 1 and 3 spheres, 3 absorptions
%     + references), then "analysis_step4" (Joule heating, nanojet criterion).
%     Step 3 : type "run_step3" (0, 1 and 3 spheres, each in air, water
%     and oil : 9 runs, results saved in results_<medium>_<nbsph>sph.mat),
%     then "enhancement_step3" to plot the enhancement maps.
%     ("compare_media" from step 2 still works on the same result files)
%     lbmap.m must be in the same folder (colormap).
%
%***********************************************************************

clearvars -except medium nbsph absorb showplots gap flatbeam   %keep them when called from the run_ scripts

%***********************************************************************
%     Fundamental constants
%***********************************************************************

cc=2.99792458e8;            %speed of light in free space
muz=4.0*pi*1.0e-7;          %permeability of free space
epsz=1.0/(cc*cc*muz);       %permittivity of free space
etaz=sqrt(muz/epsz);

lambda=800.0e-9;            %center wavelength of source excitation
freq=cc/lambda;             %center frequency of source excitation
omega=2.0*pi*freq;

%***********************************************************************
%     Background medium (try medium = 1, 2, 3 in sequence)
%***********************************************************************

if ~exist('medium','var')
  medium=1;                 %1 : air, 2 : water, 3 : immersion oil
end
nbvec=[1.0 1.33 1.515];     %refractive indices of the background media
namevec={'air','water','oil'};
nb=nbvec(medium);           %background refractive index
epsb=nb^2;                  %background relative permittivity
etab=etaz/nb;               %impedance of the background medium

%***********************************************************************
%     Grid parameters
%***********************************************************************

ie=400;           %number of grid cells in x-direction (Nx)
%     beam profile in y : flatbeam = 0 : Gaussian (deltay = 5 um, 20 um box)
%                         flatbeam = 1 : flat top (super-Gaussian), taller
%                         box (30 um) -> uniform illumination of all spheres
if ~exist('flatbeam','var')
  flatbeam=0;
end
if flatbeam==1
  je=600;         %number of grid cells in y-direction (Ny) : 30 um
else
  je=400;         %number of grid cells in y-direction (Ny) : 20 um
end

ib=ie+1;
jb=je+1;

dx=lambda/16;     %space increment : lambda/(10*nsph) to resolve lambda inside the sphere
dy=dx;
dt=dx/(2.0*cc);   %time step (Courant number 0.5)

Lx=ie*dx;         %box length in x (= 20 um)
Ly=je*dy;         %box length in y (20 um, or 30 um for the flat beam)

is=26;            %x-location of the source line (soft source on Ey)

nmax=round(1500*nb);  %total number of time steps (light is nb times slower)

iebc=8;           %thickness of left and right PML region
jebc=8;           %thickness of front and back PML region
rmax=1.0e-7;
orderbc=2;
ibbc=iebc+1;
jbbc=jebc+1;
iefbc=ie+2*iebc;
jefbc=je+2*jebc;
ibfbc=iefbc+1;
jbfbc=jefbc+1;

%***********************************************************************
%     Material parameters
%***********************************************************************

media=2;          %1 : background, 2 : dielectric sphere

nsph=1.6;         %refractive index of the sphere (polystyrene ~ 1.59)
Dsph=4.0e-6;      %diameter of each sphere (= 5 lambda)
if ~exist('nbsph','var')
  nbsph=2;        %number of spheres, stacked along y
end               %(0 = reference without sphere, 1, 2 or 3)
if ~exist('gap','var')
  gap=0.5e-6;     %gap between the spheres, edge to edge (m)
end
if nbsph==0
  jline=round(je/2);   %axis used for the plots of the reference run
else
  jline=[];            %defined after the geometry (axis of each sphere)
end

%     absorption of the spheres (try absorb = 1, 2, 3)
if ~exist('absorb','var')
  absorb=1;       %challenge : lossless by default
end
kapvec=[0 0.01 0.1];                   %extinction coefficient kappa
absname={'lossless','weak','strong'};
kap=kapvec(absorb);
sigsph=2*nsph*kap*omega*epsz;          %conductivity of the spheres (S/m)

eps=[epsb nsph^2-kap^2];   %medium 1 = background, medium 2 = spheres
sig=[0.0 sigsph];          %conductivity : losses only in the spheres

%     display the animation (set showplots=0 for long batches of runs)
if ~exist('showplots','var')
  showplots=1;
end
mur=[1.0 1.0];
sim=[0.0 0.0];

%***********************************************************************
%     Wave excitation
%***********************************************************************

E0=1.0;           %amplitude of the incident field
deltat=10.0e-15;  %pulse duration (half width at 1/e)
t0=3*deltat;      %delay of the pulse peak (smooth turn on)
deltay=5.0e-6;    %beam width (half width at 1/e)
y0=Ly/2;          %beam centered in the box

%     temporal envelope x carrier
source=zeros(1,nmax);
for n=1:nmax
  t=n*dt;
  source(n)=E0*exp(-((t-t0)/deltat)^2)*sin(omega*t);
end

%     transverse (y) Gaussian profile at the Ey nodes, y=(j-0.5)*dy
ysrc=((1:je)-0.5)*dy;
if flatbeam==1
  deltayf=12.0e-6;                       %half width of the flat top
  yprof=exp(-((ysrc-y0)/deltayf).^6);    %super-Gaussian (order 6) : flat over ~ +-9 um
else
  yprof=exp(-((ysrc-y0)/deltay).^2);
end

%***********************************************************************
%     Field arrays
%***********************************************************************

ex=zeros(ie,jb);           %fields in main grid 
ey=zeros(ib,je);
hz=zeros(ie,je);

exbcf=zeros(iefbc,jebc);   %fields in front PML region
eybcf=zeros(ibfbc,jebc);
hzxbcf=zeros(iefbc,jebc);
hzybcf=zeros(iefbc,jebc);

exbcb=zeros(iefbc,jbbc);   %fields in back PML region
eybcb=zeros(ibfbc,jebc);
hzxbcb=zeros(iefbc,jebc);
hzybcb=zeros(iefbc,jebc);

exbcl=zeros(iebc,jb);      %fields in left PML region
eybcl=zeros(iebc,je);
hzxbcl=zeros(iebc,je);
hzybcl=zeros(iebc,je);

exbcr=zeros(iebc,jb);      %fields in right PML region
eybcr=zeros(ibbc,je);
hzxbcr=zeros(iebc,je);
hzybcr=zeros(iebc,je);

%***********************************************************************
%     Updating coefficients
%***********************************************************************

for i=1:media
  eaf  =dt*sig(i)/(2.0*epsz*eps(i));
  ca(i)=(1.0-eaf)/(1.0+eaf);
  cb(i)=dt/epsz/eps(i)/dx/(1.0+eaf);
  haf  =dt*sim(i)/(2.0*muz*mur(i));
  da(i)=(1.0-haf)/(1.0+haf);
  db(i)=dt/muz/mur(i)/dx/(1.0+haf);
end

%***********************************************************************
%     Geometry specification (main grid)
%***********************************************************************

%     Initialize entire main grid to free space

caex(1:ie,1:jb)=ca(1);     
cbex(1:ie,1:jb)=cb(1);

caey(1:ib,1:je)=ca(1);
cbey(1:ib,1:je)=cb(1);

dahz(1:ie,1:je)=da(1);
dbhz(1:ie,1:je)=db(1);

%     Add the dielectric spheres : column of nbsph spheres centered in the
%     box, distance between centers = Dsph + gap (gap = 0 : touching)
%     (ex at (i+1/2,j), ey at (i,j+1/2) : each component tested at its own position)

rad=Dsph/(2*dx);  % radius of the spheres in cells
icenter=ie/2;     % i-coordinate of the centers (same for all spheres)
jcenter=je/2;     % j-coordinate of the middle of the column
jsph=jcenter+((1:nbsph)-(nbsph+1)/2)*(2*rad+gap/dy);   % j-coordinates of the centers

for k=1:nbsph
for i=1:ie
for j=1:jb
  dist2=(i+0.5-icenter)^2 + (j-jsph(k))^2;
  if dist2 <= rad^2
     caex(i,j)=ca(2);
     cbex(i,j)=cb(2);
  end
end
end
for i=1:ib
for j=1:je
  dist2=(i-icenter)^2 + (j+0.5-jsph(k))^2;
  if dist2 <= rad^2
     caey(i,j)=ca(2);
     cbey(i,j)=cb(2);
  end
end
end
end

if nbsph>0
  jline=round(jsph);   %axis of each sphere for the plots
end

%     conductivity at the cell centres (i+1/2,j+1/2), for the Joule heating
sigc=zeros(ie,je);
for k=1:nbsph
for i=1:ie
for j=1:je
  if (i+0.5-icenter)^2 + (j+0.5-jsph(k))^2 <= rad^2
     sigc(i,j)=sigsph;
  end
end
end
end

%     outlines of the spheres for the plots (in um), one column per sphere
theta=linspace(0,2*pi,200)';
xcirc=(icenter*dx+0.5*Dsph*cos(theta))*1e6*ones(1,nbsph);
ycirc=(ones(200,1)*jsph*dy+0.5*Dsph*sin(theta)*ones(1,nbsph))*1e6;

%***********************************************************************
%     Fill the PML regions
%
%     PML theory describes a continuous grading of the material properties
%     over the PML region.  In the FDTD grid it is necessary to discretize
%     the grading by averaging the material properties over a grid cell 
%     width centered on each field component.  As an example of the 
%     implementation of this averaging, we take the integral of the 
%     continuous sigma(x) in the PML region
%   
%         sigma_i = integral(sigma(x))/dx
%   
%     where the integral is over a single grid cell width in x, and is 
%     bounded by x1 and x2.  Applying this to the polynomial grading of 
%     Equation 7.60a produces
%
%         sigma_i = sigmam/(dx*(m+1)*d^m)*(x2^(m+1)-x1^(m+1))
%
%     where sigmam is the maximum value of sigma as described by Equation 
%     7.62.  In the code below, the coefficient in the expression for
%     sigma_i is denoted "bcfactor".
%         
%     The definitions of x1 and x2 depend on the position of the field 
%     component within the grid cell.  We have either
%
%         x1 = (i-0.5)*dx,  x2 = (i+0.5)*dx
%  
%     or
%  
%         x1 = (i)*dx,      x2 = (i+1)*dx
%
%     where i varies over the PML region.
%  
%***********************************************************************

delbc=iebc*dx;
sigmam=-log(rmax)*(orderbc+1)/(2*etab*delbc);   %Eq. 7.62, with the background impedance
bcfactor=sigmam/(dx*(orderbc+1)*(delbc^orderbc));  

%     FRONT region 

caexbcf(1:iefbc,1)=1.0;
cbexbcf(1:iefbc,1)=0.0;
for j=2:jebc
  y1=(jebc-j+1.5)*dx;
  y2=(jebc-j+0.5)*dx;
  sigmay=bcfactor*(y1^(orderbc+1)-y2^(orderbc+1));
  ca1=exp(-sigmay*dt/(epsz*epsb));
  cb1=(1.0-ca1)/(sigmay*dx);
  caexbcf(1:iefbc,j)=ca1;
  cbexbcf(1:iefbc,j)=cb1;
end
sigmay = bcfactor*(0.5*dx)^(orderbc+1);
ca1=exp(-sigmay*dt/(epsz*epsb));
cb1=(1-ca1)/(sigmay*dx);
caex(1:ie,1)=ca1;
cbex(1:ie,1)=cb1;
caexbcl(1:iebc,1)=ca1;
cbexbcl(1:iebc,1)=cb1;
caexbcr(1:iebc,1)=ca1;
cbexbcr(1:iebc,1)=cb1;

for j=1:jebc
  y1=(jebc-j+1)*dx;
  y2=(jebc-j)*dx;
  sigmay=bcfactor*(y1^(orderbc+1)-y2^(orderbc+1));
  sigmays=sigmay*(muz/(epsz*epsb));
  da1=exp(-sigmays*dt/muz);
  db1=(1-da1)/(sigmays*dx);
  dahzybcf(1:iefbc,j)=da1;
  dbhzybcf(1:iefbc,j)=db1;
  caeybcf(1:ibfbc,j)=ca(1);
  cbeybcf(1:ibfbc,j)=cb(1);
  dahzxbcf(1:iefbc,j)=da(1);
  dbhzxbcf(1:iefbc,j)=db(1);
end

%     BACK region 

caexbcb(1:iefbc,jbbc)=1.0;
cbexbcb(1:iefbc,jbbc)=0.0;
for j=2:jebc
  y1=(j-0.5)*dx;
  y2=(j-1.5)*dx;
  sigmay=bcfactor*(y1^(orderbc+1)-y2^(orderbc+1));
  ca1=exp(-sigmay*dt/(epsz*epsb));
  cb1=(1-ca1)/(sigmay*dx);
  caexbcb(1:iefbc,j)=ca1;
  cbexbcb(1:iefbc,j)=cb1;
end
sigmay = bcfactor*(0.5*dx)^(orderbc+1);
ca1=exp(-sigmay*dt/(epsz*epsb));
cb1=(1-ca1)/(sigmay*dx);
caex(1:ie,jb)=ca1;
cbex(1:ie,jb)=cb1;
caexbcl(1:iebc,jb)=ca1;
cbexbcl(1:iebc,jb)=cb1;
caexbcr(1:iebc,jb)=ca1;
cbexbcr(1:iebc,jb)=cb1;

for j=1:jebc
  y1=j*dx;
  y2=(j-1)*dx;
  sigmay=bcfactor*(y1^(orderbc+1)-y2^(orderbc+1));
  sigmays=sigmay*(muz/(epsz*epsb));
  da1=exp(-sigmays*dt/muz);
  db1=(1-da1)/(sigmays*dx);
  dahzybcb(1:iefbc,j)=da1;
  dbhzybcb(1:iefbc,j)=db1;
  caeybcb(1:ibfbc,j)=ca(1);
  cbeybcb(1:ibfbc,j)=cb(1);
  dahzxbcb(1:iefbc,j)=da(1);
  dbhzxbcb(1:iefbc,j)=db(1);
end

%     LEFT region 

caeybcl(1,1:je)=1.0;
cbeybcl(1,1:je)=0.0;
for i=2:iebc
  x1=(iebc-i+1.5)*dx;
  x2=(iebc-i+0.5)*dx;
  sigmax=bcfactor*(x1^(orderbc+1)-x2^(orderbc+1));
  ca1=exp(-sigmax*dt/(epsz*epsb));
  cb1=(1-ca1)/(sigmax*dx);
  caeybcl(i,1:je)=ca1;
  cbeybcl(i,1:je)=cb1;
  caeybcf(i,1:jebc)=ca1;
  cbeybcf(i,1:jebc)=cb1;
  caeybcb(i,1:jebc)=ca1;
  cbeybcb(i,1:jebc)=cb1;
end
sigmax=bcfactor*(0.5*dx)^(orderbc+1);
ca1=exp(-sigmax*dt/(epsz*epsb));
cb1=(1-ca1)/(sigmax*dx);
caey(1,1:je)=ca1;
cbey(1,1:je)=cb1;
caeybcf(iebc+1,1:jebc)=ca1;
cbeybcf(iebc+1,1:jebc)=cb1;
caeybcb(iebc+1,1:jebc)=ca1;
cbeybcb(iebc+1,1:jebc)=cb1;

for i=1:iebc
  x1=(iebc-i+1)*dx;
  x2=(iebc-i)*dx;
  sigmax=bcfactor*(x1^(orderbc+1)-x2^(orderbc+1));
  sigmaxs=sigmax*(muz/(epsz*epsb));
  da1=exp(-sigmaxs*dt/muz);
  db1=(1-da1)/(sigmaxs*dx);
  dahzxbcl(i,1:je)=da1;
  dbhzxbcl(i,1:je)=db1;
  dahzxbcf(i,1:jebc)=da1;
  dbhzxbcf(i,1:jebc)=db1;
  dahzxbcb(i,1:jebc)=da1;
  dbhzxbcb(i,1:jebc)=db1;
  caexbcl(i,2:je)=ca(1);
  cbexbcl(i,2:je)=cb(1);
  dahzybcl(i,1:je)=da(1);
  dbhzybcl(i,1:je)=db(1);
end

%     RIGHT region 

caeybcr(ibbc,1:je)=1.0;
cbeybcr(ibbc,1:je)=0.0;
for i=2:iebc
  x1=(i-0.5)*dx;
  x2=(i-1.5)*dx;
  sigmax=bcfactor*(x1^(orderbc+1)-x2^(orderbc+1));
  ca1=exp(-sigmax*dt/(epsz*epsb));
  cb1=(1-ca1)/(sigmax*dx);
  caeybcr(i,1:je)=ca1;
  cbeybcr(i,1:je)=cb1;
  caeybcf(i+iebc+ie,1:jebc)=ca1;
  cbeybcf(i+iebc+ie,1:jebc)=cb1;
  caeybcb(i+iebc+ie,1:jebc)=ca1;
  cbeybcb(i+iebc+ie,1:jebc)=cb1;
end
sigmax=bcfactor*(0.5*dx)^(orderbc+1);
ca1=exp(-sigmax*dt/(epsz*epsb));
cb1=(1-ca1)/(sigmax*dx);
caey(ib,1:je)=ca1;
cbey(ib,1:je)=cb1;
caeybcf(iebc+ib,1:jebc)=ca1;
cbeybcf(iebc+ib,1:jebc)=cb1;
caeybcb(iebc+ib,1:jebc)=ca1;
cbeybcb(iebc+ib,1:jebc)=cb1;

for i=1:iebc
  x1=i*dx;
  x2=(i-1)*dx;
  sigmax=bcfactor*(x1^(orderbc+1)-x2^(orderbc+1));
  sigmaxs=sigmax*(muz/(epsz*epsb));
  da1=exp(-sigmaxs*dt/muz);
  db1=(1-da1)/(sigmaxs*dx);
  dahzxbcr(i,1:je) = da1;
  dbhzxbcr(i,1:je) = db1;
  dahzxbcf(i+ie+iebc,1:jebc)=da1;
  dbhzxbcf(i+ie+iebc,1:jebc)=db1;
  dahzxbcb(i+ie+iebc,1:jebc)=da1;
  dbhzxbcb(i+ie+iebc,1:jebc)=db1;
  caexbcr(i,2:je)=ca(1);
  cbexbcr(i,2:je)=cb(1);
  dahzybcr(i,1:je)=da(1);
  dbhzybcr(i,1:je)=db(1);
end

xc=((1:ie)-0.5)*dx;    %x of the cell centres
yc=((1:je)-0.5)*dy;    %y of the cell centres

fluence=zeros(ie,je);                    %time-integrated |E|^2
fluencex=zeros(ie,je);                   %time-integrated Ex^2
fluencey=zeros(ie,je);                   %time-integrated Ey^2
I2max=zeros(ie,je);                      %max over time of |E|^2

%     time traces along the jet axis (challenge)
nskip=2;                                 %record every nskip time steps
dtr=nskip*dt;                            %sampling time of the traces
ntr=floor(nmax/nskip);                   %number of recorded samples
irec=round(ie/2):ie;                     %from the center of the spheres to the end
jrec=[round(je/2) round(je/2-Dsph/dy)];  %axis of middle sphere, axis of lower sphere
trEy=zeros(length(irec),2,ntr);
trEx=zeros(length(irec),2,ntr);
Ujoule=zeros(ie,je);                     %Joule heating density int sigma E^2 dt (J/m^3)
iprobe=round(3.0e-6/dx);                 %probe on the axis at x = 3 um, between
                                         %source and spheres : incident fluence
                                         %(the reflected pulse arrives later)

if showplots==1
  figure('Position',[50 50 1400 800])
end

%***********************************************************************
%     BEGIN TIME-STEPPING LOOP
%***********************************************************************

for n=1:nmax

%***********************************************************************
%     Update electric fields (EX and EY) in main grid
%***********************************************************************

ex(:,2:je)=caex(:,2:je).*ex(:,2:je)+...
           cbex(:,2:je).*(hz(:,2:je)-hz(:,1:je-1));

ey(2:ie,:)=caey(2:ie,:).*ey(2:ie,:)+...
           cbey(2:ie,:).*(hz(1:ie-1,:)-hz(2:ie,:));

%***********************************************************************
%     Update EX in PML regions
%***********************************************************************

%     FRONT

exbcf(:,2:jebc)=caexbcf(:,2:jebc).*exbcf(:,2:jebc)-...  
  cbexbcf(:,2:jebc).*(hzxbcf(:,1:jebc-1)+hzybcf(:,1:jebc-1)-...
                      hzxbcf(:,2:jebc)-hzybcf(:,2:jebc));
ex(1:ie,1)=caex(1:ie,1).*ex(1:ie,1)-...
  cbex(1:ie,1).*(hzxbcf(ibbc:iebc+ie,jebc)+...
                hzybcf(ibbc:iebc+ie,jebc)-hz(1:ie,1));
 
%     BACK

exbcb(:,2:jebc-1)=caexbcb(:,2:jebc-1).*exbcb(:,2:jebc-1)-...
  cbexbcb(:,2:jebc-1).*(hzxbcb(:,1:jebc-2)+hzybcb(:,1:jebc-2)-...
                        hzxbcb(:,2:jebc-1)-hzybcb(:,2:jebc-1));
ex(1:ie,jb)=caex(1:ie,jb).*ex(1:ie,jb)-...
  cbex(1:ie,jb).*(hz(1:ie,jb-1)-hzxbcb(ibbc:iebc+ie,1)-...
                 hzybcb(ibbc:iebc+ie,1));
 
%     LEFT

exbcl(:,2:je)=caexbcl(:,2:je).*exbcl(:,2:je)-...
  cbexbcl(:,2:je).*(hzxbcl(:,1:je-1)+hzybcl(:,1:je-1)-...
                    hzxbcl(:,2:je)-hzybcl(:,2:je));
exbcl(:,1)=caexbcl(:,1).*exbcl(:,1)-...
  cbexbcl(:,1).*(hzxbcf(1:iebc,jebc)+hzybcf(1:iebc,jebc)-...
                 hzxbcl(:,1)-hzybcl(:,1));
exbcl(:,jb)=caexbcl(:,jb).*exbcl(:,jb)-...
  cbexbcl(:,jb).*(hzxbcl(:,je)+hzybcl(:,je)-...
                  hzxbcb(1:iebc,1)-hzybcb(1:iebc,1));
 
%     RIGHT

exbcr(:,2:je)=caexbcr(:,2:je).*exbcr(:,2:je)-...
  cbexbcr(:,2:je).*(hzxbcr(:,1:je-1)+hzybcr(:,1:je-1)-...
                    hzxbcr(:,2:je)-hzybcr(:,2:je));
exbcr(:,1)=caexbcr(:,1).*exbcr(:,1)-...
  cbexbcr(:,1).*(hzxbcf(1+iebc+ie:iefbc,jebc)+...
                 hzybcf(1+iebc+ie:iefbc,jebc)-...
                 hzxbcr(:,1)-hzybcr(:,1));
exbcr(:,jb)=caexbcr(:,jb).*exbcr(:,jb)-...
  cbexbcr(:,jb).*(hzxbcr(:,je)+hzybcr(:,je)-...
                  hzxbcb(1+iebc+ie:iefbc,1)-...
                  hzybcb(1+iebc+ie:iefbc,1));
 
%***********************************************************************
%     Update EY in PML regions
%***********************************************************************

%     FRONT

eybcf(2:iefbc,:)=caeybcf(2:iefbc,:).*eybcf(2:iefbc,:)-...
  cbeybcf(2:iefbc,:).*(hzxbcf(2:iefbc,:)+hzybcf(2:iefbc,:)-...
                       hzxbcf(1:iefbc-1,:)-hzybcf(1:iefbc-1,:));
 
%     BACK

eybcb(2:iefbc,:)=caeybcb(2:iefbc,:).*eybcb(2:iefbc,:)-...
  cbeybcb(2:iefbc,:).*(hzxbcb(2:iefbc,:)+hzybcb(2:iefbc,:)-...
                       hzxbcb(1:iefbc-1,:)-hzybcb(1:iefbc-1,:));
 
%     LEFT

eybcl(2:iebc,:)=caeybcl(2:iebc,:).*eybcl(2:iebc,:)-...
  cbeybcl(2:iebc,:).*(hzxbcl(2:iebc,:)+hzybcl(2:iebc,:)-...
                      hzxbcl(1:iebc-1,:)-hzybcl(1:iebc-1,:));
ey(1,:)=caey(1,:).*ey(1,:)-...
  cbey(1,:).*(hz(1,:)-hzxbcl(iebc,:)-hzybcl(iebc,:));
 
%     RIGHT

eybcr(2:iebc,:)=caeybcr(2:iebc,:).*eybcr(2:iebc,:)-...
  cbeybcr(2:iebc,:).*(hzxbcr(2:iebc,:)+hzybcr(2:iebc,:)-...
                      hzxbcr(1:iebc-1,:)-hzybcr(1:iebc-1,:));
ey(ib,:)=caey(ib,:).*ey(ib,:)-...
  cbey(ib,:).*(hzxbcr(1,:)+hzybcr(1,:)- hz(ie,:));

%***********************************************************************
%     Soft source : Gaussian line source on Ey at x = is*dx
%***********************************************************************

ey(is,:)=ey(is,:)+source(n)*yprof;


%***********************************************************************
%     Update magnetic fields (HZ) in main grid
%***********************************************************************

hz(1:ie,1:je)=dahz(1:ie,1:je).*hz(1:ie,1:je)+... 
              dbhz(1:ie,1:je).*(ex(1:ie,2:jb)-ex(1:ie,1:je)+...
                                ey(1:ie,1:je)-ey(2:ib,1:je));


%***********************************************************************
%     Update HZX in PML regions
%***********************************************************************

%     FRONT

hzxbcf(1:iefbc,:)=dahzxbcf(1:iefbc,:).*hzxbcf(1:iefbc,:)-...
  dbhzxbcf(1:iefbc,:).*(eybcf(2:ibfbc,:)-eybcf(1:iefbc,:));
 
%     BACK
 
hzxbcb(1:iefbc,:)=dahzxbcb(1:iefbc,:).*hzxbcb(1:iefbc,:)-...
  dbhzxbcb(1:iefbc,:).*(eybcb(2:ibfbc,:)-eybcb(1:iefbc,:));
 
%     LEFT
 
hzxbcl(1:iebc-1,:)=dahzxbcl(1:iebc-1,:).*hzxbcl(1:iebc-1,:)-...
  dbhzxbcl(1:iebc-1,:).*(eybcl(2:iebc,:)-eybcl(1:iebc-1,:));
hzxbcl(iebc,:)=dahzxbcl(iebc,:).*hzxbcl(iebc,:)-...
  dbhzxbcl(iebc,:).*(ey(1,:)-eybcl(iebc,:));
 
%     RIGHT
 
hzxbcr(2:iebc,:)=dahzxbcr(2:iebc,:).*hzxbcr(2:iebc,:)-...
  dbhzxbcr(2:iebc,:).*(eybcr(3:ibbc,:)-eybcr(2:iebc,:));
hzxbcr(1,:)=dahzxbcr(1,:).*hzxbcr(1,:)-...
  dbhzxbcr(1,:).*(eybcr(2,:)-ey(ib,:));
 
%***********************************************************************
%     Update HZY in PML regions
%***********************************************************************

%     FRONT
 
hzybcf(:,1:jebc-1)=dahzybcf(:,1:jebc-1).*hzybcf(:,1:jebc-1)-...
  dbhzybcf(:,1:jebc-1).*(exbcf(:,1:jebc-1)-exbcf(:,2:jebc));
hzybcf(1:iebc,jebc)=dahzybcf(1:iebc,jebc).*hzybcf(1:iebc,jebc)-...
  dbhzybcf(1:iebc,jebc).*(exbcf(1:iebc,jebc)-exbcl(1:iebc,1));
hzybcf(iebc+1:iebc+ie,jebc)=...
  dahzybcf(iebc+1:iebc+ie,jebc).*hzybcf(iebc+1:iebc+ie,jebc)-...
  dbhzybcf(iebc+1:iebc+ie,jebc).*(exbcf(iebc+1:iebc+ie,jebc)-...
                                  ex(1:ie,1));
hzybcf(iebc+ie+1:iefbc,jebc)=...
  dahzybcf(iebc+ie+1:iefbc,jebc).*hzybcf(iebc+ie+1:iefbc,jebc)-...
  dbhzybcf(iebc+ie+1:iefbc,jebc).*(exbcf(iebc+ie+1:iefbc,jebc)-...
                                   exbcr(1:iebc,1));

%     BACK
 
hzybcb(1:iefbc,2:jebc)=dahzybcb(1:iefbc,2:jebc).*hzybcb(1:iefbc,2:jebc)-...
  dbhzybcb(1:iefbc,2:jebc).*(exbcb(1:iefbc,2:jebc)-exbcb(1:iefbc,3:jbbc));
hzybcb(1:iebc,1)=dahzybcb(1:iebc,1).*hzybcb(1:iebc,1)-...
  dbhzybcb(1:iebc,1).*(exbcl(1:iebc,jb)-exbcb(1:iebc,2));
hzybcb(iebc+1:iebc+ie,1)=...
  dahzybcb(iebc+1:iebc+ie,1).*hzybcb(iebc+1:iebc+ie,1)-...
  dbhzybcb(iebc+1:iebc+ie,1).*(ex(1:ie,jb)-exbcb(iebc+1:iebc+ie,2));
hzybcb(iebc+ie+1:iefbc,1)=...
  dahzybcb(iebc+ie+1:iefbc,1).*hzybcb(iebc+ie+1:iefbc,1)-...
  dbhzybcb(iebc+ie+1:iefbc,1).*(exbcr(1:iebc,jb)-...
                                exbcb(iebc+ie+1:iefbc,2));
 
%     LEFT
 
hzybcl(:,1:je)=dahzybcl(:,1:je).*hzybcl(:,1:je)-...
  dbhzybcl(:,1:je).*(exbcl(:,1:je)-exbcl(:,2:jb));
 
%     RIGHT
 
hzybcr(:,1:je)=dahzybcr(:,1:je).*hzybcr(:,1:je)-...
  dbhzybcr(:,1:je).*(exbcr(:,1:je)-exbcr(:,2:jb));

%***********************************************************************
%     Visualize fields
%***********************************************************************

%     all fields interpolated at the cell centres (i+1/2,j+1/2), like hz

exc=0.5*(ex(1:ie,1:je)+ex(1:ie,2:jb));
eyc=0.5*(ey(1:ie,1:je)+ey(2:ib,1:je));
intens=exc.^2+eyc.^2;                    %instantaneous intensity |E|^2
fluence=fluence+intens*dt;               %time-integrated intensity
fluencex=fluencex+exc.^2*dt;             %Ex contribution
fluencey=fluencey+eyc.^2*dt;             %Ey contribution
I2max=max(I2max,intens);                 %peak intensity at each point
Ujoule=Ujoule+sigc.*intens*dt;           %Joule heating density
if mod(n,nskip)==0                       %record the time traces
  trEy(:,:,n/nskip)=eyc(irec,jrec);
  trEx(:,:,n/nskip)=exc(irec,jrec);
end
F0=max(fluence(iprobe,round(jcenter)),1e-30);   %incident fluence on axis

if showplots==1 && mod(n,10)==0

timestep=int2str(n);
LB=flipud(lbmap(256,'RedBlue'));

subplot(2,3,1),imagesc(xc*1e6,yc*1e6,eyc');
colormap(gca,LB);
shading flat;
caxis([-E0 E0]);
axis image; axis xy
hold on; plot(xcirc,ycirc,'k','LineWidth',1); hold off
xlabel('x (\mum)'); ylabel('y (\mum)');
colorbar
title(['Ey at time step = ',timestep]);

subplot(2,3,2),imagesc(xc*1e6,yc*1e6,exc');
colormap(gca,LB);
shading flat;
caxis([-0.3*E0 0.3*E0]);
axis image; axis xy
hold on; plot(xcirc,ycirc,'k','LineWidth',1); hold off
xlabel('x (\mum)'); ylabel('y (\mum)');
colorbar
title(['Ex at time step = ',timestep]);

subplot(2,3,3),imagesc(xc*1e6,yc*1e6,etaz*hz');
colormap(gca,LB);
shading flat;
caxis([-E0 E0]);
axis image; axis xy
hold on; plot(xcirc,ycirc,'k','LineWidth',1); hold off
xlabel('x (\mum)'); ylabel('y (\mum)');
colorbar
title(['\eta_0 Hz at time step = ',timestep]);

subplot(2,3,4),imagesc(xc*1e6,yc*1e6,intens');
colormap(gca,hot);
shading flat;
caxis([0 2*E0^2]);
axis image; axis xy
hold on; plot(xcirc,ycirc,'w','LineWidth',1); hold off
xlabel('x (\mum)'); ylabel('y (\mum)');
colorbar
title(['|E|^2 at time step = ',timestep]);

subplot(2,3,5),imagesc(xc*1e6,yc*1e6,fluence'/F0);
colormap(gca,hot);
shading flat;
axis image; axis xy
hold on; plot(xcirc,ycirc,'w','LineWidth',1); hold off
xlabel('x (\mum)'); ylabel('y (\mum)');
colorbar
title(['\int|E|^2dt / incident, in ',namevec{medium}]);

subplot(2,3,6),plot(xc*1e6,fluence(:,jline)/F0,'LineWidth',1.5);
hold on; plot([1 1]*(icenter*dx-0.5*Dsph)*1e6,[0 10],'k--',[1 1]*(icenter*dx+0.5*Dsph)*1e6,[0 10],'k--'); hold off
grid on;
xlabel('x (\mum)'); ylabel('\int|E|^2dt / incident');
if nbsph>0
  legend([repmat('sphere ',nbsph,1) num2str((1:nbsph)')],'Location','northwest');
end
title('fluence along the axis of each sphere');

drawnow

end

%***********************************************************************
%     END TIME-STEPPING LOOP
%***********************************************************************

end

%***********************************************************************
%     Save the results of this medium for the comparison
%***********************************************************************

if flatbeam==1, bname='flat_'; else, bname=''; end
fname=['res5_',bname,namevec{medium},'_',num2str(nbsph),'sph_g',num2str(round(gap*1e9)),'nm.mat'];
save(fname,'fluence','F0','nb','nsph','Dsph', ...
     'fluencex','fluencey','I2max','E0','Ujoule','sigc','kap','sigsph','etaz', ...
     'nbsph','jsph','icenter','dx','dy','xc','yc','ie','je','lambda', ...
     'trEy','trEx','dtr','ntr','irec','jrec','omega','deltat','cc','gap','kap','flatbeam');
disp(['Results saved in ',fname]);
