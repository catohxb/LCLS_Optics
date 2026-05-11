function [ds] = load_LCLS_data(filepath)
%load LCLS trajectory scan data and the AT model for the line
%return a data structure
%

if nargin<1
%     DATA_DIR = '.';
    DATA_DIR = '..\L3_Linac';
    filename = 'OrbitGrid--2016-11-18-121544.mat';
    filepath = [DATA_DIR filesep filename];
    
    
    %     data = load_data(DATA_DIR);
elseif isempty(filepath)
    DATA_DIR = '..\L3_Linac';
    filename = 'OrbitGrid--2016-11-18-121544.mat';
    filepath = [DATA_DIR filesep filename];
    
end

load(filepath,'data');

% clear all
%**************load model********
%**************load energy*****************%
load lat_LCLS_v1pt11
ati = atindex(LINE_LCLS);
% LINE starts from DAQ1(index = 801 in lat_LCLS_v1pt11)
LINE = LINE_LCLS(ati.Q25201(1):end-1);
ati = atindex(LINE);
load energy   %energy at each element of the LINE
ati_LCAV = findcells(LINE(1:end),'MADType','LCAV'); % to change their PassMethod


%
[a1,a2,a3,a4] = size(data.xMeas);          % a1 = 2
inan = find(isnan(data.xMeas(1,:,1,2)));   %find the bad BPM
if length(inan)>0
    fprintf('BPMs removed because of NaNs\n');
    disp(inan)
    data.xMeas(:,inan,:,:) = [];
    data.static.bpmList(inan)=[];
    data.static.zBPM(inan) = []; % 62
end


xMeas = squeeze(data.xMeas(1,:,:,:));      %3D, xMeas      a2 x a3 x a4  (bpm, kick variation, repeat a4 times)
yMeas = squeeze(data.xMeas(2,:,:,:));      %3D, yMeas      a2 x a3 x a4  (bpm, kick variation, repeat a4 times)
xavg = mean(xMeas,3);                      %nbpmx74      Average value
yavg = mean(yMeas,3);                      %nbpmx74       Average Value
dim = size(xMeas);

ds.NBPM = dim(1);
ds.NGrid = dim(2);
ds.Nrep = dim(3);

x0 = squeeze(xMeas(:,1,:));   %the first point on the grid is without kicks
y0 = squeeze(yMeas(:,1,:));
orbitx = mean(x0,2);                     %nbpm      average orbit, 
orbity = mean(y0,2);                      %nbpm      average orbit
xstd = std(x0,0,2);                     %nbpm      Standard deviation
ystd = std(y0,0,2);                      %nbpm      Standard deviation

bpmlist = data.static.bpmList;             % the name of bpm
for i = 1:length(bpmlist)
    bpmlist{i,2} = findcells(LINE,'FamName',bpmlist{i,1});           % combine bpmname and bpmindex in LINE
end

%calculate the average orbit
% for ii=1:size(xavg,1)  %by BPM
%     xavg(ii,:) = xavg(ii,:) - orbitx(ii);
%     yavg(ii,:) = yavg(ii,:) - orbity(ii);
% end
for ii=1:size(xavg)
   orbitx(ii) = mean(xavg(ii,:));
   xavg(ii,:) = xavg(ii,:) - orbitx(ii);
   
   orbity(ii) = mean(yavg(ii,:));
   yavg(ii,:) = yavg(ii,:) - orbity(ii);
end

%separate the x and y motion
xavg(:,38:end) = 0;
yavg(:,1:37) = 0;



if 0
figure(91); clf
plot(xavg(1,:), xavg(2,:),'.'); hold off

end

BPM = findcells(LINE,'MADType','MONI');
BPM(inan) = [];

%BPM(121) = []; %why remove this one?

zBPM = data.static.zBPM;           % positions of all BPMs
quadlist = data.static.quadList;               % all the quadrupole
for i = 1:length(quadlist)
    quadlist{i,2} = findcells(LINE,'FamName',quadlist{i,1});           % get the quad list          QuadIndex
end

%***********************************************************
% Undulator
%***************A method for Undulator
%********************************************************************************************
undM66 = eye(6);
Ef     = 13.640;
mc2     =510.99906E-6;
Lundh = 1.6650;
gamf   =  Ef/mc2;%                                   ! Lorentz energy factor in undulator [ ]
Kund   =   3.500; %                                 ! Undulator parameter (rms) [ ]
lamu   =   0.030;  %
kqund  = (Kund*2*pi/lamu/sqrt(2)/gamf)^2 ;
undM66 = eye(6);
undM66(1,2) = Lundh;
undM66(3:4,3:4) = [cos(Lundh*sqrt(kqund)), sin(Lundh*sqrt(kqund))/sqrt(kqund);
    -sin(Lundh*sqrt(kqund))*sqrt(kqund), cos(Lundh*sqrt(kqund))];
for ii=1:33
    if ii==9 || ii==16
        continue;
    end
    eval(['LINE{ati.US'   num2str(ii,'%02d') '(1)}.Length=1.6650;']);
    eval(['LINE{ati.US'   num2str(ii,'%02d') '(2)}.Length=1.6650;']);
    eval(['LINE{ati.US'   num2str(ii,'%02d') '(1)}.PassMethod=''Matrix66Pass'';']);
    eval(['LINE{ati.US'   num2str(ii,'%02d') '(2)}.PassMethod=''Matrix66Pass'';']);
    eval(['LINE{ati.US'   num2str(ii,'%02d') '(1)}.M66=undM66;']);
    eval(['LINE{ati.US'   num2str(ii,'%02d') '(2)}.M66=undM66;']);
end
LINE{ati.US33(1)}.Length = 3.184/2;
LINE{ati.US33(1)}.PassMethod = 'DriftPass';
LINE{ati.US33(2)}.Length = 3.184/2;
LINE{ati.US33(2)}.PassMethod = 'DriftPass';
%
%**************************A method for******for reverse tracking
for ic = 1:length(ati_LCAV)
    icc = ati_LCAV(ic);
    LINE{icc}.PassMethod = 'Matrix66Pass';
    m66 = eye(6);
         m66(1:2,2) = [LINE{icc}.Length*energy(icc)/energy(icc-1); energy(icc)/energy(icc-1)];  %note this is for backtracking
    %m66(1:2,2) = [LINE{icc}.Length*(1+0.5*(energy(icc)/energy(icc-1)-1)); energy(icc)/energy(icc-1)]; %corrected for x coordinate, 10/2/2018
    m66(3:4,4) = m66(1:2,2);
    LINE{icc}.M66 = m66;
end

ds.filepath = filepath;

ds.E0 = energy;
ds.LINE = LINE;
ds.BPMIndex = BPM;
ds.zBPM = zBPM;
ds.bpmlist = bpmlist;

ds.quadlist = quadlist;

ds.xavg = xavg;
ds.yavg = yavg;

ds.orbitx = orbitx;
ds.orbity = orbity;
ds.sigx =xstd;
ds.sigy =ystd;


