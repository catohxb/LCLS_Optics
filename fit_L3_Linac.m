function re = fit_L3_Linac(filepath)
%fit LCLS optics for the L3 Linac section using trajectory scan data
%rewritten by X. Huang, 10/3/2018
%
% LCLS model information from Tong Zhang's early code is used
%

if nargin<1
    DATA_DIR = '.';
    filename = 'OrbitGrid--2016-11-18-121544.mat';
    filepath = [DATA_DIR filesep filename];
    
    
    %     data = load_data(DATA_DIR);
elseif isempty(filepath)
    DATA_DIR = '.';
    filename = 'OrbitGrid--2016-11-18-121544.mat';
    filepath = [DATA_DIR filesep filename];

end

[ds] = load_LCLS_data(filepath);


%% specific to L3 Linac

NBPM = 51;
BPMIndex = ds.BPMIndex(1:NBPM); %BPM(51) is BPMBSY39
LINE_L3 = ds.LINE(1:BPMIndex(NBPM));  %the last element is BPMBSY39

spos = findspos(LINE_L3,BPMIndex);
z12 = diff(spos(end-1:end));
NBPM = length(BPMIndex);

xavg = ds.xavg(1:NBPM,:);
yavg = ds.yavg(1:NBPM,:);
sigx = ds.sigx(1:NBPM);
sigy = ds.sigy(1:NBPM);

% %reverse the order of BPM data data
% 
% for ii=1:size(xavg,2)
%     xavg(:,ii) = reverse(xavg(:,ii));
%     yavg(:,ii) = reverse(yavg(:,ii));
% end


quad_index = [1:50];         %   Quad index
NQuad = length(quad_index);
for i = 1:NQuad
    FitParameters.Value(i) = getcellstruct(LINE_L3,'K',ds.quadlist{quad_index(i),2}(1));
    FitParameters.Params{i} = mkparamgroup(LINE_L3,ds.quadlist{quad_index(i),2},'K');
end


Kq = zeros(NQuad,1); % fitting parameters for Quad
dgx = zeros(NBPM,1); % fitting parameters for BPM gain x
dgy = zeros(NBPM,1); % fitting parameters for BPM gain y
% Kq(15) = 0.05;
% dgx(5) = 0.2;
% dgy(5) = 0.1;
p1 = [Kq;dgx;dgy];

%
clear g_costindex g_costweight
global g_costindex g_costweight
g_costindex = [1:length(p1)]';
g_costweight = ones(size(g_costindex))*0; %0.1;
% g_costweight(1:4) = 0;
g_costweight(4:5) = 5; 
% g_costweight(1) = 100;
g_costweight(51:end) = 0.1;
% g_costweight(NQuad+[50, 51, 50+51, 51*2]) = 1;

%

df0 = diff_backtrack(LINE_L3,xavg,yavg,sigx,sigy,FitParameters,BPMIndex,z12,p1);

%% Fit
LMoption.nomessage = 1;  %set to 0 if you want the message
LMoption.SVtol = 1.0e-8; %
LMoption.MaxIter = 7;
LMoption.FTOL = 1.e-8;   %-4
LMoption.Lambda0 = 0.01;  %initial Lambda that controls the size of trusted region

tic
[pm,chi2,hist,sigmp,covmat,NDF] = findLSmin_lite(@(p)diff_backtrack(LINE_L3,xavg,yavg,sigx,sigy,FitParameters,BPMIndex,z12,p),p1,[],LMoption);
toc

df = diff_backtrack(LINE_L3,xavg,yavg,sigx,sigy,FitParameters,BPMIndex,z12,pm);

re.pm = pm;
re.df = df;
re.chi2 = chi2;
re.hist = hist;
re.sigmp = sigmp;
re.covmat = covmat;
re.NDF = NDF;

figure
plot(1:length(df0), df0, 1:length(df), df);

dK = pm(1:NQuad);
gx = pm(NQuad+(1:NBPM))+1;
gy = pm(NQuad+NBPM+(1:NBPM))+1;

figure      %quad strength error plot
plot(1:NQuad, dK, 'bo-'); 
xlabel('Quad index'); 
ylabel('\DeltaK(m^{-2})')

figure      %bpm gain error plot
plot(1:NBPM,gx,'bo-'); hold on; 
plot(1:NBPM,gy,'ro-');
xlabel('BPM Index');
ylabel('g_x, g_y');


%% 

% function data = load_data(DATA_DIR)   % current data from the history data
% %
% 
% default_file = [DATA_DIR filesep '*.mat'];
% [filename,pathname] = uigetfile('*.mat','Select Trajectory Scan BPM Data File',default_file);
% 
% if filename ~= 0
%     file_path = [pathname filename];
%     if strncmp(filename,'OrbitGrid',9)
%         load([file_path],'data');
%     end
% else
%     error('no data file loaded');
% end
% 
