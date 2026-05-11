function re = fit_BSYLTU(filepath)
%fit LCLS optics for the L3 BSY-LTU section using trajectory scan data
%rewritten by X. Huang, 10/15/2018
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


%% specific to BSY-LTU

% end2 = [50 87];            % for the pre-undulator section BPM  (forward)
% in_dex2 = [51:94];         % for the pre-undulator section quadrupole index (forward)

%for BPMs
bIndex = 50:87;
%for Quads
qIndex = 51:94;

BPMIndex = ds.BPMIndex(bIndex);        %BPM(50) is 'BPMBSY39', BPM(87) is 'RFBU00'
Index0_BSY = BPMIndex(1);
BSY_LTU = ds.LINE(BPMIndex(1):BPMIndex(end));  
BPMIndex=BPMIndex-BPMIndex(1)+1;

%remove the second to last BPM
BPMIndex(end-1) = [];
NBPM = length(BPMIndex);
bIndex(end-1) = [];

spos = findspos(BSY_LTU,BPMIndex);
z12_forward = diff(spos(1:2));
z12_back = diff(spos(end-1:end));

xavg = ds.xavg(bIndex,:);
yavg = ds.yavg(bIndex,:);
sigx = ds.sigx(bIndex);
sigy = ds.sigy(bIndex);


%*************************build the parameters***************************
% zero quad
% QSM1 51 CQ31 70 CQ32 72 QEM3V 83
% quad string
% QVB1 57; QVB2 58; QVB3 59;
% QDL31  62  ; QDL32   66 ; QDL33   71;QDL34   76 ;
% QT11  63 ; QT13  65   ;QT21  67   ; QT23  69  ;QT31  73  ;QT33  75  ;QT41  77  ;QT43  79 ;
% QT12   64; QT22  68 ;QT32  74 ; QT42   78
% QE31   85; QE32   86;QE33   87; QE34   88;QE35   89; QE36   90;
% 57	58	59	62	63	64	65	66	67	68	69	71	73	74	75	76	77	78	79  85  86 87 88 89 90
%******************************BPM sections******************************

%   Quad index fitting parameters, not fitting quad 51 (no data to
%   constrain it)
quad_index = [52 53 54 55 56 57 60 61 62 63 64 80 81 82 84 85 91 92 93 94];
NQuad = length(quad_index);
quad_index = quad_index-qIndex(1)+1;

%all quads in BSY-LTU
quad_BSYLTU = ds.quadlist(qIndex,:);
for ii=1:length(qIndex)
    quad_BSYLTU{ii,2} = quad_BSYLTU{ii,2}-Index0_BSY+1;
end

load quadstrength_preundulator_section

cnt = 0;
for ii = 1:NQuad
%     FitParameters.Value(ii) = getcellstruct(BSY_LTU,'K',quad_BSYLTU{quad_index(ii),2}(1));
    %use correct BSY model value
    FitParameters.Value(ii) = quadstrength_preundulator_section(quad_index(ii));
    
    switch quad_index(ii)
        case 57-qIndex(1)+1
%             FitParameters.Params{ii} = mkparamgroup(BSY_LTU,[quad_BSYLTU{quad_index(ii),2},quad_BSYLTU{quad_index(ii)+1,2},quad_BSYLTU{quad_index(ii)+2,2}],'K');
%             FitParameters.Scales{ii} = [1 1 -1 -1 1 1];
            FitParameters.Params{ii} = mkparamgroup(BSY_LTU,[quad_BSYLTU{quad_index(ii),2},quad_BSYLTU{quad_index(ii)+2,2}],'K');
        
            cnt = cnt+1;
            FitParameters.ScaledParams{cnt} = mkparamgroup(BSY_LTU,quad_BSYLTU{quad_index(ii)+1,2},'K');
            FitParameters.Scale(cnt) = -1;
            FitParameters.ScaleValueIndex(cnt) = ii;
            

        case 62-qIndex(1)+1
            igroup = [66 71 76]-qIndex(1)+1;
            qlist = quad_BSYLTU{quad_index(ii),2};
            for jj=1:length(igroup)
               qlist = [qlist, quad_BSYLTU{igroup(jj),2}]; 
            end
            FitParameters.Params{ii} = mkparamgroup(BSY_LTU,qlist,'K');

        case 63-qIndex(1)+1
            igroup = [65 67 69 73 75 77 79]-qIndex(1)+1;
            qlist = quad_BSYLTU{quad_index(ii),2};
            for jj=1:length(igroup)
               qlist = [qlist, quad_BSYLTU{igroup(jj),2}]; 
            end
            FitParameters.Params{ii} = mkparamgroup(BSY_LTU,qlist,'K');

        case 64-qIndex(1)+1
            igroup = [68 74 78]-qIndex(1)+1;
            qlist = quad_BSYLTU{quad_index(ii),2};
            for jj=1:length(igroup)
               qlist = [qlist, quad_BSYLTU{igroup(jj),2}]; 
            end
            FitParameters.Params{ii} = mkparamgroup(BSY_LTU,qlist,'K');

        case 85-qIndex(1)+1
            igroup = [ 87  89 ]-qIndex(1)+1;
            qlist = quad_BSYLTU{quad_index(ii),2};
            for jj=1:length(igroup)
               qlist = [qlist, quad_BSYLTU{igroup(jj),2}]; 
            end
            FitParameters.Params{ii} = mkparamgroup(BSY_LTU,qlist,'K');
            
            cnt = cnt+1;
            igroup = [86 88 90]-qIndex(1)+1;
            qlist = [];
            for jj=1:length(igroup)
               qlist = [qlist, quad_BSYLTU{igroup(jj),2}]; 
            end
            FitParameters.ScaledParams{cnt} = mkparamgroup(BSY_LTU,qlist,'K');
            FitParameters.Scale(cnt) = -1;
            FitParameters.ScaleValueIndex(cnt) = ii;
            
        otherwise
            FitParameters.Params{ii} = mkparamgroup(BSY_LTU,quad_BSYLTU{quad_index(ii),2},'K');

    end
 
    
end

Kq = zeros(NQuad,1); % fitting parameters for Quad
dgx = zeros(NBPM,1); % fitting parameters for BPM gain x
dgy = zeros(NBPM,1); % fitting parameters for BPM gain y
p1 = [Kq;dgx;dgy];

%
clear g_costindex g_costweight
global g_costindex g_costweight
g_costindex = [1:length(p1)]';
g_costweight = ones(size(g_costindex))*0.1;
% g_costweight(1:4) = 0;
%

 df0 = diff_backtrack(BSY_LTU,xavg,yavg,sigx,sigy,FitParameters,BPMIndex,z12_back,p1);

%df0 = diff_forwardtrack(BSY_LTU,xavg,yavg,sigx,sigy,FitParameters,BPMIndex,z12_forward,p1);

%% Fit
LMoption.nomessage = 1;  %set to 0 if you want the message
LMoption.SVtol = 1.0e-8; %
LMoption.MaxIter = 7;
LMoption.FTOL = 1.e-8;   %-4
LMoption.Lambda0 = 0.01;  %initial Lambda that controls the size of trusted region

tic
 [pm,chi2,hist,sigmp,covmat,NDF] = findLSmin_lite(@(p)diff_backtrack(BSY_LTU,xavg,yavg,sigx,sigy,FitParameters,BPMIndex,z12_back,p),p1,[],LMoption);
%[pm,chi2,hist,sigmp,covmat,NDF] = findLSmin_lite(@(p)diff_forwardtrack(BSY_LTU,xavg,yavg,sigx,sigy,FitParameters,BPMIndex,z12_forward,p),p1,[],LMoption);
toc

 df = diff_backtrack(BSY_LTU,xavg,yavg,sigx,sigy,FitParameters,BPMIndex,z12_back,pm);
%df = diff_forwardtrack(BSY_LTU,xavg,yavg,sigx,sigy,FitParameters,BPMIndex,z12_forward,pm);

re.pm = pm;
re.df = df;
re.chi2 = chi2;
re.hist = hist;
re.sigmp = sigmp;
re.covmat = covmat;
re.NDF = NDF;

figure
plot(1:length(df0), df0, 1:length(df), df);
ylabel('residual');
legend('before','after');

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
