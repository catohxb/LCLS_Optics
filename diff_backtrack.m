function df = diff_backtrack(LINE,xavg,yavg,sigx,sigy,FitParameters,BPMIndex,z12,p)
%LINE, accelerator section to be modeled, not reversed
% xavg - horizontal BPM data, NBPM by NP, BPM order not reversed
% yavg - vertical BPM data, NBPM by NP, BPM order not reversed
% sigx, sigy - noise sigma for the BPMs, order not reversed
% FitParameters - model parameters (quads) in AT
% BPMIndex - indices of BPMs. The BPMs correspond to the BPMs in xavg, yavg
% (in the same order)
% z12 - distance between the two last BPMs (drift separated)
% p - all fitting parameters, quad K, followed by BPM gains
% Note: the last element of LINE must be a BPM (corresponding to the last
% in BPMIndex)
% written by X. Huang, 10/3/2018
%

N1 = length(FitParameters.Params);
dKq = p(1:N1);
FitValue = dKq(:)'+FitParameters.Value;

NBPM = size(xavg,1);
p_bpm = p(N1+1:end); 

gx = p_bpm(1:NBPM)+1;
gy = p_bpm(NBPM+(1:NBPM))+1;
%r = p_bpm(2*NBPM+(1:NBPM));

for ii=1:length(FitParameters.Params)
    LINE = setparamgroup(LINE, FitParameters.Params{ii}, FitValue(ii));
end
if isfield(FitParameters,'Scale')
    for cnt=1:length(FitParameters.Scale)
        LINE = setparamgroup(LINE, FitParameters.ScaledParams{cnt},FitParameters.Scale(cnt)*FitValue(FitParameters.ScaleValueIndex(cnt)));
    end
end


%***********************************************************************************************
% section 1  BPM(1:51)
% LINE1 = LINE(1:758);
% LINE1 = reverse(LINE1);
% % section 2 BPM(53:85)
% LINE2 = LINE(865:1277);
% % section 3 BPM(87:120)
% LINE3 = LINE(1301:1873);
%**************************************************

LINE1 = reverse(LINE);
BPM = length(LINE)-reverse(BPMIndex)+1; %make sure the first element is BPM(1)

df = back_tracking(LINE1,BPM,xavg,yavg,sigx,sigy,z12,gx,gy);


function df = back_tracking(LINE1,BPM,xavg,yavg,sigx,sigy,z12,gx,gy)
% LINE1 - the section for tracking, already reversed for backtracking
% BPM - index of BPMs in the LINE, reversed
% xavg - horizontal BPM data, NBPM by NP, BPM order not reversed
% yavg - vertical BPM data, NBPM by NP, BPM order not reversed
% sigx, sigy - noise sigma for the BPMs, order not reversed
% zBPM - distance between the two last BPMs (drift separated)
% gx - horizontal BPM gain, corresponding to xavg order, i.e., not reversed
% gy - vertical BPM gain
% Note: (1) the number of BPMs in BPM needs to be same as size(xavg,1) and
% size(yavg,1); (2) the last two BPMs are drift separated in xavg and yavg (which are the 
% first two in BPM; (3) LINE1 is already in reversed order, the first
% element is the first BPM. 
%

NBPM = length(BPM);
NP = size(xavg,2); %data points on the grid

x0a = xavg(end,:);%/gx(end);
y0a = yavg(end,:);%/gy(end);
x1a = xavg(end-1,:)/gx(end-1);
y1a = yavg(end-1,:)/gy(end-1);

xpa = (x1a-x0a)/z12; %for back tracking
ypa = (y1a-y0a)/z12; %for back tracking

X0 = zeros(6,NP);
X0(1,:) = x0a(:)';
X0(2,:) = xpa(:)';
X0(3,:) = y0a(:)';
X0(4,:) = ypa(:)';

%back tracking
X1a = linepass(LINE1,X0, BPM);
xa = reshape(X1a(1,1:end),NP,NBPM);  
ya = reshape(X1a(3,1:end),NP,NBPM);

rxa = xa';
rya = ya';
 for ii=1:size(rxa,2)
    rxa(:,ii) = reverse(xa(ii,:)'); 
    rya(:,ii) = reverse(ya(ii,:)'); 
 end
 
if 0
%  figure
%  plot(xa(:,3), xa(:,1),'.',xavg(end-2,:), xavg(end,:),'.'); 
 
 %ii=3; jj=1;
 ii=48; jj=49;
 figure
 subplot(1,2,1);
 plot(xa(:,ii), xa(:,jj),'.',xavg(end-ii+1,:), xavg(end-jj+1,:),'.'); 
 subplot(1,2,2);
 plot(ya(:,ii), ya(:,jj),'.',yavg(end-ii+1,:), yavg(end-jj+1,:),'.'); 
 
% rxa = xa';
% rya = ya';
%  for ii=1:size(rxa,2)
%     rxa(:,ii) = reverse(xa(ii,:)'); 
%     rya(:,ii) = reverse(ya(ii,:)'); 
%  end
 
 figure
 subplot(2,1,1);
 plot(1:NBPM, xavg- rxa);
 
 subplot(2,1,2);
 plot(1:NBPM, yavg- rya);
 
end

% % one way to arrange the data
% x1 = diag(gx)*rxa(:,2:37) - xavg(:,2:37);
% y1 = diag(gy)*rya(:,38:end-1) - yavg(:,38:end-1);
% x1(1:3,:) = 0;
% y1(1:3,:) = 0;
% df = [x1(1:end-2,:); y1(1:end-2,:)];
% df = df(:);


%another way to arrange
hNP = NP/2;
dx = zeros(hNP*(NBPM-2),1);
dy = dx;
nx = 1:hNP;
ny = nx+hNP;
for ii=1:NBPM-2
    %used if coupling is to be included,
%     dx((1:NP)+(ii-1)*NP)  = (xavg(ii,:)' - rxa(ii,:)'.*gx(ii))/sigx(ii);
%     dy((1:NP)+(ii-1)*NP)  = (yavg(ii,:)' - rya(ii,:)'.*gy(ii))/sigy(ii);

% no coupling
    dx(nx+(ii-1)*hNP)  = (xavg(ii,nx)' - rxa(ii,nx)'.*gx(ii))/sigx(ii);
    dy(nx+(ii-1)*hNP)  = (yavg(ii,ny)' - rya(ii,ny)'.*gy(ii))/sigy(ii);
%     dx(nx+(ii-1)*hNP)  = (xavg(ii,nx)' - rxa(ii,nx)'.*gx(ii));
%     dy(nx+(ii-1)*hNP)  = (yavg(ii,ny)' - rya(ii,ny)'.*gy(ii));
    
    
    %used if coupling is to be included, without reversing BPMs as done in
    %the above
%     dx((1:NP)+(ii-1)*NP)  = (xavg(ii,:)' - xa(:,end-ii+1).*gx(ii))/sigx(ii);
%     dy((1:NP)+(ii-1)*NP)  = (yavg(ii,:)' - ya(:,end-ii+1).*gy(ii))/sigy(ii);
%     dx((1:NP)+(ii-1)*NP)  = xavg(ii,:)' - xa(:,end-ii+1).*gx;
%     dy((1:NP)+(ii-1)*NP)  = yavg(ii,:)' - ya(:,end-ii+1).*gy;

end
df = [dx; dy];



if 0
figure
% plot(1:3626, dx, 1:3626, dy)
plot(1:length(dx), dx, 1:length(dy), dy)
legend('\Deltax','\Deltay');

figure
subplot(2,1,1);
plot(1:NBPM,  diag(gx)*rxa(:,2:37), 'b',1:NBPM, xavg(:,2:37),'r')
subplot(2,1,2);
plot(1:NBPM,  diag(gy)*rya(:,38:end), 'b',1:NBPM, yavg(:,38:end),'r')

figure
subplot(2,1,1);
plot(1:NBPM, xavg(:,15), 1:NBPM, rxa(:,15))
subplot(2,1,2);
plot(1:NBPM, yavg(:,15+36), 1:NBPM, rya(:,15+36))
 
 
end

