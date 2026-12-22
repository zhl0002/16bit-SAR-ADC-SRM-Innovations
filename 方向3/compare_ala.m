function [budget,corners]=compare_ala()
% Zhao et al., TCAS-I 2024, Fig. 4 / 13. MATLAB R2022b, base MATLAB.
% Train once per N on 20 records, freeze each gain, test on 8 other records.
% Re-running replaces equal_budget.csv and noise_corners.csv in this folder.
out=fileparts(mfilename('fullpath'));
state=rng; guard=onCleanup(@()rng(state));
p.L=100000; p.bin=103; p.input=-2.5; p.F=3.3e6; % uV, fs=1 MS/s
p.s0=0.9; p.kTC=20.3; p.seed=728300; p.train=20; p.M=8;
% Array of Fig.13, additional 10 units grounded during acquisition.
B=diff(eye(4));H=diag([41 32 32 128])+B'*diag([3 4 12])*B;
u=H\[0;0;0;1]; c=[1 2 4 8 16 2 2 4 8 16 2 2 4 8 16 8 8 16 32 64];
w=fliplr(c.*repelem(u',5));p.w=p.F*w/sum(w);p.dx=p.w(end);
assert(abs(p.dx-42.713716)<1e-5)
% Validate search including transition on Zhao Fig.4, final-cycle cases
Q=[-1 -1 -1 1 -1 -1 1 -1;-1 -1 1 -1 -1 -1 -1 -1;ones(1,8);ones(1,7) -1];
[z,l]=correct(zeros(4,1),100*Q,1,8,1);
assert(isequal(z,[-2.5;-2;8;6]) && max(abs(l-1*mean(Q,2)))<1e-10);
N=4:20; M=numel(N); xz=zeros(1,M); zz=xz;
for j=1:p.train
    [D,held,noise]=trial(p,p.seed+1000+j);
    x=(held-D)/p.dx;
    z=cumsum(2*((held-D)+noise>=0)-1,2);
    z=z(:,N)./N;
    xz=xz+x'*z;
    zz=zz+sum(z.^2);
end
G=xz./zz;
% Separate sources of gain: search vs frozen DAC, fitted vs unity.
sn=zeros(p.M,M,3); noAvg=zeros(p.M,M); search=noAvg;
for j=1:p.M
    [D,held,noise,th]=trial(p,p.seed+j);
    [z,h,noAvg(j,:),search(j,:)]=correct(held-D,noise,p.dx,N,1);
    y=[D+z D+h.*G D+h];
    sn(j,:,:)=reshape(spectrum(y,th,p.bin,j==1),1,M,3);
end
A=mean(sn(:,:,1)); L=mean(sn(:,:,2)); old=mean(sn(:,:,3));
diffs=sn(:,:,2)-sn(:,:,1);
half=2.365*std(diffs)/sqrt(p.M); % t(7,0.975), conditional on trained gain
budget=table(N',G',A',L',old',L'-A',L'-old',half',mean(search)',mean(noAvg)',...
    'VariableNames',{'N','Alpha','ALA_dB','LMMSE_dB','Eq10_dB','VsALA_dB',...
    'VsEq10_dB','HalfWidth95_dB','SearchMean','NoAvgFrac'});
disp(budget)
writetable(budget,fullfile(out,'equal_budget.csv'))

% Optional sensitivity analysis: only noise levels vary. These are assumed
% scalings, not a foundry corner model. All gains stay fixed throughout.
[m,v,t]=ndgrid([.9 1 1.1],[1.62 1.8 1.98],[-40 0 27 50 80 100 125]);
m=m(:); v=v(:); t=t(:); hT=sqrt((t+273.15)/300.15);
sigma=p.s0*m.*(1.8./v).*hT; sample=p.kTC*hT;
Y=zeros(numel(t),5,p.M); nominal=G(N==10);
for i=1:numel(t)
    q=p; q.s0=sigma(i); q.kTC=sample(i);
    for j=1:p.M
        [D,held,noise,th]=trial(q,p.seed+j);
        [z,h]=correct(held-D,noise,p.dx,10,1);
        Y(i,:,j)=spectrum([D D+h D+h*1.296 D+h*nominal D+z],th,p.bin,false);
    end
end
U=mean(Y,3);
idx=m==1 & v==1.8 & t==27;
assert(max(abs(U(idx,[5 4 2])-[A(N==10),L(N==10),old(N==10)]))<1e-7)
corners=array2table([m v t sigma sample U], 'VariableNames',...
   {'ProcessFactor','Supply_V','Temp_C','Sigma_LSB','Sampling_uV','Off_dB',...
    'Eq10_dB','CoverageGain_dB','LMMSE_dB','ALA_dB'});
writetable(corners,fullfile(out,'noise_corners.csv'))
disp(corners(idx,:))
disp([min(U);max(U);max(U)-min(U)])
end

function sn=spectrum(y,th,bin,verify)
n=size(y,1); f=fft(y)/n; spec=abs(f(1:n/2+1,:)).^2;
spec(2:end-1,:)=2*spec(2:end-1,:);
sig=spec(bin+1,:); spec([1 bin+1],:)=0;
sn=10*log10(sig./sum(spec,1));
if verify
    X=[ones(n,1) sin(th) cos(th)]; q=X\y;
    fit=10*log10(sum(q(2:3,:).^2,1)/2./mean((y-X*q).^2,1));
    assert(max(abs(fit-sn))<1e-6)
end
end

function [D,held,noise,th]=trial(p,seed)
    rng(seed,'twister')
    th=2*pi*mod(p.bin*(0:p.L-1)',p.L)/p.L+2*pi*rand;
    vin=p.F*10^(p.input/20)*sin(th); hs=randn(p.L,1);randSAR=randn(p.L,18);
    sigma=p.s0*p.dx;noise=sigma*randn(p.L,20);held=vin+p.kTC*hs;
    b=2*(held>=0)-1;D=p.w(1)*b+p.w(2)*(2*(held>=b*p.F/2)-1);
    for k=3:20
        D=D+p.w(k)*(2*(held-D+sigma*randSAR(:,k-2)>=0)-1);
    end
end
function [A,L,noAvg,search]=correct(res,noise,delta,N,G)
% ALA: transition decision included in search, after which DAC stays still.
% Both algorithms get the same comparator-noise realization on each cycle.
m=size(noise,1);A=zeros(m,numel(N));L=A;idx=1;noAvg=zeros(1,numel(N));search=noAvg;
sr=zeros(m,1);av=sr;prev=sr;count=sr;active=true(m,1);tim=sr;
for k=1:max(N)
    w=noise(:,k);d=2*(res-delta*sr+w>=0)-1;
    count=count+(res+w>=0);sr=sr+d.*active;tim=tim+active;av=av+d.*(~active);
    if k>1,active=active & (prev==d);end
    prev=d;
    if k==N(idx)
        A(:,idx)=delta*(sr+av./max(k-tim,1));
        L(:,idx)=delta*G*(2*count/k-1);
        noAvg(idx)=mean(tim==k);search(idx)=mean(tim);
        idx=idx+1;
    end
end
end
