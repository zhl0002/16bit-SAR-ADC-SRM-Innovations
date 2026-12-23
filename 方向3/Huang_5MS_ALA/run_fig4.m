function T=run_fig4(draw)
if nargin==0,draw=true;end
out=fileparts(mfilename('fullpath'));old=rng;guard=onCleanup(@()rng(old));
p=settings_adc;u=p.unit;N=4:23;m=numel(N);q=2*p.F/65536;
check_fig4(p);[C,info]=az_model(p);[G,LUT]=fit_gain(p,C,N);
writetable(G,fullfile(out,'gains.csv'));writetable(LUT,fullfile(out,'lookup.csv'));
writetable(info,fullfile(out,'noise.csv'))
names={'Off','ALA','BetaALA','ByT','ByEndpoint','Fixed','QuietALA','QuietBeta',...
    'ALA16','Beta16','Endpoint16','Fixed16','SearchMean','NoAverage','NoReversal',...
    'Early','EarlySameFirst','Late','Out','EarlyOut','EarlyOutSameFirst','OutWithAverage',...
    'OutQuiet','BeforeMS','AfterMS','TotalErrALA','TotalErrBeta','TotalErrEndpoint',...
    'EarlyErrALA','EarlyErrBeta','EarlyErrEndpoint','JointErrALA','JointErrBeta','JointErrEndpoint',...
    'OutErrALA','OutErrBeta','OutErrEndpoint','EarlyNDBeta','EarlyNDEndpoint','TotalNDBeta','TotalNDEndpoint',...
    'EndpointRate','EarlyOutEndpoint','MaxFFTdiff'};
T=table;R=table;assert(p.nchips==12)
for f=1:2
    U=zeros(m,numel(names),p.nchips);
    for j=1:p.nchips
        [D,K,X,~,s]=convert_adc(p,f,p.L,j,p.seed+100*f+j,C);
        a=ala_path(p,s,max(N),false);c=ala_path(p,s,max(N),true);
        same=a.S(:,1)==c.S(:,1);
        r0=(s.held-s.g.*s.target)/u;
        for i=1:m
            n=N(i);t=min(a.T,n);M=n-t;S=double(a.S(:,n));v=double(a.V(:,n));y=v./max(M,1);
            eq=double(c.S(:,n));yq=double(c.V(:,n))./max(n-min(c.T,n),1);
            % Event labels are diagnostic only. No early/out flag drives a correction.
            early=a.T<=n & a.T<c.T;late=c.T<=n & c.T<a.T;
            r=r0-s.g.*s.weightRatio.*S;rq=r0-s.g.*s.weightRatio.*eq;
            outside=abs(r)>1;joint=early & outside;
            endpoint=M>0 & abs(v)==M;
            b=G.BetaALA(i);lut=LUT(LUT.N==n,:);
            bt=[0;lut.BetaT;0];bi=[0;lut.BetaInterior;0];be=[0;lut.BetaEndpoint;0];
            gain=bi(t);gain(endpoint)=be(t(endpoint));
            z=2*double(K(:,n))/n-1;
            A=D+u*(S+y);B=D+u*(S+b*y);E=D+u*(S+gain.*y);F=D+u*G.AlphaFixed(i)*z;
            Y=[D A B D+u*(S+bt(t).*y) E F D+u*(eq+yq) D+u*(eq+b*yq) ...
                q*max(-32768,min(32767,round([A B E F]/q)))];
            h=X\Y;err=Y-X*h;nd=err.^2;sn=10*log10(sum(h(2:3,:).^2,1)./(2*mean(nd,1)));
            check=NaN;
            if j==1 && ismember(n,[4 6 10 20 22 23])
                bin=round(p.fin(f)*p.L/p.fs);spec=abs(fft(Y)/p.L).^2;
                sig=2*spec(bin+1,:);spec([1 bin+1 p.L-bin+1],:)=0;
                check=max(abs(sn-10*log10(sig./sum(spec,1))));assert(check<1e-6)
            end
            e2=(([A B E]-s.held)/u).^2;
            stats=[mean(t) mean(M==0) mean(a.T>n) mean(early) mean(early & same) mean(late) ...
                mean(outside) mean(joint) mean(joint & same) mean(outside & M>0) mean(abs(rq)>1) ...
                mean(r0.^2) mean(r.^2) mean(e2,1) mean(e2.*early,1) mean(e2.*joint,1) ...
                mean(e2.*outside,1) mean(nd(:,[3 5]).*early,1) mean(nd(:,[3 5]),1) ...
                mean(endpoint) mean(joint & endpoint) check];
            U(i,:,j)=[sn stats];
        end
        rj=array2table(U(:,:,j),'VariableNames',names);
        R=[R;[table(f*ones(m,1),j*ones(m,1),N','VariableNames',{'Tone','Chip','N'}) rj]]; %#ok<AGROW>
        fprintf('Tone %d chip %d. N20: ALA %.4f beta %.4f adaptive %.4f\n',f,j,U(N==20,2,j),U(N==20,3,j),U(N==20,5,j))
    end
    W=array2table(mean(U,3,'omitnan'),'VariableNames',names);
    W.BetaGain=W.BetaALA-W.ALA;W.EndpointGain=W.ByEndpoint-W.ALA;
    W.BetaVsFixed=W.BetaALA-W.Fixed;W.EndpointVsFixed=W.ByEndpoint-W.Fixed;
    W.QuietVsALA=W.QuietALA-W.ALA;
    W.Half95BetaGain=2.200985*std(U(:,3,:)-U(:,2,:),0,3)/sqrt(p.nchips);
    W.Half95EndpointGain=2.200985*std(U(:,5,:)-U(:,2,:),0,3)/sqrt(p.nchips);
    W.Half95EndpointVsBeta=2.200985*std(U(:,5,:)-U(:,3,:),0,3)/sqrt(p.nchips);
    W.EarlyShareBeta=W.EarlyNDBeta./W.TotalNDBeta;
    W.EarlyShareEndpoint=W.EarlyNDEndpoint./W.TotalNDEndpoint;
    W.SearchReduction=10*log10(W.BeforeMS./W.AfterMS);
    W.JointShareBeta=W.JointErrBeta./W.TotalErrBeta;
    W.JointShareEndpoint=W.JointErrEndpoint./W.TotalErrEndpoint;
    W.JointRMSEBeta=sqrt(W.JointErrBeta./W.EarlyOut);
    W.JointRMSEEndpoint=sqrt(W.JointErrEndpoint./W.EarlyOut);
    H=G;H.Properties.VariableNames{'BetaALA'}='Beta';
    T=[T;[table(f*ones(m,1),p.tone(f)*ones(m,1),'VariableNames',{'Tone','FinHz'}) H W]]; %#ok<AGROW>
end
writetable(T,fullfile(out,'summary.csv'));writetable(R,fullfile(out,'runs.csv'))
disp(T(ismember(T.N,[4 6 10 20 22]),{'Tone','N','Beta','ALA','BetaALA','ByT','ByEndpoint','Fixed','Early','Out','EarlyOut'}))
if draw,plot_fig4;end
end
