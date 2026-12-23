function [G,LUT]=fit_gain(p,C,N)
% Independent calibration. X is used only when training.
m=numel(N);u=p.unit;num=zeros(m,2);den=num;B=max(N)+1;
cnt=zeros(2*B,m);xy=cnt;yy=cnt;
for j=1:p.ntrain
    [D,K,~,~,s]=convert_adc(p,1,p.trainL,1000+j,p.seed+4000+j,C);
    x=(s.held-D)/u;a=ala_path(p,s,max(N),false);
    for i=1:m
        n=N(i);t=min(a.T,n);r=x-double(a.S(:,n));
        z=2*double(K(:,n))/n-1;v=double(a.V(:,n));y=v./max(1,n-t);
        num(i,:)=num(i,:)+[sum(z.*x) sum(y.*r)];
        den(i,:)=den(i,:)+[sum(z.^2) sum(y.^2)];
        % Positive training weight only when y is nonzero.
        id=t+B*(abs(v)==n-t & t<n);
        cnt(:,i)=cnt(:,i)+accumarray(id,double(y~=0),[2*B 1]);
        xy(:,i)=xy(:,i)+accumarray(id,y.*r,[2*B 1]);
        yy(:,i)=yy(:,i)+accumarray(id,y.^2,[2*B 1]);
    end
end
g=num./den;G=table(N',g(:,1),g(:,2),'VariableNames',{'N','AlphaFixed','BetaALA'});
LUT=table;
for i=1:m
    t=(2:N(i)-1)';s0=cnt(t,i);s1=cnt(t+B,i);
    b=repmat(g(i,2),size(t));ok=s0+s1>=256;
    b(ok)=(xy(t(ok),i)+xy(t(ok)+B,i))./(yy(t(ok),i)+yy(t(ok)+B,i));
    a0=b;a1=b;idx=t(s0>=256);a0(s0>=256)=xy(idx,i)./yy(idx,i);
    idx=t(s1>=256)+B;a1(s1>=256)=xy(idx,i)./yy(idx,i);
    LUT=[LUT;table(t*0+N(i),t,N(i)-t,s0,s1,b,a0,a1,...
        'VariableNames',{'N','T','M','NonzeroInterior','NonzeroEndpoint','BetaT','BetaInterior','BetaEndpoint'})]; %#ok<AGROW>
end
end
