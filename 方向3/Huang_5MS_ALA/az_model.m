function [C,info]=az_model(p)
% Fig 4.13 and (4.16). Integrate one-sided IRN over the plotted band.
% Use the SAME PSD for all AZ bandwidth sensitivity cases.
f=[logspace(3,9,8193) 1e9+0.5e6:0.5e6:1e11]';
df=diff(f);df=([0;df]+[df;0])/2;
basis=[ones(size(f)) 1e6./f]./(1+(f/p.pole).^2);
z=1./(1+1i*f/20e6); t=pi*f*70e-9;
H=sin(t)./t.*exp(-1i*t)-z.*exp(-2i*pi*f*(60e-9+70e-9));
M=[df';(df.*abs(H).^2)']*basis;
ab=M\[65.7^2;24^2];assert(all(ab>0));
q=df.*(basis*ab);assert(abs(sqrt(sum(q.*abs(H).^2))-24)<1e-5);
times=[(1:18)*p.Tsar/18 p.Tsar+(1:p.N)*p.dt];
R=zeros(numel(times));
for k=1:10000:numel(f)
    ix=k:min(k+9999,numel(f));fk=f(ix);
    % n(t_i) - AZ(0). The AZ sample is common to this conversion.
    B=(exp(2i*pi*fk*times)-1./(1+1i*fk/p.fcAZ)).*sqrt(q(ix));
    R=R+real(B'*B);
end
s=sqrt(diag(R)); C=R./(s*s'); C=(C+C')/2;
assert(all(eig(C)>0) && max(abs(diag(C)-1))<1e-10)
info=table(p.fcAZ/1e6,p.pole/1e6,ab(1),ab(2),sqrt(sum(q)),sqrt(sum(q.*abs(H).^2)),s(18),C(19,20),C(19,40),...
    p.sigma*sqrt(sum(sum(C(19:40,19:40))))/22,...
    'VariableNames',{'AZ_MHz','IRNpole_MHz','WhitePSD','FlickerPSD_at1MHz','IRN_uV','MA70_at20MHz_uV','RawLastSAR_uV','RhoLag1','RhoLag21','AnalogMean22_uV'});
end
