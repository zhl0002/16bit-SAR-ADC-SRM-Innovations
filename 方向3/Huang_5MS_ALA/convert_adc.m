function [d,K,X,v,state]=convert_adc(p,tone,L,chip,seed,C)
% One static mismatch, calibration and flash-offset realization per chip.
rng(p.seed+chip,'twister');
cu=[1 2 4 8 16 32 2 4 8 16 2 2 4 8 16 8 8 16 32 64 4 4 12];
actual=cu+sqrt(cu).*randn(size(cu))*p.capSD;
w=network(actual)*p.F; wn=network(cu)*p.F;
% Calibration in units of the low 6-bit section. Scale by measured low-array gain.
digital=w; low=15:20; ratio=sum(w(low))/sum(wn(low));
digital(low)=wn(low)*ratio;
digital(1:14)=w(1:14)+p.calSD*randn(1,14);
offset=p.flash*randn(1,3);
rng(seed,'twister'); b=round(p.fin(tone)*L/p.fs);freq=b*p.fs/L;
th=2*pi*mod(b*(0:L-1)',L)/L+2*pi*rand;
X=[ones(L,1),sin(th),cos(th)];A=p.F*10^(p.level(tone)/20);v=A*X(:,2);
phi=th+2*pi*freq*p.jitter*randn(L,1);
src=A*(sin(phi)+10^(p.hd2/20)*cos(2*phi)+10^(p.hd3/20)*sin(3*phi))+p.src(tone)*randn(L,1);
held=src+p.sample*randn(L,1);
g=1+p.refppm*1e-6*randn(L,1);
% Cholesky shares the same noise draws between scenarios.
noise=randn(L,18+p.N)*chol(C)*p.sigma;
b1=2*(src>=offset(2))-1;
b2=2*(src>=b1.*g*(p.F/2)+offset(1)+(offset(3)-offset(1))*(b1>0))-1;
target=w(1)*b1+w(2)*b2;d=digital(1)*b1+digital(2)*b2;
dac=zeros(L,1); last=dac;
h=exp(-p.Tsar/18/p.tau); he=exp(-p.dt/p.tau);
for i=3:20
    dac=target+h*(dac-target);
    last=2*(held-g.*dac+noise(:,i-2)+p.memory*last>=0)-1;
    target=target+w(i)*last; d=d+digital(i)*last;
end
% Branch before the first extra comparison. Search and fixed threshold
% reuse the same analog starting state, reference and comparator noise.
state=struct('held',held,'g',g,'target',target,'dac',dac,'last',last,...
    'noise',noise(:,19:end),'halfStep',wn(end),'weightRatio',w(end)/wn(end));
K=zeros(L,p.N,'uint8');count=zeros(L,1,'uint8');
for n=1:p.N
    dac=target+he*(dac-target); % fixed target, no linear search
    last=2*(held-g.*dac+noise(:,18+n)+p.memory*last>=0)-1;
    count=count+uint8(last>0); K(:,n)=count;
end
end
function w=network(c)
s=[sum(c(1:6)) sum(c(7:10)) sum(c(11:15)) sum(c(16:20))];
B=diff(eye(4)); M=diag(s)+B'*diag(c(21:23))*B;
r=M\[0;0;0;1];w=fliplr(c(1:20).*repelem(r',[6 4 5 5]));
assert(abs(sum(w)-1)<1e-10 && all(w>0))
end
