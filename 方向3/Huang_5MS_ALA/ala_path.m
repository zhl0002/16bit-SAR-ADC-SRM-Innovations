function a=ala_path(p,s,n,quiet)
% Signed search steps include the first reversal (Zhao Fig.4 and Eq.11).
% quiet = true disables additive comparator noise ONLY during linear search.
% Stop time Inf means no reversal by n. The closed-loop path has no access
% to the quiet reference, true residual, or future comparator outcomes.
L=numel(s.dac);dac=s.dac;d=s.last;he=exp(-p.dt/p.tau);
searching=true(L,1);S=zeros(L,1);V=S;T=inf(L,1);
a.S=zeros(L,n,'int8');a.V=a.S;
for k=1:n
    tar=s.target+p.unit*s.weightRatio*S;
    dac=tar+he*(dac-tar);
    w=s.noise(:,k);
    if quiet,w(searching)=0;end
    prev=d;
    d=2*(s.held-s.g.*dac+w+p.memory*prev>=0)-1;
    S=S+searching.*d;
    V=V+(~searching).*d;
    if k>1
        flip=searching & (d~=prev);
        T(flip)=k;searching(flip)=false;
    end
    a.S(:,k)=int8(S);a.V(:,k)=int8(V);
end
a.T=T;
end
