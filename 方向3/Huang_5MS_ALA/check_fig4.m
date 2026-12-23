function check_fig4(p)
% Same initial -2.5 LSB and same eight comparator noise draws.
% Noise on cycle 3 forces the early reversal in the noisy-search branch.
p.memory=0;p.unit=1;p.tau=0.01*p.dt;
s=struct('dac',zeros(3,1),'target',0,'held',[-2.5;20;6.5],'g',1,...
    'last',0,'weightRatio',1,'noise',zeros(3,8));
s.noise(1,[3 7])=.8;
a=ala_path(p,s,8,false);q=ala_path(p,s,8,true);
assert(a.T(1)==3 && q.T(1)==4)
assert(isequal(diff([0 double(q.S(1,:))+double(q.V(1,:))]),[-1 -1 -1 1 -1 -1 1 -1]))
assert(isequal(diff([0 double(a.S(1,:))+double(a.V(1,:))]),[-1 -1 1 -1 -1 -1 -1 -1]))
assert(q.S(1,8)==-2 && q.V(1,8)==-2 && a.S(1,8)==-1 && a.V(1,8)==-5)
assert(isinf(a.T(2)) && a.S(2,8)==8 && a.V(2,8)==0)
assert(a.T(3)==8 && a.S(3,8)==6 && a.V(3,8)==0)
disp('Zhao Fig.4(a,b), no transition and final transition tests passed.')
end
