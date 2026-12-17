function [results, fit] = reproduce_lmmse()
% Reproduce the fixed-CDAC linear estimator and paired ALA controls.
% MATLAB R2022b, no extra toolbox. All voltages in single-ended LSB.
state = rng;
restore = onCleanup(@() rng(state)); %#ok<NASGU>
fit = fitGain();
fprintf('N=20: E[XT] = %.8f, E[T^2] = %.8f, a = %.9f\n', ...
    fit.cross, fit.power, fit.gain);
fprintf('MSE cost of rounding a to 3/20 = %.8g LSB^2\n', fit.penalty);

sigma = [0.9 0.8 1.0 0.82 0.84 0.86 0.88 0.92 0.94 0.96 0.98];
reps = [100 50 50 repmat(30,1,8)];
fprintf('N=10: separately fitted slope = %.9f; test uses 0.3\n',fit.gain10);
labels = ["Eq10_10"; "ALA10"; "Eq10_20"; "ALA20"; "Fixed10"; "Fixed20"];
rows = zeros(numel(sigma)*6, 12);
for i = 1:numel(sigma)
    db = zeros(reps(i),7);
    inSSE = zeros(1,7);
    outSSE = zeros(1,7);
    nOut = 0;
    for j = 1:reps(i)
        [raw,x,z] = sarTrial(7500000+j, sigma(i));
        % All decoders see the same sample and per-cycle noise.
        % The digital fixed-threshold decoder only sees K.
        K10 = sum(x+z(:,1:10) >= 0, 2);
        K20 = sum(x+z >= 0, 2);
        correction = [zeros(size(x)), (K10-5)/5, ala(x,z(:,1:10)), ...
            (K20-10)/10, ala(x,z), 3*(K10-5)/10, (3*K20-30)/20];
        db(j,:) = coherentSNDR(raw + correction);
        % Classify by original residue, before any additional decisions.
        outside = abs(x)>1.5;
        e2 = (correction-x).^2;
        inSSE = inSSE + sum(e2(~outside,:),1);
        outSSE = outSSE + sum(e2(outside,:),1);
        nOut = nOut + sum(outside);
    end
    n = numel(x)*reps(i);
    mse = (inSSE+outSSE)'/n;
    block = [repmat([sigma(i), n, 100*nOut/n],7,1), ...
        mean(db,1)', mse, inSSE'/(n-nOut), outSSE'/nOut, ...
        100*outSSE'./(inSSE+outSSE)', mse/mse(1), zeros(7,1), ...
        repmat(mean(db(:,1)),7,1), mean(db-db(:,1),1)'];
    rows(6*i-5:6*i,:) = block(2:7,:);
end
for j = 1:6
    idx = j:6:size(rows,1);
    rows(idx,10) = 100*(rows(idx,9)/rows(j,9)-1);
end
results = array2table(rows,'VariableNames',{'sigma','samples','outsidePct', ...
    'SNDR','MSE','insideMSE','outsideMSE','outsideSharePct','ratio','driftPct', ...
    'rawSNDR','improvement'});
results.method = repmat(labels,numel(sigma),1);
disp(results(1:6,:));
for j = 1:6
    fprintf('%s max |drift| = %.3f %%\n',char(labels(j)),max(abs(rows(j:6:end,10))));
end
end

function fit = fitGain()
% Estimate a symmetric prior on a 1/256-LSB grid from disjoint trials.
s = 0.9;
u = (-1536:1536)'/256;
h = zeros(size(u));
for j = 1:20
    [~,x] = sarTrial(7100000+j,s);
    bin = 1537 + max(-1536,min(1536,round(x*256)));
    h = h + accumarray(bin,1,size(u));
end
w = (h+flipud(h))/(2*sum(h));
p = 0.5*erfc(-u/(sqrt(2)*s));
mu = 20*(p-0.5);                     % E[T | X=u]
varT = 20*p.*(1-p);                  % Var(T | X=u)
fit.cross = sum(w.*u.*mu);
fit.power = sum(w.*(varT+mu.^2));
fit.gain = fit.cross/fit.power;
fit.penalty = fit.power*(fit.gain-3/20)^2;
fit.gain10 = sum(w.*u.*(mu/2))/sum(w.*(varT/2+(mu/2).^2));
end

function [raw,x,z] = sarTrial(seed,s)
% Nominal split CDAC. The bridge and load capacitances are in unit caps.
rng(seed,'twister');
L = 100000;
cap = {[1 2 4 8 16], [2 2 4 8 16], [2 2 4 8 16], [8 8 16 32 64]};
B = diff(eye(4),1,1);
C = diag(cellfun(@sum,cap)+[10 0 0 0]) + B'*diag([3 4 12])*B;
v = C\[0;0;0;1];
unit = 3.3*v(1);
full = 3.3/unit;
w = fliplr([cap{1}*v(1) cap{2}*v(2) cap{3}*v(3) cap{4}*v(4)])/v(1);
t = (0:L-1)'*(2*pi/L);
held = full*10^(-2.5/20)*sin(103*t+2*pi*rand) + 20.3e-6/unit*randn(L,1);
noise = s*randn(L,38);
% Ideal 2-bit flash, then 18 noisy SAR decisions.
b1 = 2*(held>=0)-1;
b2 = 2*(held>=b1*full/2)-1;
raw = w(1)*b1+w(2)*b2;
for j = 3:20
    raw = raw+w(j)*(2*(held-raw+noise(:,j-2)>=0)-1);
end
x = held-raw;
z = noise(:,19:38);
end

function correction = ala(x,z)
% Include the first reversal in the search sum. Freeze after that cycle.
S = zeros(size(x)); M = S; Q = S; prev = S;
active = true(size(x));
for j = 1:size(z,2)
    d = 2*(x-S+z(:,j)>=0)-1;
    reversal = active & (j>1) & (d~=prev);
    Q = Q + (~active).*d;
    M = M + ~active;
    S = S + active.*d;
    active = active & ~reversal;
    prev = d;
end
correction = S + Q./max(1,M);        % No fine correction if M=0.
end

function db = coherentSNDR(y)
L = size(y,1);
P = abs(fft(y,[],1)/L).^2;
signal = P(104,:)+P(L-102,:);
P([1 104 L-102],:) = 0;
db = 10*log10(signal./sum(P,1));
end
