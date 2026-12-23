function p=settings_adc
% Voltages in differential input-referred uV, time constants in s.
p.fs=5e6;p.F=3.3e6;p.unit=80;p.sigma=.9*p.unit;p.sample=22.2;
p.N=32;p.fin=[2136 1002500];p.level=[-1.45 -1.48];
p.Tsar=60e-9;p.dt=3e-9;p.Taz=20e-9;p.Tsample=50e-9;
p.fcAZ=20e6;p.jitter=2e-12;p.calSD=38/sqrt(64);
% Scenario assumptions. Neither noise source levels nor RC are taken from SNDR.
p.src=[15 55];p.refppm=4;p.hd2=-118;p.hd3=-110;
p.capSD=.005;p.tau=.50e-9;p.memory=2;p.flash=1000;p.pole=500e6;
p.L=2^18;p.nchips=12;p.trainL=2^16;p.ntrain=8;p.seed=73511;
p.tone=round(p.fin*p.L/p.fs)*p.fs/p.L;
end
