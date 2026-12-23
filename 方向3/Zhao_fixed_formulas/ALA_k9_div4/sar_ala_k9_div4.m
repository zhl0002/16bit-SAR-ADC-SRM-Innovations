function results = sar_ala_k9_div4()
% SAR ADC 固定残差比较，(k-9)/4 LSB，10 次和 18 次。
% 运行 results = sar_ala_k9_div4; 即可生成图和数据。仅使用基础 MATLAB。
% 原型结构参见 Zhao et al. TCAS-I (2024) 图13。新估计式与比较次数按本次设置。
out = fileparts(mfilename('fullpath'));
prev = rng; cleanup = onCleanup(@() rng(prev));
p.fs = 1e6; p.FSpp = 6.6; p.bits = 16; p.n = 100000;
p.tone = [1030 478000]; p.level = -2.5;
p.sampleNoise = 20.3e-6; p.unitC = 147e-15; p.sampleC = 20.1e-12;
p.reps = 12; p.seed = 202412; p.N = [10 18]; p.sigmaLSB = 1.5;
p.fsRms = p.FSpp/(2*sqrt(2));
[p.w,p.g,p.Ceq] = weights(p);
p.lsb = p.w(end);
p.compNoise = p.sigmaLSB*p.lsb;
fprintf('Single-ended step %.6f uV, comparator %.6f uV RMS\n',1e6*p.lsb,1e6*p.compNoise);
assert(abs(p.Ceq-p.sampleC)<.1e-12)
assert(isequal(estimate([0 5 9 10 18]),[-9 -4 0 1 9]/4))
% 固定工作点先独立运行。两个频点各做12组，相同记录内共享输入和比较器判决。
raw = zeros(p.reps,2,2,5);
for f=1:2
    for t=1:p.reps
        rng(p.seed+100*(f-1)+t-1,'twister')
        a = record(p,p.tone(f),p.compNoise);
        raw(t,:,f,:) = reshape([a.sndr;a.fsndr;a.nr;a.nd*1e6;a.dc*1e6]',1,2,1,5);
        if t==1, first(f)=a; end %#ok<AGROW>
    end
end
M = reshape(mean(raw,1),4,5);
S = reshape(std(raw,0,1),4,5);
results = table(repelem(p.tone(:),2),repmat(p.N(:),2,1),repmat(p.sigmaLSB,4,1),...
    M(:,1),S(:,1),M(:,2),M(:,3),M(:,4),M(:,5),...
    'VariableNames',{'Tone_Hz','Comparisons','Sigma_LSB','SNDR_dB','RunSD_dB',...
    'SNDR_FS_dBFS','ConversionNR_dB','NoiseDist_uVrms','OutputDC_uV'});
disp(results)
writetable(results,fullfile(out,'results.csv'))
% 附图仅扫描本次两种模式。手动把1.5 LSB纳入原0.2 LSB间隔网格，直接复用工作点结果。
q = unique([0:.2:2 p.sigmaLSB])';
Z = zeros(numel(q),4);
for i=1:numel(q)
    if q(i)==p.sigmaLSB
        Z(i,:) = [M(1:2,1)' M(1:2,3)'];
    else
        tmp = zeros(p.reps,4);
        for t=1:p.reps
            rng(p.seed+t-1,'twister')
            b = record(p,p.tone(1),q(i)*p.lsb);
            tmp(t,:) = [b.sndr b.nr];
        end
        Z(i,:)=mean(tmp,1);
    end
end
sweep = array2table([q Z],'VariableNames',{'sigma_LSB','SNDR10_dB','SNDR18_dB','NR10_dB','NR18_dB'});
writetable(sweep,fullfile(out,'sweep.csv'))
save(fullfile(out,'records.mat'),'p','first','results','raw','sweep');
plots(out,p,results,first,q,Z)
end

function est = estimate(k)
% 正判决的个数为 k。两个 N 使用同一公式，保留直流及小数位。
est = (k-9)/4;
end

function a = record(p,fin,sigma)
K = round(fin*p.n/p.fs);
assert(abs(K*p.fs/p.n-fin)<1e-8 && K>0 && K<p.n/2)
phi = 2*pi*mod(K*(0:p.n-1)',p.n)/p.n;
a.vin = p.FSpp/2*10^(p.level/20)*sin(phi);
a.held = a.vin+p.sampleNoise*randn(p.n,1);
a.base = convert(a.held,p,sigma);
% 正常转换后固定 DAC，不搜索、不更新残差。比较器全部使用同一噪声标准差。
r = a.held-a.base;
D = (r+sigma*randn(p.n,max(p.N))>=0);
a.k = [sum(D(:,1:p.N(1)),2) sum(D,2)];
assert(all(a.k(:,2)>=a.k(:,1) & a.k(:,2)-a.k(:,1)<=8))
a.y = a.base+p.lsb*estimate(a.k);
% 另按正负判决之和验证公式。D 为逻辑量，2D-1 取正负 1。
sumD = [sum(2*D(:,1:10)-1,2) sum(2*D-1,2)];
assert(max(abs((a.y-a.base)/p.lsb-(sumD+[10 18]-18)/8),[],'all')<1e-9)
a.dc = mean(a.y,1);
% 相对保持电压的转换误差降噪量，直接计算均方误差，保留直流偏移。
a.nr = 10*log10(mean(r.^2)./mean((a.y-a.held).^2,1));
% 单边功率谱包含所有谐波和奈奎斯特点；计算SNDR时排除直流。
F=fft(a.y,[],1)/p.n; P=abs(F(1:p.n/2+1,:)).^2;
P(2:end-1,:)=2*P(2:end-1,:);
a.freq = (0:p.n/2)'*(p.fs/p.n);
a.dbfs = 10*log10(max(realmin,P/p.fsRms^2));
sig = P(K+1,:); P([1 K+1],:)=0;
nd = sum(P,1); a.nd=sqrt(nd);
a.sndr = 10*log10(sig./nd);
a.fsndr = 10*log10(p.fsRms^2./nd);
Q = [ones(p.n,1) sin(phi) cos(phi)];
e = a.y-Q*(Q\a.y);
assert(max(abs(mean(e.^2,1)./nd-1))<1e-7)
assert(max(abs(a.sndr-a.fsndr-p.level))<.001)
end

function [w,g,Ceq] = weights(p)
% 图13，从低端向比较器端消去浮置节点。末段含10个接地的附加 C。
% 对负载 L 和桥电容 B，等效负载为 L*B/(L+B)，传输系数为 B/(L+B)。
A = [64 32 16 8 8]; B = [16 8 4 2 2]; D = [16 8 4 2 1];
L4 = sum(D)+10; h4 = 3/(3+L4);
L3 = sum(B)+h4*L4; h3 = 4/(4+L3);
L2 = sum(B)+h3*L3; h2 = 12/(12+L2);
g = [1 h2 h2*h3 h2*h3*h4];
u = [A B*g(2) B*g(3) D*g(4)];
% 附加电容不采样输入。理想位权校准，将正常转换的满幅归一至3.3 V峰值。
Ceq = sum(u)*p.unitC;
w = (p.FSpp/2)*u/sum(u);
end

function y = convert(v,p,sigma)
% 图13，理想2位Flash决定C29和C28，三阈值分别为 -FSpp/4, 0, FSpp/4。
% 以下约定残差 r=Vin_held-VDAC，故估计的残差加到VDAC上。
firstBit = 2*(v>=0)-1;
secondBit = 2*((v>=p.FSpp/4) | (v<0 & v>=-p.FSpp/4))-1;
y = firstBit*p.w(1) + secondBit*p.w(2);
for j=3:20
    d = 2*(v-y+sigma*randn(size(v))>=0)-1;
    y = y+p.w(j)*d;
end
end

function plots(out,p,R,first,q,Z)
font = 'Microsoft YaHei';
if any(strcmp(listfonts,'微软雅黑')), font = '微软雅黑'; end
ink = [0.09 0.17 0.26]; sub = [0.30 0.38 0.46];
teal = [0.00 0.46 0.42]; blue = [0.16 0.32 0.72];
col = [blue; teal];
names = {'仅平均 · 10 次','仅平均 · 18 次'};
tone = {'1.03 kHz','478 kHz'};
fig = canvas(1170,560);
ax = axes(fig,'Position',[0 0 1 1],'Visible','off','XLim',[0 1],'YLim',[0 1]);
hold(ax,'on')
label(ax,.045,.91,'比较器噪声为 1.5 LSB 时的 SNDR',21,ink,'bold','left',font)
label(ax,.045,.82,'无线性搜索    /    残差估计 (k − 9) / 4 LSB    /    1 MS/s    /    输入 −2.5 dBFS    /    12 组 100 000 点记录',12,sub,'normal','left',font)
xmin = floor(min(R.SNDR_dB))-1; xmax = ceil(max(R.SNDR_dB)) + 1;
xx = @(v) .245+(v-xmin)/(xmax-xmin)*.403;
for v = xmin:1:xmax
    line(ax,[xx(v) xx(v)],[.205 .707],'Color',[.87 .90 .93]);
    label(ax,xx(v),.177,num2str(v),10,sub,'normal','center',font)
end
line(ax,[.04 .96],[.71 .71],'Color',[.77 .82 .86]);
label(ax,.045,.754,'模式及附加比较次数',11,sub,'bold','left',font)
label(ax,.445,.754,'SNDR（dB）',12,ink,'bold','center',font)
for f=1:2
    label(ax,.746+.142*(f-1),.785,tone{f},12,ink,'bold','center',font)
    label(ax,.746+.142*(f-1),.742,'均值 ± 标准差 (dB)',10,sub,'normal','center',font)
end
for j=1:2
    y = .576-(j-1)*.239;
    label(ax,.045,y,names{j},12,col(j,:),'bold','left',font)
    for f=1:2
        k = (f-1)*2+j; yy = y+(1.5-f)*.045;
        if f==1, fc=col(j,:); mk='o'; else, fc=[1 1 1]; mk='s'; end
        line(ax,[xx(xmin) xx(R.SNDR_dB(k))],[yy yy],'Color',.66+.34*col(j,:),'LineWidth',2.8)
        plot(ax,xx(R.SNDR_dB(k)),yy,mk,'MarkerEdgeColor',col(j,:),'MarkerFaceColor',fc,'MarkerSize',7,'LineWidth',1.5)
        str = sprintf('%.2f ± %.3f',R.SNDR_dB(k),R.RunSD_dB(k));
        label(ax,.746+.142*(f-1),y,str,11.5,col(j,:),'bold','center',font)
    end
end
line(ax,[.04 .96],[.14 .14],'Color',[.77 .82 .86]);
plot(ax,.052,.092,'o','MarkerEdgeColor',ink,'MarkerFaceColor',ink)
plot(ax,.167,.092,'s','MarkerEdgeColor',ink,'LineWidth',1.3)
label(ax,.066,.092,'1.03 kHz',11,ink,'normal','left',font)
label(ax,.181,.092,'478 kHz',11,ink,'normal','left',font)
label(ax,.285,.092,'SNDR 以实际基波功率为参考，排除直流，保留谐波。',11,sub,'normal','left',font)
label(ax,.045,.044,'单端末级步长为 42.71 µV，比较器输入等效噪声为 64.07 µV RMS。标准差按 12 组独立记录计算。',10.5,sub,'normal','left',font)
finish(fig,out,'SNDR.png');

fig = canvas(1200,735);
head(fig,'比较器噪声为 1.5 LSB 时的单边输出频谱','首组记录    /    1 MS/s    /    100 000 点相干 FFT    /    10 Hz 每频点    /    纵轴为 dBFS/bin',font,ink,sub)
for f=1:2
    for j=1:2
        ax = axes(fig,'Position',[.074+.481*(f-1) .514-.395*(j-1) .407 .282]);
        hold(ax,'on')
        a = first(f);
        plot(ax,a.freq(2:end)/1000,a.dbfs(2:end,j),'Color',.35+.65*col(j,:),'LineWidth',.45)
        % 按图20使用对数频率轴展开低频；图21的近奈奎斯特信号用线性轴展示。
        bin = 1+round(p.tone(f)*p.n/p.fs);
        line(ax,p.tone(f)/1000*[1 1],[-180 a.dbfs(bin,j)],'Color',col(j,:),'LineWidth',1.6)
        axis(ax,[0 500 -180 0])
        set(ax,'FontName',font,'FontSize',10,'XTick',0:100:500,'YTick',-180:60:0,...
            'XColor',sub,'YColor',sub,'TickDir','out','GridAlpha',.16)
        xpos = 250;
        if f==1
            set(ax,'XLim',[.01 500],'XScale','log','XTick',[.01 .1 1 10 100 500],...
                'XTickLabel',{'0.01','0.1','1','10','100','500'},'XMinorTick','off')
            xpos = 22;
        end
        grid(ax,'on')
        if j==1, title(ax,tone{f},'FontSize',15,'Color',ink); end
        if j==2, xlabel(ax,'频率 (kHz)'); end
        label(ax,xpos,-34,names{j},10.5,col(j,:),'bold','center',font)
        label(ax,xpos,-84,sprintf('SNDR  %.2f dB',a.sndr(j)),10.5,ink,'normal','center',font)
    end
end
finish(fig,out,'FFT.png');

fig = canvas(1200,635);
head(fig,'比较器噪声对无线性搜索 ALA 的影响','1.03 kHz 输入    /    残差估计 (k − 9) / 4 LSB    /    每点 12 组 100 000 点记录    /    灰色虚线为 1.5 LSB 工作点',font,ink,sub)
for f=1:2
    ax = axes(fig,'Position',[.080+.48*(f-1) .23 .40 .53]);
    hold(ax,'on'); grid(ax,'on')
    xline(ax,p.sigmaLSB,'--','Color',[.50 .55 .61],'LineWidth',1.2,'HandleVisibility','off')
    for j=1:2
        style = '-o'; mk = 'o';
        if j==2, style='--s'; mk='s'; end
        idx = j+2*(f-1);
        plot(ax,q,Z(:,idx),style,'Color',col(j,:),'LineWidth',1.7,'MarkerSize',5,'MarkerFaceColor','white')
        plot(ax,p.sigmaLSB,Z(q==p.sigmaLSB,idx),mk,'Color',col(j,:),'MarkerSize',7,...
            'MarkerFaceColor',col(j,:),'HandleVisibility','off')
    end
    set(ax,'FontName',font,'FontSize',10,'XTick',0:.2:2,'XColor',sub,'YColor',sub,'GridAlpha',.15)
    xlabel(ax,'比较器噪声标准差 (LSB)','FontSize',11)
    if f==1
        ylim(ax,[min(86,floor(min(min(Z(:,1:2))))-1) max(99,ceil(max(max(Z(:,1:2))))+1)]); ylabel(ax,'SNDR (dB)')
        title(ax,'含采样噪声的整机 SNDR','FontSize',14,'Color',ink)
    else
        nrLimits = [2*floor((min(min(Z(:,3:4)))-.5)/2) 2*ceil((max(max(Z(:,3:4)))+.5)/2)];
        ylim(ax,nrLimits); yticks(ax,nrLimits(1):2:nrLimits(2)); ylabel(ax,'降噪量 (dB)')
        title(ax,'相对于保持电压的转换误差降噪量','FontSize',14,'Color',ink)
    end
end
leg = axes(fig,'Position',[0 0 1 1],'Visible','off','XLim',[0 1],'YLim',[0 1]);
hold(leg,'on')
for j=1:2
    x=.118+(j-1)*.422; y=.072;
    style='-o'; if j==2, style='--s'; end
    plot(leg,[x x+.017 x+.034],[y y y],style,'MarkerIndices',2,'Color',col(j,:),...
        'LineWidth',1.7,'MarkerSize',5,'MarkerFaceColor','white')
    str=sprintf('%s    /    1.5 LSB 时 SNDR %.2f dB',names{j},R.SNDR_dB(j));
    label(leg,x+.042,y,str,11,ink,'normal','left',font)
end
finish(fig,out,'noise_sweep.png');
end

function fig = canvas(w,h)
fig = figure('Visible','off','Color','w','Units','pixels','Position',[30 30 w h],...
    'PaperPositionMode','auto','InvertHardcopy','off','Renderer','painters');
end

function head(fig,str,subtitle,font,ink,sub)
ax=axes(fig,'Position',[0 0 1 1],'Visible','off','XLim',[0 1],'YLim',[0 1]);
t = min(.078,51/fig.Position(4));
label(ax,.044,1-t,str,20,ink,'bold','left',font)
label(ax,.044,1-1.95*t,subtitle,11,sub,'normal','left',font)
end

function label(ax,x,y,str,sz,c,wt,align,font)
text(ax,x,y,str,'FontName',font,'FontSize',sz,'Color',c,'FontWeight',wt,...
    'HorizontalAlignment',align,'VerticalAlignment','middle','Interpreter','none');
end

function finish(fig,out,name)
print(fig,fullfile(out,name),'-dpng','-r160');
close(fig)
end
