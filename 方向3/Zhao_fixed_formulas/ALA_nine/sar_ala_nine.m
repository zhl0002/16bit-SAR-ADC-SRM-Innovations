function results = sar_ala_nine()
% SAR_ALA  Zhao et al., TCAS-I (2024), DOI 10.1109/TCSI.2024.3404493
% 在本文件所在目录执行 results = sar_ala_nine;  仅需基础 MATLAB。
% 电压均为差分输入等效值，内部以 V 为单位。输出文件写到本文件目录。
% 论文图20/21的芯片测量数据仅用于对照，不参与波形生成或参数拟合。
out = fileparts(mfilename('fullpath'));
prev = rng; cleanup = onCleanup(@() rng(prev));
p.fs = 1e6; p.FSpp = 6.6; p.bits = 16; p.n = 100000;
p.tone = [1030 478000]; p.level = -2.5;
p.sampleNoise = 20.3e-6; p.compNoise = 38e-6;
p.unitC = 147e-15; p.sampleC = 20.1e-12; p.tempC = 27;
p.reps = 12; p.seed = 202412;
p.mode = {'Off','ALA10','ALA20','Avg10','Avg20','New10','New20','Fixed10','Fixed20'};
p.N = [0 10 20 10 20 10 20 10 20]; p.search = [false true true false false false false false false];
p.fsRms = p.FSpp/(2*sqrt(2));
[p.w,p.g,p.Ceq] = weights(p);
p.lsb = p.w(end);  % 式(10)(11)中单端 LSB，含冗余及桥接衰减
fprintf('Ceq = %.5f pF, step = %.6f uV, sigma = %.5f LSB\n',...
    p.Ceq*1e12,p.lsb*1e6,p.compNoise/p.lsb);
assert(abs(p.Ceq-p.sampleC)<0.1e-12)
validate_model(p);
W = table((29:-1:10)', p.w(:)*1e6, p.w(:)/p.lsb,...
    'VariableNames',{'CapIndex','InputStep_uV','Weight_LSB'});
writetable(W,fullfile(out,'weights.csv'));
% 图20/21。各次实验分别做 100k 点 FFT，不跨记录拼接。
raw = zeros(p.reps,9,2,7);
for f = 1:2
    for t = 1:p.reps
        rng(p.seed+100*(f-1)+t-1,'twister');
        a = record(p,p.tone(f),p.compNoise);
        raw(t,:,f,:) = reshape([a.sndr; a.fsndr; a.nr; a.xbar; a.noFlip; a.nd*1e6; mean(a.y,1)*1e6]',1,9,1,7);
        if t==1, first(f) = a; end %#ok<AGROW>
    end
end
M = reshape(mean(raw,1),18,7);
S = reshape(std(raw,0,1),18,7);
ref = [91.8;95.1;nan(7,1);90;92.1;nan(7,1)];
results = table(repelem(p.tone(:),9),repmat(p.mode',2,1),repmat(p.N',2,1),...
    M(:,1),S(:,1),M(:,1)-repelem(M([1 10],1),9),M(:,2),ref,M(:,2)-ref,...
    M(:,3),M(:,4),M(:,5),M(:,6),M(:,7),'VariableNames',{'Tone_Hz','Mode','Extra_N',...
    'SNDR_dB','RunSD_dB','Gain_dB','SNDR_FS_dBFS','Paper_dBFS','DiffFromPaper_dB',...
    'ConversionNR_dB','MeanSearchSteps','NoFlipFraction','NoiseDist_uVrms','OutputDC_uV'});
disp(results(:,1:9))
writetable(results,fullfile(out,'results.csv'));
% 图8/11的噪声扫描。沿用图20输入；分别输出转换残差降噪量和整机 SNDR。
q = (0:0.2:2)'; Z = zeros(numel(q),20);
for i=1:numel(q)
    rng(p.seed,'twister');
    b = record(p,p.tone(1),q(i)*p.lsb);
    Z(i,:) = [b.sndr b.nr b.searchReduction b.outOfRange];
end
sweep = array2table([q Z],'VariableNames',[{'sigma_LSB'},strcat('SNDR_',p.mode),...
    strcat('NR_',p.mode),{'SearchMSEgain10_dB','OutsideLSB10'}]);
writetable(sweep,fullfile(out,'sweep.csv'));
save(fullfile(out,'records.mat'),'p','first','results','raw','sweep','W');
plots(out,p,results,first,q,Z);
fprintf('All checks passed. Results saved in %s\n',out);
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
% 以下约定残差 r=Vin_held-VDAC，故式(11)的校正加到VDAC上。
firstBit = 2*(v>=0)-1;
secondBit = 2*((v>=p.FSpp/4) | (v<0 & v>=-p.FSpp/4))-1;
y = firstBit*p.w(1) + secondBit*p.w(2);
for j=3:20
    d = 2*(v-y+sigma*randn(size(v))>=0)-1;
    y = y+p.w(j)*d;
end
end

function [est,x,rr,flipped] = ala(r,noise,step,search)
% 图4、式(10)(11)，每一行是一个采样。N是总预算，含翻转当次。
% 对每个采样独立检测相邻额外判决的首次异号，翻转后锁住 DAC。
% 20次为等步长行为扩展，保持原桥接比，未直接并接10个额外负载。
[m,N] = size(noise); rr = r; x = zeros(m,1); sumD = x; sumAvg = x;
active = repmat(search,m,1); flipped = false(m,1); prev = x;
for j=1:N
    d = 2*(rr+noise(:,j)>=0)-1;
    shift = active.*d;
    sumD = sumD+shift;
    sumAvg = sumAvg+(d-shift);
    x = x+active;
    rr = rr-shift*step;
    if j>1
        flipNow = active & (d~=prev);
        flipped = flipped | flipNow;
        active(flipNow) = false;
    end
    prev = d;
end
% x=N时无剩余平均次数，直接保留搜索累加值。无搜索时 x=0。
est = step*(sumD+sumAvg./max(N-x,1));
end

function a = record(p,fin,sigma)
K = round(fin*p.n/p.fs);
assert(abs(K*p.fs/p.n-fin)<1e-8 && K>0 && K<p.n/2)
% 用整数相位索引生成相干正弦，避免高频点相位累加误差。
phi = 2*pi*mod(K*(0:p.n-1)',p.n)/p.n;
a.vin = p.FSpp/2*10^(p.level/20)*sin(phi);
a.held = a.vin+p.sampleNoise*randn(p.n,1);
base = convert(a.held,p,sigma);
r = a.held-base;
noise = sigma*randn(p.n,max(p.N));
a.y = repmat(base,1,9); a.xbar = zeros(1,9); a.noFlip = nan(1,9);
for j=2:5
    [est,x,rr,flip] = ala(r,noise(:,1:p.N(j)),p.lsb,p.search(j));
    a.y(:,j) = base+est;
    a.xbar(j) = mean(x);
    if p.search(j), a.noFlip(j) = mean(~flip); end
    if j==2
        a.searchReduction = 10*log10(mean(r.^2)/mean(rr.^2));
        a.outOfRange = mean(abs(rr)>p.lsb);
        a.steps10 = x;
    end
end
% 第6至9列保持 DAC 不动，与第4、5列共用比较判决。k 为正判决数。
% 两个固定公式均以末级步长为单位。保留直流，不对估计值截断。
for j = 6:7
    k = sum(r+noise(:,1:p.N(j))>=0,2);
    a.y(:,j) = base+p.lsb*((3*k-30)/20);    % 上次公式，10/20 次
    a.y(:,j+2) = base+p.lsb*((2*k-20)/10);  % 本次公式，10/20 次
    assert(max(abs(a.y(:,j-2)-(base+p.lsb*((2*k-p.N(j))/p.N(j)))))<1e-12)
end
% 10次时新式比原式少一个LSB；20次时新式是原式校正量的两倍。
assert(max(abs(a.y(:,8)-a.y(:,4)+p.lsb))<1e-12)
assert(max(abs((a.y(:,9)-base)-2*(a.y(:,5)-base)))<1e-12)
err = mean((a.y-a.held).^2,1); % 转换误差保留直流，SNDR 排除直流
a.nr = 10*log10(err(1)./err);
% 单边功率谱，单位 V^2/bin，保留所有谐波及奈奎斯特点。
F = fft(a.y,[],1)/p.n; P = abs(F(1:p.n/2+1,:)).^2;
P(2:end-1,:) = 2*P(2:end-1,:);
a.freq = (0:p.n/2)'*(p.fs/p.n);
a.dbfs = 10*log10(max(realmin,P/p.fsRms^2));
sig = P(K+1,:); P([1 K+1],:) = 0;
nd = sum(P,1); a.nd = sqrt(nd);
a.sndr = 10*log10(sig./nd);
a.fsndr = 10*log10(p.fsRms^2./nd);
assert(abs(a.sndr(8)-a.sndr(4))<1e-8)
% 用时域正交投影独立检查，排除单双边谱或索引错误。
Q = [ones(p.n,1) sin(phi) cos(phi)];
e = a.y-Q*(Q\a.y);
assert(max(abs(mean(e.^2,1)./nd-1))<1e-7)
assert(max(abs(a.sndr-a.fsndr-p.level))<0.001)
end

function validate_model(p)
% 对照图13的四节点电容矩阵，逐段消元与直接求解应得到相同的相对权重。
H = [128+12 -12 0 0; -12 32+12+4 -4 0; 0 -4 32+4+3 -3; 0 0 -3 41+3];
h = [1 0 0 0]/H;
assert(max(abs(h/h(1)-p.g))<1e-12)
% 图4两行判决序列可由足够大的正负激励强制产生。
D = [-1 -1 -1 1 -1 -1 1 -1; -1 -1 1 -1 -1 -1 -1 -1];
[a,x] = ala([0;0],100*D,1,true);
assert(isequal(x,[4;3]) && isequal(a,[-2.5;-2]))
assert(isequal(ala([0;0],100*D,1,false),mean(D,2)))
assert(ala(0,100*ones(1,10),1,true)==10)
assert(ala(0,100*[ones(1,9) -1],1,true)==8)
% 检查四段CDAC在无噪声下没有量程缺口，包含Flash边界。
v = linspace(-p.FSpp/2,p.FSpp/2,2^18+1)';
assert(max(abs(v-convert(v,p,0)))<=p.lsb*(1+1e-8))
end

function plots(out,p,R,first,q,Z)
font = 'Microsoft YaHei';
if any(strcmp(listfonts,'微软雅黑')), font = '微软雅黑'; end
ink = [0.09 0.17 0.26]; sub = [0.30 0.38 0.46];
teal = [0.00 0.46 0.42]; blue = [0.16 0.32 0.72];
orange = [.76 .285 .055];
purple = [.54 .19 .69];
col = [sub; teal; teal; blue; blue; orange; orange; purple; purple];
names = {'关闭 ALA','完整 ALA · 10 次','完整 ALA · 20 次','仅平均 · 10 次','仅平均 · 20 次',...
    '(3k−30)/20 · 10 次','(3k−30)/20 · 20 次','(2k−20)/10 · 10 次','(2k−20)/10 · 20 次'};
tone = {'1.03 kHz','478 kHz'};
fig = canvas(1170,935);
ax = axes(fig,'Position',[0 0 1 1],'Visible','off','XLim',[0 1],'YLim',[0 1]);
hold(ax,'on')
label(ax,.045,.925,'九种转换方式的 SNDR',21,ink,'bold','left',font)
label(ax,.045,.855,'16 位 SAR ADC    /    1 MS/s    /    输入 −2.5 dBFS    /    每个频点 12 组独立的 100 000 点记录',12,sub,'normal','left',font)
xx = @(v) .245+(v-90)/8*.403;
for v = 90:2:98
    line(ax,[xx(v) xx(v)],[.205 .707],'Color',[.87 .90 .93]);
    label(ax,xx(v),.177,num2str(v),10,sub,'normal','center',font)
end
line(ax,[.04 .96],[.71 .71],'Color',[.77 .82 .86]);
label(ax,.045,.754,'模式及附加比较次数',11,sub,'bold','left',font)
label(ax,.445,.754,'SNDR（dB）',12,ink,'bold','center',font)
for f=1:2
    label(ax,.746+.142*(f-1),.785,tone{f},12,ink,'bold','center',font)
    label(ax,.746+.142*(f-1),.742,'均值 / 增益 (dB)',10,sub,'normal','center',font)
end
for j=1:9
    y = .679-(j-1)*.055;
    label(ax,.045,y,names{j},12,col(j,:),'bold','left',font)
    for f=1:2
        k = (f-1)*9+j; yy = y+(1.5-f)*.018;
        if f==1, fc=col(j,:); mk='o'; else, fc=[1 1 1]; mk='s'; end
        line(ax,[xx(90) xx(R.SNDR_dB(k))],[yy yy],'Color',.66+.34*col(j,:),'LineWidth',2.8)
        plot(ax,xx(R.SNDR_dB(k)),yy,mk,'MarkerEdgeColor',col(j,:),'MarkerFaceColor',fc,'MarkerSize',7,'LineWidth',1.5)
        str = sprintf('%.2f   /   %+.2f',R.SNDR_dB(k),R.Gain_dB(k));
        if j==1, str=sprintf('%.2f   /   基准',R.SNDR_dB(k)); end
        label(ax,.746+.142*(f-1),y,str,11.5,col(j,:),'bold','center',font)
    end
end
line(ax,[.04 .96],[.14 .14],'Color',[.77 .82 .86]);
plot(ax,.052,.092,'o','MarkerEdgeColor',ink,'MarkerFaceColor',ink)
plot(ax,.167,.092,'s','MarkerEdgeColor',ink,'LineWidth',1.3)
label(ax,.066,.092,'1.03 kHz',11,ink,'normal','left',font)
label(ax,.181,.092,'478 kHz',11,ink,'normal','left',font)
label(ax,.285,.092,'以实际基波功率为参考，增益相对于同频点关闭 ALA 的结果。',11,sub,'normal','left',font)
label(ax,.045,.044,'蓝色采用原式 (2k − N) / N，橙色和紫色采用所列公式，均无线性搜索。k 为 N 次比较中的正判决次数。',10.5,sub,'normal','left',font)
finish(fig,out,'SNDR.png');

fig = canvas(1200,1930);
head(fig,'九种模式的单边输出频谱','首组记录    /    1 MS/s    /    100 000 点相干 FFT    /    10 Hz 每频点    /    纵轴为 dBFS/bin',font,ink,sub)
for f=1:2
    for j=1:9
        ax = axes(fig,'Position',[.074+.481*(f-1) .835-.096*(j-1) .407 .067]);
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
        if j==9, xlabel(ax,'频率 (kHz)'); end
        label(ax,xpos,-34,names{j},10.5,col(j,:),'bold','center',font)
        label(ax,xpos,-84,sprintf('SNDR  %.2f dB',a.sndr(j)),10.5,ink,'normal','center',font)
    end
end
finish(fig,out,'FFT.png');

fig = canvas(1200,635);
head(fig,'比较器噪声对线性搜索收益的影响','1.03 kHz 输入    /    每点 100 000 次采样    /    灰色虚线为 38 µV 对应的工作点    /    LSB 取单端末级步长',font,ink,sub)
for f=1:2
    ax = axes(fig,'Position',[.080+.48*(f-1) .23 .40 .53]);
    hold(ax,'on'); grid(ax,'on')
    xline(ax,p.compNoise/p.lsb,'--','Color',[.50 .55 .61],'LineWidth',1.2,'HandleVisibility','off')
    for j=1:9
        style = '-o'; if p.N(j)==20, style='--s'; end
        if f==1 && j==8
            % 蓝色与紫色的10次值完全重合，用同心圆同时标出，保持横纵坐标不变。
            plot(ax,q,Z(:,j),'o','Color',col(j,:),'LineWidth',1.2,'MarkerSize',8.3)
        else
            plot(ax,q,Z(:,j+9*(f-1)),style,'Color',col(j,:),'LineWidth',1.7,'MarkerSize',5,'MarkerFaceColor','white')
        end
    end
    set(ax,'FontName',font,'FontSize',10,'XTick',0:.2:2,'XColor',sub,'YColor',sub,'GridAlpha',.15)
    xlabel(ax,'比较器噪声标准差 (LSB)','FontSize',11)
    if f==1
        ylim(ax,[86 99]); ylabel(ax,'SNDR (dB)')
        title(ax,'含采样噪声的整机 SNDR','FontSize',14,'Color',ink)

    else
        ylim(ax,[-10 12]); yticks(ax,-10:2:12); ylabel(ax,'降噪量 (dB)')
        title(ax,'相对于保持电压的转换误差降噪量','FontSize',14,'Color',ink)
    end
end
% 下方按公式分列，10次与20次分别用实线圆点、虚线方块。
leg = axes(fig,'Position',[0 0 1 1],'Visible','off','XLim',[0 1],'YLim',[0 1]);
hold(leg,'on')
xs = [.069 .208 .394 .562 .765];
for j=1:9
    if j==1
        x=xs(1); y=.073;
    else
        x=xs(floor(j/2)+1); y=.096-.047*mod(j,2);
    end
    style='-o'; if p.N(j)==20, style='--s'; end
    plot(leg,[x x+.017 x+.034],[y y y],style,'MarkerIndices',2,'Color',col(j,:),...
        'LineWidth',1.7,'MarkerSize',5,'MarkerFaceColor','white')
    label(leg,x+.039,y,names{j},10.5,ink,'normal','left',font)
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
