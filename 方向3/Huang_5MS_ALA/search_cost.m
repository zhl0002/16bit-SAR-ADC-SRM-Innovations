function search_cost
% Post-processing of Huang_ALA_Fig4/run_fig4.m, no new analog simulation.
out=fileparts(mfilename('fullpath'));T=readtable(fullfile(out,'summary.csv'));
p=5310; % uW, Huang Fig. 4.18 used as a scale only
dt=3; % ns/decision, Huang p.84, neglect any additional switch delay
B=T(:,{'Tone','FinHz','N','SearchMean','NoAverage','Early','EarlyOut','ALA','BetaALA','ByEndpoint','Fixed'});
B.AvgFull=B.N-B.SearchMean;B.AvgFixed=B.N;B.MoreAvg_pct=100*B.SearchMean./B.AvgFull;
B.RemovedSteps_Mps=5*B.SearchMean;
B.FixedMinusOrig=B.Fixed-B.ALA;B.FixedMinusBeta=B.Fixed-B.BetaALA;
B.FixedMinusGroup=B.Fixed-B.ByEndpoint;
B.Nominal_ns=130+dt*B.N;
% For the SNDR-based Schreier FoM and unchanged bandwidth.
B.BreakEvenPowerCut_pct=100*(1-10.^(B.FixedMinusBeta/10));
B.BreakEven_uW_at5310=p*B.BreakEvenPowerCut_pct/100;
B.uW_per_pJstep=B.RemovedSteps_Mps;
writetable(B,fullfile(out,'same_count.csv'))
A=table;
for f=1:2
    Y=T(T.Tone==f,:);assert(isequal(Y.N,(4:23)'))
    if f==1, g=(9040:5:9240)'/100;else,g=(8740:5:8840)'/100;end
    v=NaN(length(g),4);
    methods={'ALA','BetaALA','ByEndpoint','Fixed'};
    for j=1:4
        for i=1:length(g)
            k=find(Y.(methods{j})>=g(i),1);
            if ~isempty(k),v(i,j)=Y.N(k);end
        end
    end
    G=table(f+0*g,g,v(:,1),v(:,2),v(:,3),v(:,4),...
        'VariableNames',{'Tone','Target_dB','OrigN','BetaN','GroupN','FixedN'});
    G.SavedOrig_ns=dt*(G.OrigN-G.FixedN);G.SavedBeta_ns=dt*(G.BetaN-G.FixedN);
    G.SavedGroup_ns=dt*(G.GroupN-G.FixedN);
    A=[A;G]; %#ok<AGROW>
end
writetable(A,fullfile(out,'same_sndr.csv'))
disp(A(A.Tone==1 & ismember(A.Target_dB,[90.5 91 91.5 92 92.25]),:))
Y=B(B.Tone==1,:);G=A(A.Tone==1 & ~isnan(A.FixedN),:);
font='Microsoft YaHei';if any(strcmp(listfonts,'微软雅黑')),font='微软雅黑';end
ink=[.09 .18 .29];slate=[.31 .4 .5];blue=[.14 .31 .76];teal=[0 .46 .41];
h=figure('Visible','off','Position',[30 30 1240 640],'Color','w','Renderer','painters',...
 'PaperPositionMode','auto','InvertHardcopy','off');
txt([.043 .894 .94 .09],'去掉线性搜索，在哪些条件下能节省时间？',21,ink,'bold')
txt([.044 .825 .95 .07],'Huang    /    16 bit    /    5 MS/s    /    0.9 LSB RMS    /    2.136 kHz    /    额外比较 4 至 23 次',12,slate,'normal')
for j=1:2
    ax=axes(h,'Position',[.079+.484*(j-1) .235 .395 .505]);hold(ax,'on');grid(ax,'on')
    set(ax,'FontName',font,'FontSize',11,'XColor',slate,'YColor',slate,'GridAlpha',.15,'TickDir','out')
    yline(ax,0,'-','Color',slate,'HandleVisibility','off');
    if j==1
        xlim(ax,[4 23]);xticks(ax,[4:2:22 23]);xlabel(ax,'额外比较总次数 N')
        ylim(ax,[-.4 2.2]);ylabel(ax,'无搜索方案的 SNDR 增益 (dB)')
        title(ax,'比较次数相同时的 SNDR 差值','FontSize',14,'Color',ink)
        curve(Y.N,Y.FixedMinusOrig,teal,'-s','相对原版完整 ALA')
        curve(Y.N,Y.FixedMinusBeta,blue,'--o','相对单系数完整 ALA')
        legend(ax,'Location','northeast','Box','off','FontSize',10.5)
    else
        xlim(ax,[90.4 92.3]);xticks(ax,90.5:.25:92.25);xtickangle(ax,25)
        xlabel(ax,'目标平均 SNDR (dB)');ylabel(ax,'无搜索方案节省的时间 (ns)')
        ylim(ax,[-17 11]);yticks(ax,-15:3:9)
        title(ax,'达到相同目标时的比较时间差','FontSize',14,'Color',ink)
        curve(G.Target_dB,G.SavedOrig_ns,teal,'-s','相对原版完整 ALA')
        curve(G.Target_dB,G.SavedBeta_ns,blue,'--o','相对单系数完整 ALA')
        legend(ax,'Location','southwest','Box','off','FontSize',10.5)
    end
end
txt([.044 .044 .94 .076],'正值表示无搜索方案占优。按每次比较 3 ns 估算，未计额外切换延时。目标按 12 组均值判断，保留校正小数位。',11,slate,'normal')
print(h,fullfile(out,'tradeoff.png'),'-dpng','-r150');close(h)
    function txt(pos,str,sz,c,w)
        annotation(h,'textbox',pos,'String',str,'FontName',font,'FontSize',sz,'Color',c,'FontWeight',w,...
          'LineStyle','none','Interpreter','none','VerticalAlignment','middle','Margin',0);
    end
    function curve(x,y,c,style,tag)
        plot(ax,x,y,style,'Color',c,'DisplayName',tag,'LineWidth',1.8,'MarkerSize',4.6,'MarkerFaceColor','w')
    end
end
