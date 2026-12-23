function plot_fig4
out=fileparts(mfilename('fullpath'));B=readtable(fullfile(out,'summary.csv'));
font='Microsoft YaHei';if any(strcmp(listfonts,'微软雅黑')),font='微软雅黑';end
ink=[.09 .18 .29];slate=[.31 .4 .5];blue=[.14 .31 .76];teal=[0 .46 .41];rust=[.74 .325 .07];
for f=1:2
 T=B(B.Tone==f,:);N=T.N;assert(isequal(N,(4:23)'))
 h=figure('Visible','off','Position',[30 30 1240 640],'Color','w','Renderer','painters',...
     'PaperPositionMode','auto','InvertHardcopy','off');
 txt([.043 .894 .94 .09],'完整 ALA 加入修正系数后，提前终止的样本如何变化？',21,ink,'bold')
 if f==1
    label='2.136 kHz    /    −1.45 dBFS';file='SNDR.png';l1=[88 93];
 else
    label='1.0025 MHz    /    −1.48 dBFS';file='SNDR_HF.png';l1=[86 88.8];
 end
 txt([.044 .825 .95 .07],['Huang    /    16 bit    /    5 MS/s    /    0.9 LSB RMS    /    ' label '    /    12 组 × 262 144 点'],12,slate,'normal')
 for j=1:2
    ax=axes(h,'Position',[.079+.484*(j-1) .227 .395 .515]);hold(ax,'on');grid(ax,'on')
    set(ax,'FontName',font,'FontSize',11,'XColor',slate,'YColor',slate,'GridAlpha',.15,'TickDir','out')
    xlim(ax,[4 23]);xticks(ax,[4:2:22 23]);xlabel(ax,'额外比较总次数 N（含搜索）')
    if j==1
        ylim(ax,l1);ylabel(ax,'SNDR (dB)')
        title(ax,'全部样本的整机 SNDR','FontSize',14,'Color',ink)
        curve(T.ALA,teal,'-s','原版完整 ALA')
        curve(T.BetaALA,blue,'-o','完整 ALA，单系数')
        curve(T.ByEndpoint,rust,'--^','完整 ALA，分组系数')
        curve(T.Fixed,slate,'--d','无搜索，单系数')
        legend(ax,'Location','southeast','Box','off','FontSize',10)
    else
        ylabel(ax,'残差估计 RMSE (LSB)');ylim(ax,[.56 1.16])
        title(ax,'提前终止且越界的样本误差（越低越好）','FontSize',14,'Color',ink)
        curve(sqrt(T.JointErrALA./T.EarlyOut),teal,'-s','原版完整 ALA')
        curve(T.JointRMSEBeta,blue,'-o','完整 ALA，单系数')
        curve(T.JointRMSEEndpoint,rust,'--^','完整 ALA，分组系数')
        legend(ax,'Location','northeast','Box','off','FontSize',10)
    end
 end
 txt([.044 .048 .945 .082],sprintf('提前终止指首次翻转早于仅关闭搜索噪声的对照。越界指搜索后残差绝对值超过 1 LSB。两者同时发生的样本占 %.2f%%。',100*T.EarlyOut(N==20)),10.8,slate,'normal')
 print(h,fullfile(out,file),'-dpng','-r150');close(h)
end
    function txt(pos,str,sz,c,w)
        annotation(h,'textbox',pos,'String',str,'FontName',font,'FontSize',sz,'Color',c,'FontWeight',w,...
          'LineStyle','none','Interpreter','none','VerticalAlignment','middle','Margin',0);
    end
    function curve(y,c,style,tag)
        plot(ax,N,y,style,'Color',c,'DisplayName',tag,'LineWidth',1.8,'MarkerSize',4.6,'MarkerFaceColor','w')
    end
end
