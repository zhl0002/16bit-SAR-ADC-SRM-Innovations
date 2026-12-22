function plot_budget
% Replot the CSV without rerunning the Monte Carlo.
out=fileparts(mfilename('fullpath'));
T=readtable(fullfile(out,'equal_budget.csv')); N=T.N;
font='Microsoft YaHei'; if any(strcmp(listfonts,'微软雅黑')),font='微软雅黑'; end
dark=[.09 .18 .29]; slate=[.33 .4 .5]; blue=[.12 .32 .76]; teal=[0 .46 .39];
f=figure('Visible','off','Position',[30 30 1130 490],'Color','w',...
    'PaperPositionMode','auto','InvertHardcopy','off','Renderer','painters');
for j=1:2
    ax=axes(f,'Position',[.075+.495*(j-1) .18 .392 .66]);
    hold(ax,'on');grid(ax,'on')
    set(ax,'FontName',font,'FontSize',10.5,'XColor',slate,'YColor',slate,'GridAlpha',.15)
    xlim(ax,[4 20]);xticks(ax,4:2:20)
    xlabel(ax,'额外比较次数 N')
    if j==1
        title(ax,'同等比较次数下的 SNDR','FontSize',14,'Color',dark)
        ylabel(ax,'SNDR (dB)');ylim(ax,[93 97.7]);yticks(ax,93:97)
        curve(T.ALA_dB,teal,'-s','完整 ALA')
        curve(T.LMMSE_dB,blue,'-o','固定门限 LMMSE')
        curve(T.Eq10_dB,slate,'--d','直接用式（10）')
        loc='southeast';
    else
        title(ax,'LMMSE 相对两组基准的收益','FontSize',14,'Color',dark)
        ylabel(ax,'SNDR 差值 (dB)');ylim(ax,[-.8 1.65]);yticks(ax,-.5:.5:1.5)
        yline(ax,0,'-','Color',slate,'HandleVisibility','off')
        curve(T.VsALA_dB,teal,'-s','相对完整 ALA')
        curve(T.VsEq10_dB,slate,'--d','相对原式（10）')
        text(ax,5.9,-.19,'6','FontName',font,'FontSize',10,'Color',teal,'HorizontalAlignment','right')
        text(ax,7,-.39,'7','FontName',font,'FontSize',10,'Color',teal,'HorizontalAlignment','center')
        loc='north';
    end
    legend(ax,'Location',loc,'FontName',font,'FontSize',10,'Box','off')
end
print(f,fullfile(out,'equal_budget.png'),'-dpng','-r135'); close(f)
    function curve(y,col,style,tag)
        plot(ax,N,y,style,'Color',col,'DisplayName',tag,'LineWidth',1.7,'MarkerSize',4.5,'MarkerFaceColor','w')
    end
end
