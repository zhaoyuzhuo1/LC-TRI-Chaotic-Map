clc;clear;
% ========== 全局排版（论文友好） ==========
set(groot,'defaultTextInterpreter','latex');
set(groot,'defaultLegendInterpreter','latex');
set(groot,'defaultAxesTickLabelInterpreter','latex');

% 设置
a=3.2;b=0.2;
filename='LC_attractor_3';
n=50;
tolerance = 1e-10;

green=[0.4, 0.5, 0.2];
red=[1,0.41,0.16];
blue=[0.07 0.62 1];

colors = [0.000, 0.447, 0.741; % Bright blue
 0.850, 0.325, 0.098; % Bright orange
 0.929, 0.694, 0.125; % Yellow
 0.494, 0.184, 0.556; % Purple
 0.466, 0.674, 0.188; % Green
 0.301, 0.745, 0.933; % Cyan
 0.635, 0.078, 0.184]; % Red
for m=1:401
    a=0.025*(m-1);
    x(1)=0.2;
    for i=1:10000
        x(i+1)=floor_L(mod(a*x(i)+b,1),32);
        %if isInteger(a)
            %x(i+1)=floor_L(x(i+1),4);
        %end
    end
    Ymax(m,:)=x(end-n:end); 
    H=plot(a*ones(1,length(Ymax(m,:))),Ymax(m,:));
    set(H,'linestyle','none','marker','.','markersize',0.1,'color',blue);
    hold on
    drawnow
end
% % 设置使用默认图片大小
% set(gcf, 'WindowStyle', 'normal');
% set(gcf, 'Position', get(groot, 'DefaultFigurePosition'));
% 
% % 设置图片大小
% fig = gcf; % Get current figure
% fig.Units = 'inches'; % Work in physical units
% pos = fig.Position; % Get [left, bottom, width, height]
% fig.Position(3:4) = [2.5, 2.5*pos(4) / pos(3) ]; % Set new width and height

set(gca,'FontName','Times New Roman','LineWidth',0.5);

axis tight; % 紧贴数据范围
lighting gouraud; % 柔和光照
material metal; % 金属质感
camlight('headlight'); % 添加头部光源

% 设置坐标轴字体和网格
axobj =findobj(gcf, 'Type', 'axes');
% grid('on');
% axobj.GridLineStyle = '--';
% axobj.GridAlpha     = 0.15;
% axobj.LineWidth     = 0.75;
% axobj.Box           = 'off';
% axobj.TickDir       = 'out';
% axobj.FontName      = 'Times New Roman';
% axobj.FontSize      = 10;

% 坐标名称设置
xlabel('$\alpha$', 'FontSize', 10);
ylabel('$x,{\rm{ LE}}$', 'FontSize', 10);

% set(gca,'XLim',[0 5]);
% set(gca,'YLim',[-0.5 1.8]);
% set(gca, 'XTick', [0 0.2 0.4 0.6 0.8 1]);
% set(gca, 'YTick', [0 0.2 0.4 0.6 0.8 1]);

% 图片变紧凑
% ti = axobj.TightInset; % [left bottom right top] space for labels/ticks
%  axobj.Position = [ti(1), ti(2), 1 - ti(1) - ti(3), 1 - ti(2) - ti(4)];
 
 %% 导出为 PNG，设置分辨率
%exportgraphics(gcf, "fig\"+filename+".png", 'Resolution', 300,'BackgroundColor','none'); % 300 DPI

% % 保存为.fig文件,备份
% savefig("fig\"+filename+".fig");  % 或使用 saveas(gcf, 'backup_plot.fig')