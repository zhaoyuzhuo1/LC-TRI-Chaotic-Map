clear;clc
% ========== 全局排版（论文友好） ==========
set(groot,'defaultTextInterpreter','latex');
set(groot,'defaultLegendInterpreter','latex');
set(groot,'defaultAxesTickLabelInterpreter','latex');

L1(1)=0;
a=3;b=2/2^64;
filename='LC_LE_1';
n=10000;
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
for m=1:1001
    Q=eye(3);  %单位矩阵
    a=0.01*(m-1); xx(m)=a;
    x(1)=0.3;
    for i=1:n+500
        x(i+1)=mod(a*x(i)+b,1);
        R=a;
        
        L1(i+1)=log(abs(R));
    end
   L11(m)=sum(L1(end-n+1:end))/n;
   y1(m)=L11(m);
end
plot(xx,y1,'-r','linewidth',1);

yline(0, '--k','linewidth',0.5);

% 设置使用默认图片大小
set(gcf, 'WindowStyle', 'normal');
set(gcf, 'Position', get(groot, 'DefaultFigurePosition'));

% 设置图片大小
fig = gcf; % Get current figure
fig.Units = 'inches'; % Work in physical units
pos = fig.Position; % Get [left, bottom, width, height]
fig.Position(3:4) = [2.5, 2.5*pos(4) / pos(3) ]; % Set new width and height

set(gca,'FontName','Times New Roman','LineWidth',0.5);

% 在左上角添加标注
text(0.23, 0.9, '$x$', 'Units', 'normalized', ...
    'VerticalAlignment', 'top','FontName','Times New Roman', 'FontSize', 10, 'Color', 'k');
text(0.23, 0.75, 'LE', 'Units', 'normalized', ...
    'VerticalAlignment', 'top','FontName','Times New Roman', 'FontSize', 10, 'Color', 'k');
line([0.5, 2], [2, 2], 'Color', blue, 'LineWidth', 1);
line([0.5, 2], [1.6, 1.6], 'Color', 'r', 'LineWidth', 1);

% 右下角添加注释
text(0.7, 0.15, '$\beta=0.2$', 'Units', 'normalized', ...
    'VerticalAlignment', 'top','FontName','Times New Roman', 'FontSize', 10, 'Color', colors(2,:));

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

set(gca,'XLim',[0 10]);
set(gca,'YLim',[-0.5 2.5]);
% set(gca, 'XTick', [0 0.2 0.4 0.6 0.8 1]);
% set(gca, 'YTick', [0 0.2 0.4 0.6 0.8 1]);
 
 %% 导出，设置分辨率
exportgraphics(gcf, "fig\"+filename+".png", 'Resolution', 300,'BackgroundColor','none'); % 300 DPI
exportgraphics(gcf, "fig\"+filename+".pdf", 'ContentType', 'vector');
print(gcf, '-dsvg', "fig\"+filename+".svg");

% % 保存为.fig文件,备份
savefig("fig\"+filename+".fig");  % 或使用 saveas(gcf, 'backup_plot.fig')
