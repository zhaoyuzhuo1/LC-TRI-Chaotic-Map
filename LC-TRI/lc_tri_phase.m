clc; clear; close all;

%% ============================================================
%% 全局排版
%% ============================================================
set(groot,'defaultTextInterpreter','latex');
set(groot,'defaultLegendInterpreter','latex');
set(groot,'defaultAxesTickLabelInterpreter','latex');

%% ============================================================
%% 参数设置
%% ============================================================
n         = 5000;          % 绘制的点数
transient = 500;           % 去除瞬态迭代次数

% 使用较小的参数以便在相图中清晰观察映射的几何折叠结构
alpha_val = 201;
omega_val = 200.5;
beta_val  = 0.1;       % 采用非整数以避免实数域零点退化

%% ============================================================
%% 数据生成
%% ============================================================
x_trilc = zeros(1, n);
x_lctri = zeros(1, n);

% TRI_LC 序列生成
xf = 0.35;
for w = 1:transient; xf = TRI_LC_real(xf, alpha_val, beta_val, omega_val); end
for i = 1:n
    x_trilc(i) = xf;
    xf = TRI_LC_real(xf, alpha_val, beta_val, omega_val);
end

% LC_TRI 序列生成
xf = 0.35;
for w = 1:transient; xf = LC_TRI_real(xf, alpha_val, beta_val, omega_val); end
for i = 1:n
    x_lctri(i) = xf;
    xf = LC_TRI_real(xf, alpha_val, beta_val, omega_val);
end

%% ============================================================
%% 绘图
%% ============================================================
out_dir = 'fig';
if ~exist(out_dir,'dir'); mkdir(out_dir); end

data_all = {x_trilc, x_lctri};

% 【修改部分】：将数值转换为字符串，并把小数点 '.' 替换为字母 'p'
str_omega = strrep(num2str(omega_val), '.', 'p');
str_alpha = strrep(num2str(alpha_val), '.', 'p');

% 动态生成文件名，此时 1.5 会变成 1p5，完美避开 MATLAB 的后缀名解析Bug
fname1 = sprintf('Phase_TRILC_omega%s_alpha%s', str_omega, str_alpha);
fname2 = sprintf('Phase_LCTRI_omega%s_alpha%s', str_omega, str_alpha);
fnames = {fname1, fname2};

%titles  = {'TRI\_LC', 'LC\_TRI'};
c_blue   = [0.00, 0.45, 0.74];
c_red    = [0.85, 0.33, 0.10];
colors   = {c_blue, c_red};

for fig_num = 1:2
    fh = figure(fig_num);
    set(fh,'Color','w','WindowStyle','normal');
    set(fh,'Position',get(groot,'DefaultFigurePosition'));
    
    fh.Units = 'inches';
    pos = fh.Position;
    fh.Position(3:4) = [1.2 1.2*pos(4) / pos(3) ]; % Set new width and height 
    set(fh, 'PaperPositionMode', 'auto');

    ax = axes('Units','normalized');
    hold(ax,'on'); box(ax,'on');

    % 绘制相图：x_n 作为横坐标，x_{n+1} 作为纵坐标
    plot(ax, data_all{fig_num}(1:end-1), data_all{fig_num}(2:end), ...
        '.', 'Color', colors{fig_num}, 'MarkerSize', 1.5);

    set(ax, 'XTick',0:0.2:1, 'YTick',0:0.2:1, ...
        'XLim',[0,1], 'YLim',[0,1]);
    grid('on');
    ax.FontName  = 'Times New Roman';
    ax.GridLineStyle = '--';
    ax.GridAlpha     = 0.1;
    ax.FontSize  = 4;
    ax.TickDir   = 'out';
    ax.LineWidth = 0.5;
    ax.Box       = 'off';

    xlabel(ax, '$x_n$', 'Interpreter','latex','FontSize',5,'FontName','Times New Roman');
    ylabel(ax, '$x_{n+1}$', 'Interpreter','latex','FontSize',5,'FontName','Times New Roman');

        % 在图像左上角标注 beta 参数
    % beta_text = sprintf('$\\beta=%.1f$', beta_val);
    % text(ax, 0.03, 0.95, beta_text, ...
    %     'Units','normalized', ...
    %     'Interpreter','latex', ...
    %     'FontSize',5, ...
    %     'FontName','Times New Roman', ...
    %     'HorizontalAlignment','left', ...
    %     'VerticalAlignment','top');

    %% ================= PDF 白边控制：四周保留 1 mm =================
    margin_mm = 0.5;
    margin_in = margin_mm / 25.4;

    fig_w = fh.Position(3);
    fig_h = fh.Position(4);

    set(fh, 'PaperUnits', 'inches');
    set(fh, 'PaperSize', [fig_w + 2*margin_in, fig_h + 2*margin_in]);
    set(fh, 'PaperPosition', [margin_in, margin_in, fig_w, fig_h]);
    set(fh, 'PaperPositionMode', 'manual');

    print(fh, fullfile(out_dir, fnames{fig_num}), '-dpng', '-r300');
    print(fh, fullfile(out_dir, fnames{fig_num}), '-dpdf');
    print(fh, fullfile(out_dir, fnames{fig_num}), '-dsvg'); 
    
    savefig(fh, fullfile(out_dir, [fnames{fig_num} '.fig']));
end
fprintf('相图绘制完成并已保存至 %s\\ 目录。\n', out_dir);

%% ============================================================
%% 函数定义
%% ============================================================
function y = TRI_Tent(x, omega)
    temp      = omega * x + 0.5;
    floor_val = floor(temp);
    y = abs((-1)^floor_val * (2*omega*x - 2*floor_val));
end

function y = TRI_LC_real(x, alpha, beta, omega)
    t = TRI_Tent(x, omega);
    y = mod(alpha * t + beta, 1);
end

function y = LC_TRI_real(x, alpha, beta, omega)
    t = mod(alpha * x + beta, 1);
    y = TRI_Tent(t, omega);
end