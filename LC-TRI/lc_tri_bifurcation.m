clc; clear; close all;

%% ============================================================
%% 全局排版
%% ============================================================
set(groot,'defaultTextInterpreter','latex');
set(groot,'defaultLegendInterpreter','latex');
set(groot,'defaultAxesTickLabelInterpreter','latex');

%% ============================================================
%% 公共参数与颜色定义
%% ============================================================
transient = 50;
bif_pts   = 30;    

alpha_fix = 201;
omega_fix = 200.5;
beta_val  = 0.1; 

% 设定参数范围为 0-100
param_range = linspace(0, 100, 300); 
N           = length(param_range);

% 预定义所需颜色（统一红蓝配色）
c_red  = [0.20, 0.90, 0.20];  % 用于 LE
c_blue = [1.00, 0.00, 1.00];  % 用于 分岔图 x
axis_line_color = [0.3, 0.3, 0.3]; % 边框深灰色

%% ============================================================
%% 预分配
%% ============================================================
LE_w = zeros(1, N);
LE_a = zeros(1, N);

BIF_trilc_w = zeros(bif_pts, N);
BIF_lctri_w = zeros(bif_pts, N);
BIF_trilc_a = zeros(bif_pts, N);
BIF_lctri_a = zeros(bif_pts, N);

fprintf('开始计算，共 %d 个参数点...\n', N);

%% ============================================================
%% 主循环
%% ============================================================
for pi_idx = 1:N
    pv = param_range(pi_idx);

    %% ---- 随 ω 变化 (α 固定) ----
    ow = pv; av = alpha_fix;
    LE_w(pi_idx) = log(2 * av * ow); 
    
    xf1 = 0.35; xf2 = 0.35;
    for w = 1:transient
        xf1 = TRI_LC_real(xf1, av, beta_val, ow);
        xf2 = LC_TRI_real(xf2, av, beta_val, ow);
    end
    for i = 1:bif_pts
        xf1 = TRI_LC_real(xf1, av, beta_val, ow);
        xf2 = LC_TRI_real(xf2, av, beta_val, ow);
        BIF_trilc_w(i, pi_idx) = xf1;
        BIF_lctri_w(i, pi_idx) = xf2;
    end

    %% ---- 随 α 变化 (ω 固定) ----
    av = pv; ow = omega_fix;
    LE_a(pi_idx) = log(2 * av * ow);
    
    xf1 = 0.35; xf2 = 0.35;
    for w = 1:transient
        xf1 = TRI_LC_real(xf1, av, beta_val, ow);
        xf2 = LC_TRI_real(xf2, av, beta_val, ow);
    end
    for i = 1:bif_pts
        xf1 = TRI_LC_real(xf1, av, beta_val, ow);
        xf2 = LC_TRI_real(xf2, av, beta_val, ow);
        BIF_trilc_a(i, pi_idx) = xf1;
        BIF_lctri_a(i, pi_idx) = xf2;
    end

    if mod(pi_idx, 50) == 0; fprintf('  进度: %d / %d\n', pi_idx, N); end
end

fprintf('计算完成，开始绘图...\n');

%% ============================================================
%% 绘图
%% ============================================================
out_dir = 'fig';
if ~exist(out_dir,'dir'); mkdir(out_dir); end

% 颜色定义 (珊瑚橙 + 翡翠绿 + 深灰青)
% LC_TRI 配色：电光蓝 + 烈焰橙（冷暖互补）
c_lctri_bif  = [0.05, 0.45, 0.90];   % 电光蓝：分岔图
c_lctri_le   = [0.95, 0.38, 0.05];   % 烈焰橙：LE曲线

% TRI_LC 配色：玫瑰红 + 翡翠绿（对比互补）
c_trilc_bif  = [0.88, 0.08, 0.45];   % 玫瑰红：分岔图
c_trilc_le   = [0.00, 0.72, 0.42];   % 翡翠绿：LE曲线
axis_line_color = [0.3, 0.3, 0.3]; 

param_mat = repmat(param_range, bif_pts, 1);

for fig_num = 1:4
    % --- 1. 变量分配逻辑 ---
    switch fig_num
        case 1  % LC_TRI vs alpha
            x_data   = param_range; % 补充定义 x_data
            le_data  = LE_a; bif_data = BIF_lctri_a;
            x_label  = '$\alpha$'; fname = 'Fig1_LCTRI_vs_alpha';
            fixed_str = sprintf('$\\omega = %.1f$', omega_fix);
            c_bif = c_lctri_bif; c_le = c_lctri_le;   % 使用新配色
        case 2  % LC_TRI vs omega
            x_data   = param_range;
            le_data  = LE_w; bif_data = BIF_lctri_w;
            x_label  = '$\omega$'; fname = 'Fig2_LCTRI_vs_omega';
            fixed_str = sprintf('$\\alpha = %.1f$', alpha_fix);
            c_bif = c_lctri_bif; c_le = c_lctri_le;
        case 3  % TRI_LC vs alpha
            x_data   = param_range;
            le_data  = LE_a; bif_data = BIF_trilc_a;
            x_label  = '$\alpha$'; fname = 'Fig3_TRILC_vs_alpha';
            fixed_str = sprintf('$\\omega = %.1f$', omega_fix);
            c_bif = c_trilc_bif; c_le = c_trilc_le;   % 使用新配色
        case 4  % TRI_LC vs omega
            x_data   = param_range;
            le_data  = LE_w; bif_data = BIF_trilc_w;
            x_label  = '$\omega$'; fname = 'Fig4_TRILC_vs_omega';
            fixed_str = sprintf('$\\alpha = %.1f$', alpha_fix);
            c_bif = c_trilc_bif; c_le = c_trilc_le;
    end
    
    fh = figure(fig_num);
    set(fh, 'Color', 'w', 'Units', 'inches');
    pos = fh.Position; 
    fh.Position(3:4) = [2.5, 2.5*pos(4) / pos(3)]; 
    ax = axes(fh);
    hold(ax, 'on');
    
    ax.XColor = axis_line_color;
    
    %% --- 2. 右侧 Y 轴设置 (分岔图 x) ---
    yyaxis(ax, 'right');
    ax.YColor = c_bif; 
    ylim(ax, [-0.5, 2.5]); 

    h_zero = line(ax, [0, 100], [0, 0], 'Color', axis_line_color, ...
    'LineStyle', '--', 'LineWidth', 0.5);
    
    % 绘制分岔图散点
    plot(param_mat(:), bif_data(:), '.', 'MarkerSize', 1.5, 'Color', c_bif);
    
    % 图例虚设点
    h_bif_leg = plot(ax, NaN, NaN, 'LineStyle', 'none', 'Marker', '.', 'Color', c_bif, 'MarkerSize', 10);
    
    ylabel(ax, '$x$', 'Interpreter','latex', 'FontSize', 8);
    % 
    text(ax, 98, -0.05, fixed_str, 'Interpreter', 'latex', ...
        'FontSize', 8, 'Color', 'k', ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
        
    %% --- 3. 左侧 Y 轴设置 (LE 曲线) ---
    yyaxis(ax, 'left');
    ax.YColor = c_le; % 修正：由 c_coral 改为 c_le
    
    h_le = plot(ax, x_data, le_data, '-', 'Color', c_le, 'LineWidth', 1);
    ylabel(ax, 'LE', 'Interpreter','latex', 'FontSize', 8);
    
    if max(le_data) > min(le_data)
        ylim(ax, [min(le_data)-0.2, max(le_data)+0.2]);
    end
    
    %% --- 4. 坐标轴公共美化 ---
    xlabel(ax, x_label, 'Interpreter','latex', 'FontSize', 8);
    set(ax, 'XTick', 0:25:100, 'XLim', [0, 100]);
    ax.FontName = 'Times New Roman';
    ax.FontSize = 8;
    ax.TickDir  = 'in'; 
    ax.LineWidth = 0.75;
    ax.Box      = 'on'; 
    grid(ax, 'off');
    
    %% --- 5. 图例样式 ---
    lg = legend(ax, [h_bif_leg, h_le], {'$x$', 'LE'}, ...
        'Position', [0.65, 0.65, 0.15, 0.1], ... 
        'Interpreter', 'latex', ...
        'FontSize', 8, ...
        'Box', 'off');
    lg.ItemTokenSize = [12, 8]; 

        %% ================= PDF 白边控制：四周保留 1 mm =================
    margin_mm = 0.5;
    margin_in = margin_mm / 25.4;

    fig_w = fh.Position(3);
    fig_h = fh.Position(4);

    set(fh, 'PaperUnits', 'inches');
    set(fh, 'PaperSize', [fig_w + 2*margin_in, fig_h + 2*margin_in]);
    set(fh, 'PaperPosition', [margin_in, margin_in, fig_w, fig_h]);
    set(fh, 'PaperPositionMode', 'manual');

    
    % 使用循环变量 fig_num 作为索引，而不是 f
    current_title = fname; % 直接使用 switch 里定义的 fname 即可，更保险
 
    exportgraphics(fh, fullfile(out_dir, [current_title, '.png']), ...
        'Resolution', 300, 'BackgroundColor', 'white');  
    exportgraphics(fh, fullfile(out_dir, [current_title, '.pdf']), ...
        'ContentType', 'vector', 'BackgroundColor', 'white'); % 分岔图建议 vector 或 auto
    print(fh, fullfile(out_dir, [current_title, '.svg']), '-dsvg');
    savefig(fh, fullfile(out_dir, [current_title, '.fig']));
    fprintf('图 %d 已保存: %s\n', fig_num, current_title);
end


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