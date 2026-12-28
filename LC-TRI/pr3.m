clc; clear; close all;
%% ---------------- 0. 全局排版（论文友好） ----------------
set(groot,'defaultTextInterpreter','latex');
set(groot,'defaultLegendInterpreter','latex');
set(groot,'defaultAxesTickLabelInterpreter','latex');
% 确保保存图片的文件夹存在
if ~exist('fig', 'dir')
    mkdir('fig');
end
%% ---------------- 1. 参数设置 ----------------
L_range = 1:16;              % 精度范围
alpha = 201;                 % f(x) 参数
beta  = 3;
omega = 200.5;               % g(x) 参数
% 初始化存储数组
mean_cycle_fg = zeros(size(L_range)); ROE_mean_fg = zeros(size(L_range)); num_cycles_fg = zeros(size(L_range));
mean_cycle_g  = zeros(size(L_range)); ROE_mean_g  = zeros(size(L_range)); num_cycles_g  = zeros(size(L_range));
mean_cycle_f  = zeros(size(L_range)); ROE_mean_f  = zeros(size(L_range)); num_cycles_f  = zeros(size(L_range));
fprintf('开始进行多精度分析...\n');
%% ---------------- 2. 主循环：随精度 L 变化 ----------------
for i = 1:length(L_range)
    L = L_range(i);
    m = 2^L; 
    fprintf('正在处理精度 L = %d (m = %d)...\n', L, m);
    
    % 定义映射
    f_map_func = @(x) mod(alpha * double(x) + beta, m);
    g_map_func = @(x) floor( m * abs( ...
                    (-1).^floor(omega * double(x)/m + 0.5) .* ...
                    2 .* (omega * double(x)/m - floor(omega * double(x)/m + 0.5)) ...
                ) );
    fg_map_func = @(x) f_map_func(g_map_func(x));
    
    % --- 分析 fg_map ---
    [mc, rm, ~, nc] = analyze_map_performance(fg_map_func, m);
    mean_cycle_fg(i) = mc; ROE_mean_fg(i) = rm; num_cycles_fg(i) = nc;
    
    % --- 分析 g_map ---
    [mc, rm, ~, nc] = analyze_map_performance(g_map_func, m);
    mean_cycle_g(i) = mc; ROE_mean_g(i) = rm; num_cycles_g(i) = nc;
    
    % --- 分析 f_map ---
    [mc, rm, ~, nc] = analyze_map_performance(f_map_func, m);
    mean_cycle_f(i) = mc; ROE_mean_f(i) = rm; num_cycles_f(i) = nc;
end
%% ---------------- 3. 绘图与美化导出 ----------------
% 论文友好配色
c_f  = [0.850, 0.325, 0.098]; % Orange
c_g  = [0.000, 0.447, 0.741]; % Blue
c_fg = [0.466, 0.674, 0.188]; % Green
% ---------- 图 1: 平均周期长度对比 ----------
fig1 = figure('Color', 'w', 'Name', 'Average Cycle Length Comparison');
set(fig1, 'Position', get(groot, 'DefaultFigurePosition')); 
scale1 = 1e6;
plot(L_range, mean_cycle_f  / scale1, '-^', 'Color', c_f,  'LineWidth', 1.5, 'MarkerSize', 4, 'DisplayName', 'LC'); hold on;
plot(L_range, mean_cycle_g  / scale1, '-o', 'Color', c_g,  'LineWidth', 1.5, 'MarkerSize', 5, 'DisplayName', 'TRI');
plot(L_range, mean_cycle_fg / scale1, '-s', 'Color', c_fg, 'LineWidth', 1.5, 'MarkerSize', 5, 'DisplayName', 'LC$\circ$TRI');
xlabel('$m$', 'FontSize', 8); 
ylabel('Average Cycle Length ($\times 10^6$)', 'FontSize', 8);
lgd1 = legend('Orientation', 'vertical', 'Location', 'northwest', 'Box', 'off');
format_and_export(fig1, 'Average_Cycle_Length', lgd1, '', 'auto');
% ---------- 图 2: ROE_mean 对比图 ----------
fig2 = figure('Color', 'w', 'Name', 'Mean ROE Comparison');
set(fig2, 'Position', get(groot, 'DefaultFigurePosition'));
plot(L_range, ROE_mean_f,  '-^', 'Color', c_f,  'LineWidth', 1.5, 'MarkerSize', 4, 'DisplayName', 'LC'); hold on;
plot(L_range, ROE_mean_g,  '-o', 'Color', c_g,  'LineWidth', 1.5, 'MarkerSize', 5, 'DisplayName', 'TRI');
plot(L_range, ROE_mean_fg, '-s', 'Color', c_fg, 'LineWidth', 1.5, 'MarkerSize', 5, 'DisplayName', 'LC$\circ$TRI');
xlabel('$m$', 'FontSize', 8);
ylabel('RoE$_{\rm mean}$ (\%)', 'FontSize', 8);
lgd2 = legend('Orientation', 'horizontal', 'Location', 'north', 'Box', 'off');
format_and_export(fig2, 'Mean_ROE_Comparison', lgd2, '', 'center_top_inside', 118);
% ---------- 图 3: 周期环数量对比 ----------
fig3 = figure('Color', 'w', 'Name', 'Number of Cycles Comparison');
set(fig3, 'Position', get(groot, 'DefaultFigurePosition'));
plot(L_range, num_cycles_f,  '-^', 'Color', c_f,  'LineWidth', 1.5, 'MarkerSize', 4, 'DisplayName', 'LC'); hold on;
plot(L_range, num_cycles_g,  '-o', 'Color', c_g,  'LineWidth', 1.5, 'MarkerSize', 5, 'DisplayName', 'TRI');
plot(L_range, num_cycles_fg, '-s', 'Color', c_fg, 'LineWidth', 1.5, 'MarkerSize', 5, 'DisplayName', 'LC$\circ$TRI');
xlabel('$m$', 'FontSize', 8);
ylabel('Number of Cycles', 'FontSize', 8);
lgd3 = legend('Orientation', 'vertical', 'Location', 'northwest', 'Box', 'off');
format_and_export(fig3, 'Number_of_Cycles', lgd3, '', 'auto');
fprintf('✅ 所有分析图表已生成，并已导出至 fig 文件夹下。\n');
%% ---------------- 辅助函数区 ----------------
% 1. 核心算法分析函数
function [mean_cyc, roe_m, fixed_c, cyc_c] = analyze_map_performance(map_obj, m)
    visited_all = false(1, m);
    transient_all = zeros(1, m);
    cycle_all = zeros(1, m);
    cyc_c = 0;
    fixed_c = 0;
    
    for x_start = 0:m-1
        if map_obj(x_start) == x_start
            fixed_c = fixed_c + 1;
        end
        if visited_all(x_start + 1)
            continue;
        end
        
        path = [];
        curr = x_start;
        path_map = containers.Map('KeyType', 'double', 'ValueType', 'double');
        
        step = 0;
        while ~isKey(path_map, curr) && ~visited_all(curr + 1)
            path_map(curr) = step;
            path(end+1) = curr; %#ok<AGROW>
            curr = map_obj(curr);
            step = step + 1;
        end
        
        if isKey(path_map, curr)
            cyc_c = cyc_c + 1;
            first_visit_step = path_map(curr);
            curr_cycle_len = step - first_visit_step;
            
            for j = 1:length(path)
                p_val = path(j);
                visited_all(p_val + 1) = true;
                if j <= first_visit_step
                    transient_all(p_val + 1) = first_visit_step - (j-1);
                else
                    transient_all(p_val + 1) = 0;
                end
                cycle_all(p_val + 1) = curr_cycle_len;
            end
        else
            existing_cycle_len = cycle_all(curr + 1);
            existing_transient_len = transient_all(curr + 1);
            
            for j = 1:length(path)
                p_val = path(j);
                visited_all(p_val + 1) = true;
                transient_all(p_val + 1) = (length(path) - (j-1)) + existing_transient_len;
                cycle_all(p_val + 1) = existing_cycle_len;
            end
        end
    end
    
    mean_cyc = mean(cycle_all);
    roe_m = mean((double(transient_all) + double(cycle_all)) / m * 100);
end
% 2. 统一排版与导出函数 
function format_and_export(fig_handle, filename, lgd, exp_text, legend_mode, custom_ymax)
    if nargin < 3, lgd = []; end
    if nargin < 4, exp_text = ''; end
    if nargin < 5, legend_mode = ''; end
    if nargin < 6, custom_ymax = []; end
    
    % === 调整图片尺寸 ===
    set(fig_handle, 'WindowStyle', 'normal');
    set(fig_handle, 'Units', 'inches');
    pos = fig_handle.Position;
    fig_handle.Position(3:4) = [2.8, 2.8 * pos(4) / pos(3)]; 
    set(fig_handle, 'PaperPositionMode', 'auto');
    
    axobj = gca;
    
    % === 设置坐标轴字体、网格样式 ===
    grid(axobj, 'on');
    axobj.GridLineStyle = '--';
    axobj.GridAlpha     = 0.15;
    axobj.LineWidth     = 0.75;
    
    % [修改点 1] 开启外边框，显示上侧和右侧实线
    axobj.Box           = 'on';        
    
    axobj.TickDir       = 'out';        
    axobj.FontName      = 'Times New Roman';
    axobj.FontSize      = 8;            
    
    % 禁止自动科学计数法
    try
        axobj.YAxis.Exponent = 0;
        axobj.XAxis.Exponent = 0;
    catch
    end
    
    % === 边界留白控制 ===
    axis(axobj, 'tight'); % 先获取极值边界
    xlims = xlim(axobj);
    ylims = ylim(axobj);
    
    xrange = xlims(2) - xlims(1);
    yrange = ylims(2) - ylims(1);
    if xrange == 0, xrange = 1; end
    if yrange == 0, yrange = 1; end
    
    % X 轴：左侧留白约 3%，右侧增加极小留白(2%)，防止最右侧 Marker 被切
    xlim(axobj, [xlims(1) - 0.03 * xrange, xlims(2) + 0.02 * xrange]);
    
    % Y 轴：底部留白约 5%
    if ~isempty(custom_ymax)
        ylim(axobj, [ylims(1) - 0.05 * yrange, custom_ymax]);
    else
        % 顶部增加极小留白(4%)，防止最上方 Marker 被切
        ylim(axobj, [ylims(1) - 0.05 * yrange, ylims(2) + 0.04 * yrange]);
    end
    
    % === 剔除 110 刻度线 ===
    curr_yticks = axobj.YTick;
    axobj.YTick = curr_yticks(curr_yticks ~= 110);
    
    if ~isempty(exp_text)
        text(axobj, 0.03, 0.985, exp_text, ...
            'Units', 'normalized', 'Interpreter', 'latex', ...
            'FontName', 'Times New Roman', 'FontSize', 8, ...
            'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
    end
    
    drawnow;
    
    % === 紧凑排版：先固定坐标轴位置 ===
    set(axobj, 'Units', 'normalized');
    ti = axobj.TightInset;
    padding = 0.01; 
    axobj.Position = [ti(1) + padding, ti(2) + padding, ...
                      1 - ti(1) - ti(3) - 2*padding, 1 - ti(2) - ti(4) - 2*padding];
    
    drawnow; % 确保坐标轴完全归位
    
    % === [修改点 2] 在确定好坐标轴位置后，最后排版 Legend 确保绝对居中 ===
    if ~isempty(lgd)
        set(lgd, 'Units', 'normalized', 'FontName', 'Times New Roman', 'FontSize', 8);
        drawnow;
        
        switch legend_mode
            case 'center_top_inside'
                % 图2：增加线条长度
                try lgd.ItemTokenSize = [24, 10]; catch; end 
                % 根据当前坐标轴的精确宽度来居中
                ax_pos = axobj.Position;
                lgd.Position(1) = ax_pos(1) + (ax_pos(3) - lgd.Position(3)) / 2;  
                lgd.Position(2) = ax_pos(2) + ax_pos(4) - lgd.Position(4) - 0.015; % 靠顶稍微下移避免贴边
            otherwise
                % 其他图：恢复正常线条长度，位置保持西北角
                try lgd.ItemTokenSize = [24, 10]; catch; end 
        end
    end
    
    drawnow;
    
    % 导出
    exportgraphics(fig_handle, fullfile('fig', [filename '.png']), 'Resolution', 300, 'BackgroundColor', 'white');
    exportgraphics(fig_handle, fullfile('fig', [filename '.pdf']), 'ContentType', 'vector');
    print(fig_handle, '-dsvg', fullfile('fig', [filename '.svg']));
    savefig(fig_handle, fullfile('fig', [filename '.fig']));
end