clc; clear; close all;

%% ---------------- 0. 全局排版（论文友好） ----------------
% 开启全局 LaTeX 解析（注意：开启后不支持中文字符显示）
set(groot,'defaultTextInterpreter','latex');
set(groot,'defaultLegendInterpreter','latex');
set(groot,'defaultAxesTickLabelInterpreter','latex');

% 确保保存图片的文件夹存在
if ~exist('fig', 'dir')
    mkdir('fig');
end

%% ---------------- 1. 参数设置 ----------------
L_range = 1:14;              % 精度范围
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
% 论文友好配色 (提取自模板)
c_f  = [0.850, 0.325, 0.098]; % Bright orange
c_g  = [0.000, 0.447, 0.741]; % Bright blue
c_fg = [0.466, 0.674, 0.188]; % Green

% --- 图 1: 平均周期长度对比 (竖版图例) ---
fig1 = figure('Color', 'w', 'Name', 'Average Cycle Length Comparison');
plot(L_range, mean_cycle_f, '-^', 'Color', c_f, 'LineWidth', 1.5, 'MarkerSize', 3, 'DisplayName', 'LC'); hold on;
plot(L_range, mean_cycle_g, '-o', 'Color', c_g, 'LineWidth', 1.5, 'MarkerSize', 5, 'DisplayName', 'TRI');
plot(L_range, mean_cycle_fg, '-s', 'Color', c_fg, 'LineWidth', 1.5, 'MarkerSize', 5, 'DisplayName', 'Cascade');
xlabel('$L$'); ylabel('Average Cycle Length'); 
legend('Orientation', 'vertical', 'Location', 'northwest', 'Box', 'off'); 
format_and_export(fig1, 'Average_Cycle_Length');

% --- 图 2: ROE_mean 对比图 (横版图例) ---
fig2 = figure('Color', 'w', 'Name', 'Mean ROE Comparison');
plot(L_range, ROE_mean_f, '-^', 'Color', c_f, 'LineWidth', 1.5, 'MarkerSize', 3, 'DisplayName', 'LC'); hold on;
plot(L_range, ROE_mean_g, '-o', 'Color', c_g, 'LineWidth', 1.5, 'MarkerSize', 5, 'DisplayName', 'TRI');
plot(L_range, ROE_mean_fg, '-s', 'Color', c_fg, 'LineWidth', 1.5, 'MarkerSize', 5, 'DisplayName', 'Cascade');
xlabel('$L$'); ylabel('RoE$_{\rm{mean}}$ (\%)'); 
legend('Orientation', 'horizontal', 'Location', 'northwest', 'Box', 'off'); 
format_and_export(fig2, 'Mean_ROE_Comparison');

% --- 图 3: 周期环数量对比 (竖版图例) ---
fig3 = figure('Color', 'w', 'Name', 'Number of Cycles Comparison');
plot(L_range, num_cycles_f, '-^', 'Color', c_f, 'LineWidth', 1.5, 'MarkerSize', 3, 'DisplayName', 'LC'); hold on;
plot(L_range, num_cycles_g, '-o', 'Color', c_g, 'LineWidth', 1.5, 'MarkerSize', 5, 'DisplayName', 'TRI');
plot(L_range, num_cycles_fg, '-s', 'Color', c_fg, 'LineWidth', 1.5, 'MarkerSize', 5, 'DisplayName', 'Cascade');
xlabel('$L$'); ylabel('Number of Cycles'); 
legend('Orientation', 'vertical', 'Location', 'northwest', 'Box', 'off'); 
format_and_export(fig3, 'Number_of_Cycles');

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
        if visited_all(x_start + 1), continue; end
        
        path = [];
        curr = x_start;
        path_map = containers.Map('KeyType', 'double', 'ValueType', 'double');
        
        step = 0;
        while ~isKey(path_map, curr) && ~visited_all(curr + 1)
            path_map(curr) = step;
            path(end+1) = curr;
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
function format_and_export(fig_handle, filename)
    axobj = gca;
    set(axobj, 'FontName', 'Times New Roman', 'FontSize', 10, 'LineWidth', 0.75);
    
    % --- 核心修改：保留边框，移除刻度线 ---
    grid off;
    axobj.Box = 'on';           % 开启封闭边框（上下左右四条线）
    axobj.TickLength = [0, 0];  % 将刻度线长度设为0（彻底隐藏刻度刺）
    % ------------------------------------
    
    axis tight; 
    
    % 动态调整 Y 轴界限（保持你原本的留白逻辑）
    ylims = ylim;
    yrange = ylims(2) - ylims(1);
    ylim([ylims(1) - 0.05 * yrange, ylims(2) + 0.25 * yrange]);
    axis tight; 
       % 动态调整 Y 轴界限：顶部留出 25% 的空间给图例，底部留出 5%
    ylims = ylim;
    yrange = ylims(2) - ylims(1);
    ylim([ylims(1) - 0.05 * yrange, ylims(2) + 0.25 * yrange]);
    
    % 动态调整 X 轴界限
    xlims = xlim;
    xlim([xlims(1), xlims(2)]); 
    
    % 保持左侧和底部的轴线颜色为黑色
    axobj.XColor = 'k';
    axobj.YColor = 'k';

    % 执行四种格式的导出
    exportgraphics(fig_handle, "fig\" + filename + ".png", 'Resolution', 300, 'BackgroundColor', 'none');
    exportgraphics(fig_handle, "fig\" + filename + ".pdf", 'ContentType', 'vector');
    print(fig_handle, '-dsvg', "fig\" + filename + ".svg");
    savefig(fig_handle, "fig\" + filename + ".fig");
    % ... 后续代码（ylim, xlim, 导出等）保持不变 ...
end