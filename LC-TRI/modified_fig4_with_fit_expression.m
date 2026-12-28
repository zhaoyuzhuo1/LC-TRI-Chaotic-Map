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
mean_cycle_fg = zeros(size(L_range)); 
ROE_mean_fg   = zeros(size(L_range)); 
num_cycles_fg = zeros(size(L_range));
max_cycle_fg  = zeros(size(L_range));

mean_cycle_g  = zeros(size(L_range)); 
ROE_mean_g    = zeros(size(L_range)); 
num_cycles_g  = zeros(size(L_range));
max_cycle_g   = zeros(size(L_range));

mean_cycle_f  = zeros(size(L_range)); 
ROE_mean_f    = zeros(size(L_range)); 
num_cycles_f  = zeros(size(L_range));
max_cycle_f   = zeros(size(L_range));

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
    
    % --- 分析 fg_map，即 LC 级联 TRI ---
    [mc, rm, ~, nc, maxc] = analyze_map_performance(fg_map_func, m);
    mean_cycle_fg(i) = mc; 
    ROE_mean_fg(i)   = rm; 
    num_cycles_fg(i) = nc;
    max_cycle_fg(i)  = maxc;
    
    % --- 分析 g_map，即 TRI ---
    [mc, rm, ~, nc, maxc] = analyze_map_performance(g_map_func, m);
    mean_cycle_g(i) = mc; 
    ROE_mean_g(i)   = rm; 
    num_cycles_g(i) = nc;
    max_cycle_g(i)  = maxc;
    
    % --- 分析 f_map，即 LC ---
    [mc, rm, ~, nc, maxc] = analyze_map_performance(f_map_func, m);
    mean_cycle_f(i) = mc; 
    ROE_mean_f(i)   = rm; 
    num_cycles_f(i) = nc;
    max_cycle_f(i)  = maxc;
end

%% ---------------- 3. 绘图与美化导出 ----------------
% 论文友好配色
c_f  = [0.850, 0.325, 0.098]; % Orange
c_g  = [0.000, 0.447, 0.741]; % Blue
c_fg = [0.466, 0.674, 0.188]; % Green

fprintf('\n============= 拟合曲线参数计算结果 =============\n');

%% ---------- 图 1: 平均周期长度对比 ----------
fig1 = figure('Color', 'w', 'Name', 'Average Cycle Length Comparison');
set(fig1, 'Position', get(groot, 'DefaultFigurePosition')); 

scale1 = 1e6;

y1_f  = mean_cycle_f  / scale1;
y1_g  = mean_cycle_g  / scale1;
y1_fg = mean_cycle_fg / scale1;

% TRI 拟合表达式仅用于 legend，不绘制拟合曲线
% 拟合形式：y = a * 2^(b*x)
tri_label_fig1 = make_tri_legend_label(L_range, y1_g, 'exp');

plot(L_range, y1_f,  '-^', ...
    'Color', c_f, ...
    'LineWidth', 1.5, ...
    'MarkerSize', 4, ...
    'DisplayName', 'LC'); 
hold on;

plot(L_range, y1_g,  '-o', ...
    'Color', c_g, ...
    'LineWidth', 1.5, ...
    'MarkerSize', 5, ...
    'DisplayName', tri_label_fig1);

plot(L_range, y1_fg, '-s', ...
    'Color', c_fg, ...
    'LineWidth', 1.5, ...
    'MarkerSize', 5, ...
    'DisplayName', 'LC-TRI');

% 只对 LC-TRI 进行指数拟合：y = a * 2^(b*x)
add_trendline(gca, L_range, y1_fg, 'LC-TRI', 'exp', 1);

xlabel('$m$', 'FontSize', 8); 
ylabel('Average cycle length ($\times 10^6$)', 'FontSize', 8);

lgd1 = legend('Orientation', 'vertical', ...
    'Location', 'northwest', ...
    'Box', 'off');

format_and_export(fig1, 'Average_Cycle_Length', lgd1, '', 'auto');


%% ---------- 图 2: ROE_mean 对比图 ----------
fig2 = figure('Color', 'w', 'Name', 'Mean ROE Comparison');
set(fig2, 'Position', get(groot, 'DefaultFigurePosition'));

plot(L_range, ROE_mean_f,  '-^', ...
    'Color', c_f, ...
    'LineWidth', 1.5, ...
    'MarkerSize', 4, ...
    'DisplayName', 'LC'); 
hold on;

plot(L_range, ROE_mean_g,  '-o', ...
    'Color', c_g, ...
    'LineWidth', 1.5, ...
    'MarkerSize', 5, ...
    'DisplayName', 'TRI');

plot(L_range, ROE_mean_fg, '-s', ...
    'Color', c_fg, ...
    'LineWidth', 1.5, ...
    'MarkerSize', 5, ...
    'DisplayName', 'LC-TRI');

xlabel('$m$', 'FontSize', 8);
ylabel('RoE(\%)', 'FontSize', 8);

lgd2 = legend('Orientation', 'horizontal', ...
    'Location', 'north', ...
    'Box', 'off');

format_and_export(fig2, 'Mean_ROE_Comparison', lgd2, '', ...
    'center_top_inside', 118);


%% ---------- 图 3: 周期环数量对比 ----------
fig3 = figure('Color', 'w', 'Name', 'Number of Cycles Comparison');
set(fig3, 'Position', get(groot, 'DefaultFigurePosition'));

% TRI 拟合表达式仅用于 legend，不绘制拟合曲线
% 拟合形式：y = a*x + b
tri_label_fig3 = make_tri_legend_label(L_range, num_cycles_g, 'linear');

plot(L_range, num_cycles_f,  '-^', ...
    'Color', c_f, ...
    'LineWidth', 1.5, ...
    'MarkerSize', 4, ...
    'DisplayName', 'LC'); 
hold on;

plot(L_range, num_cycles_g,  '-o', ...
    'Color', c_g, ...
    'LineWidth', 1.5, ...
    'MarkerSize', 5, ...
    'DisplayName', tri_label_fig3);

plot(L_range, num_cycles_fg, '-s', ...
    'Color', c_fg, ...
    'LineWidth', 1.5, ...
    'MarkerSize', 5, ...
    'DisplayName', 'LC-TRI');

% 只对 LC-TRI 进行线性拟合
add_trendline(gca, L_range, num_cycles_fg, 'LC-TRI', 'linear', 3);

xlabel('$m$', 'FontSize', 8);
ylabel('Number of cycles', 'FontSize', 8);

lgd3 = legend('Orientation', 'vertical', ...
    'Location', 'northwest', ...
    'Box', 'off');

format_and_export(fig3, 'Number_of_Cycles', lgd3, '', 'auto');


%% ---------- 图 4: 最大周期长度对比 ----------
fig4 = figure('Color', 'w', 'Name', 'Maximum Cycle Length Comparison');
set(fig4, 'Position', get(groot, 'DefaultFigurePosition'));

scale4 = 1e6;

y4_f  = max_cycle_f  / scale4;
y4_g  = max_cycle_g  / scale4;
y4_fg = max_cycle_fg / scale4;

plot(L_range, y4_f,  '-^', ...
    'Color', c_f, ...
    'LineWidth', 1.5, ...
    'MarkerSize', 4, ...
    'DisplayName', 'LC'); 
hold on;

plot(L_range, y4_g,  '-o', ...
    'Color', c_g, ...
    'LineWidth', 1.5, ...
    'MarkerSize', 5, ...
    'DisplayName', 'TRI');

plot(L_range, y4_fg, '-s', ...
    'Color', c_fg, ...
    'LineWidth', 1.5, ...
    'MarkerSize', 5, ...
    'DisplayName', 'LC-TRI');

xlabel('$m$', 'FontSize', 8);
ylabel('Maximum cycle length ($\times 10^6$)', 'FontSize', 8);

lgd4 = legend('Orientation', 'vertical', ...
    'Location', 'northwest', ...
    'Box', 'off');

format_and_export(fig4, 'Maximum_Cycle_Length', lgd4, '', 'auto');

fprintf('================================================\n');
fprintf('所有分析图表已生成，并已导出至 fig 文件夹下。\n');


%% ---------------- 辅助函数区 ----------------

%% 1. 核心算法分析函数
function [mean_cyc, roe_m, fixed_c, cyc_c, max_cyc] = analyze_map_performance(map_obj, m)

    visited_all   = false(1, m);
    transient_all = zeros(1, m);
    cycle_all     = zeros(1, m);

    cyc_c   = 0;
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
            curr_cycle_len   = step - first_visit_step;
            
            for j = 1:length(path)

                p_val = path(j);
                visited_all(p_val + 1) = true;

                if j <= first_visit_step
                    transient_all(p_val + 1) = first_visit_step - (j - 1);
                else
                    transient_all(p_val + 1) = 0;
                end

                cycle_all(p_val + 1) = curr_cycle_len;
            end

        else

            existing_cycle_len     = cycle_all(curr + 1);
            existing_transient_len = transient_all(curr + 1);
            
            for j = 1:length(path)

                p_val = path(j);
                visited_all(p_val + 1) = true;

                transient_all(p_val + 1) = ...
                    (length(path) - (j - 1)) + existing_transient_len;

                cycle_all(p_val + 1) = existing_cycle_len;
            end
        end
    end
    
    mean_cyc = mean(cycle_all);
    max_cyc  = max(cycle_all);

    roe_m = mean((double(transient_all) + double(cycle_all)) / m * 100);
end


%% 1.1 生成 TRI 的 legend 拟合表达式
% 说明：这里只计算拟合参数并返回 legend 字符串，不绘制拟合曲线。
% 图 1：TRI 使用 y = a * 2^(b*x)
% 图 3：TRI 使用 y = a*x + b
function tri_label = make_tri_legend_label(x, y, fit_type)

    warning('off', 'MATLAB:polyfit:RepeatedPointsOrRescale');

    x = double(x(:));
    y = double(y(:));

    if strcmp(fit_type, 'exp')

        valid = isfinite(y) & y > 0;
        x_valid = x(valid);
        y_valid = y(valid);

        % 与图 1 中 LC-TRI 指数拟合保持一致，取后半段数据进行拟合
        start_idx = max(1, floor(length(x_valid) / 2));
        x_fit = x_valid(start_idx:end);
        y_fit = y_valid(start_idx:end);

        if length(x_fit) > 2

            % y = a * 2^(b*x)
            % log2(y) = log2(a) + b*x
            p = polyfit(x_fit, log2(y_fit), 1);

            b = p(1);
            a = 2^(p(2));

            if a ~= 0
                exp10 = floor(log10(abs(a)));
                mant  = a / 10^exp10;
            else
                exp10 = 0;
                mant  = 0;
            end

            tri_label = sprintf('$\\mathrm{TRI}:y=%.2f\\times10^{%d}\\cdot2^{%.3fx}$', ...
                mant, exp10, b);

        else

            tri_label = '$\\mathrm{TRI}$';
        end

    elseif strcmp(fit_type, 'linear')

        valid = isfinite(y);
        x_fit = x(valid);
        y_fit = y(valid);

        if length(x_fit) > 2

            % y = a*x + b
            p = polyfit(x_fit, y_fit, 1);

            a = p(1);
            b = p(2);

            if b >= 0
                tri_label = sprintf('$\\mathrm{TRI}:y=%.2fx+%.2f$', a, b);
            else
                tri_label = sprintf('$\\mathrm{TRI}:y=%.2fx%.2f$', a, b);
            end

        else

            tri_label = '$\\mathrm{TRI}$';
        end

    else

        tri_label = '$\\mathrm{TRI}$';
    end

    warning('on', 'MATLAB:polyfit:RepeatedPointsOrRescale');
end

%% 2. 添加拟合曲线
% 说明：
% 这里只会被 LC-TRI 调用。
% 图 1 中使用指数拟合：y = a * 2^(b*x)
% 图 3 中使用线性拟合：y = a*x + b
function add_trendline(ax, x, y, name, fit_type, fig_num)

    c_gray = [0.6 0.6 0.6]; 

    warning('off', 'MATLAB:polyfit:RepeatedPointsOrRescale');

    name_latex = latex_curve_name(name); %#ok<NASGU>

    if strcmp(fit_type, 'exp')

        % =====================================================
        % 指数拟合：y = a * 2^(b*x)
        % 等价变换：log2(y) = log2(a) + b*x
        % 不依赖 Curve Fitting Toolbox
        % =====================================================

        valid = isfinite(y) & y > 0;

        if sum(valid) > 2

            % 取后半段数据进行拟合，以突出后期增长趋势
            start_idx = max(1, floor(length(x) / 2));

            x_fit = double(x(start_idx:end));
            y_fit = double(y(start_idx:end));

            valid_fit = isfinite(y_fit) & y_fit > 0;

            x_fit = x_fit(valid_fit);
            y_fit = y_fit(valid_fit);

            if length(x_fit) > 2

                % ---------- 对数域线性拟合 ----------
                % y = a * 2^(b*x)
                % log2(y) = log2(a) + b*x
                p = polyfit(x_fit, log2(y_fit), 1);

                b = p(1);
                a = 2^(p(2));

                % ---------- 绘制拟合曲线 ----------
                x_dense = linspace(min(x), max(x), 200);
                y_pred  = a .* 2.^(b .* x_dense);

                % ---------- legend 中显示拟合表达式 ----------
                % 将 a 从 3.20e-05 改为 3.20\times10^{-5}
                if a ~= 0
                    exp10 = floor(log10(abs(a)));
                    mant  = a / 10^exp10;
                else
                    exp10 = 0;
                    mant  = 0;
                end

                fit_label = sprintf('$fit:~y=%.2f\\times10^{%d}\\cdot2^{%.3fx}$', ...
                    mant, exp10, b);

                plot(ax, x_dense, y_pred, '--', ...
                    'Color', c_gray, ...
                    'LineWidth', 1.2, ...
                    'DisplayName', fit_label);

                fprintf('[图%d 指数拟合] %-8s : y = a * 2^(b*x) => a = %.8f, b = %.4f\n', ...
                    fig_num, name, a, b);
            end
        end
        
    elseif strcmp(fit_type, 'linear')

        % 线性拟合：y = a*x + b
        p = polyfit(x, y, 1);

        a = p(1);
        b = p(2);

        y_pred = polyval(p, x);

        % legend 中显示线性拟合表达式
        if b >= 0
            fit_label = sprintf('$fit:~y=%.2fx+%.2f$', ...
                a, b);
        else
            fit_label = sprintf('$fit:~y=%.2fx%.2f$', ...
                a, b);
        end
        
        plot(ax, x, y_pred, '--', ...
            'Color', c_gray, ...
            'LineWidth', 1.2, ...
            'DisplayName', fit_label);

        fprintf('[图%d 线性拟合] %-8s : y = a * x + b => a = %.4f, b = %.4f\n', ...
            fig_num, name, a, b);
    end
    
    warning('on', 'MATLAB:polyfit:RepeatedPointsOrRescale');
end


%% 2.1 曲线名称转换为 LaTeX 形式
function name_latex = latex_curve_name(name)

    switch name

        case 'LC'
            name_latex = '\mathrm{LC}';

        case 'TRI'
            name_latex = '\mathrm{TRI}';

        case 'LC-TRI'
            name_latex = '\mathrm{LC-TRI}';

        otherwise
            name_latex = ['\mathrm{', name, '}'];
    end
end


%% 3. 统一排版与四格式导出函数
function format_and_export(fig_handle, filename, lgd, exp_text, legend_mode, custom_ymax)

    if nargin < 3
        lgd = [];
    end

    if nargin < 4
        exp_text = '';
    end

    if nargin < 5
        legend_mode = '';
    end

    if nargin < 6
        custom_ymax = [];
    end
    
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
    axobj.Box           = 'on';
    axobj.TickDir       = 'in';
    axobj.FontName      = 'Times New Roman';
    axobj.FontSize      = 8;
    
    % 禁止自动科学计数法
    try
        axobj.YAxis.Exponent = 0;
        axobj.XAxis.Exponent = 0;
    catch
    end
    
    % === 边界留白控制 ===
    axis(axobj, 'tight');

    xlims = xlim(axobj);
    ylims = ylim(axobj);
    
    xrange = xlims(2) - xlims(1);
    yrange = ylims(2) - ylims(1);

    if xrange == 0
        xrange = 1;
    end

    if yrange == 0
        yrange = 1;
    end
    
    % X 轴：左侧留白约 3%，右侧留白约 2%
    xlim(axobj, [xlims(1) - 0.03 * xrange, ...
                 xlims(2) + 0.02 * xrange]);
    
    % Y 轴：底部留白约 5%，顶部留白约 4%
    if ~isempty(custom_ymax)
        ylim(axobj, [ylims(1) - 0.05 * yrange, custom_ymax]);
    else
        ylim(axobj, [ylims(1) - 0.05 * yrange, ...
                     ylims(2) + 0.04 * yrange]);
    end
    
    % === 剔除 110 刻度线 ===
    curr_yticks = axobj.YTick;
    axobj.YTick = curr_yticks(curr_yticks ~= 110);
    
    if ~isempty(exp_text)
        text(axobj, 0.03, 0.985, exp_text, ...
            'Units', 'normalized', ...
            'Interpreter', 'latex', ...
            'FontName', 'Times New Roman', ...
            'FontSize', 8, ...
            'HorizontalAlignment', 'left', ...
            'VerticalAlignment', 'top');
    end
    
    drawnow;
    
    % === 紧凑排版：固定坐标轴位置 ===
    set(axobj, 'Units', 'normalized');

    ti = axobj.TightInset;
    padding = 0.01;

    axobj.Position = [ti(1) + padding, ...
                      ti(2) + padding, ...
                      1 - ti(1) - ti(3) - 2 * padding, ...
                      1 - ti(2) - ti(4) - 2 * padding];
    
    drawnow;
    
    % === 排版 Legend ===
    if ~isempty(lgd)

        set(lgd, ...
            'Units', 'normalized', ...
            'FontName', 'Times New Roman', ...
            'FontSize', 8);

        drawnow;
        
        switch legend_mode

            case 'center_top_inside'

                try
                    lgd.ItemTokenSize = [24, 10];
                catch
                end 

                ax_pos = axobj.Position;

                lgd.Position(1) = ax_pos(1) + ...
                    (ax_pos(3) - lgd.Position(3)) / 2;

                lgd.Position(2) = ax_pos(2) + ax_pos(4) - ...
                    lgd.Position(4) - 0.015;

            otherwise

                try
                    lgd.ItemTokenSize = [18, 8];
                catch
                end 
        end
    end
    
    drawnow;
    
    % === 导出 4 种格式 ===
    safe_filename = regexprep(filename, '[^\w-]', '_');
    base_path = fullfile('fig', safe_filename);
    
    exportgraphics(fig_handle, [base_path, '.png'], ...
        'Resolution', 300, ...
        'BackgroundColor', 'white');

    exportgraphics(fig_handle, [base_path, '.pdf'], ...
        'ContentType', 'vector');

    print(fig_handle, '-dsvg', [base_path, '.svg']);

    savefig(fig_handle, [base_path, '.fig']);
end