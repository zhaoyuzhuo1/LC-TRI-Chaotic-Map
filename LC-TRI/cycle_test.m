clc; clear; close all;

%% ============================================================
%% 0. 全局排版
%% ============================================================
set(groot,'defaultTextInterpreter','latex');
set(groot,'defaultLegendInterpreter','latex');
set(groot,'defaultAxesTickLabelInterpreter','latex');

save_dir = 'fig_multi_param';
if ~exist(save_dir, 'dir')
    mkdir(save_dir);
end

%% ============================================================
%% 1. 基础参数设置
%% ============================================================
n_range = 1:16;          % 有限精度范围，m = 2^n

alpha0 = 5;
beta0  = 3;
omega0 = 3.5;

Tc_max = 2^26;

%% ============================================================
%% 2. 多参数扫描设置
%% ============================================================
% 可选：'alpha'、'beta'、'omega'
% sweep_name = 'omega';

% 扫描 omega 时，alpha 和 beta 固定为 alpha0、beta0
% sweep_values = [1.5, 2.5, 3.5, 4.5, 5.5];

% 如果想扫描 alpha，可以改成：
% sweep_name = 'alpha';
% sweep_values = [1, 3, 5, 7, 9];

% 如果想扫描 beta，可以改成：
sweep_name = 'beta';
sweep_values = [1, 3, 5, 7, 9];

%% ============================================================
%% 3. 选择需要分析的映射
%% ============================================================
% 'f'  : LC map
% 'g'  : TRI map
% 'fg' : LC-TRI cascaded map，保持你原代码中的 fg 定义
% 'gf' : TRI-LC cascaded map，额外补充
map_types = {'fg'};

% 如果想同时画 LC、TRI、LC-TRI，可以改成：
% map_types = {'f', 'g', 'fg'};

% 如果想同时比较两种级联结构，可以改成：
% map_types = {'fg', 'gf'};

%% ============================================================
%% 4. 多参数循环计算与绘图
%% ============================================================
fprintf('开始计算多参数周期分布...\n');
fprintf('扫描参数：%s\n', sweep_name);

fig_count = 0;

for p = 1:length(sweep_values)

    alpha = alpha0;
    beta  = beta0;
    omega = omega0;

    switch sweep_name
        case 'alpha'
            alpha = sweep_values(p);
        case 'beta'
            beta = sweep_values(p);
        case 'omega'
            omega = sweep_values(p);
        otherwise
            error('sweep_name 只能设置为 alpha、beta 或 omega');
    end

    fprintf('\n============================================\n');
    fprintf('当前参数：alpha = %.6g, beta = %.6g, omega = %.6g\n', ...
        alpha, beta, omega);
    fprintf('============================================\n');

    for k = 1:length(map_types)

        map_type = map_types{k};

        fprintf('\n开始计算 %s map 的周期分布...\n', upper(map_type));

        [unique_Tc, Z] = get_cycle_distribution( ...
            n_range, alpha, beta, omega, map_type, Tc_max);

        param_str = sprintf('%s_%.3g', sweep_name, sweep_values(p));
        param_str = strrep(param_str, '.', 'p');

        map_name = sprintf('%s-map_%s_alpha%.3g_beta%.3g_omega%.3g', ...
            map_type, param_str, alpha, beta, omega);

        map_name = strrep(map_name, '.', 'p');

        plot_cycle_bar3_beauty( ...
            unique_Tc, Z, n_range, Tc_max, ...
            map_type, map_name, alpha, beta, omega, save_dir);

        fig_count = fig_count + 1;
    end
end

fprintf('\n✅ 绘图完成！共生成 %d 张周期分布图。\n', fig_count);
fprintf('所有图片已保存至 "%s" 文件夹。\n', save_dir);

%% ============================================================
%% 局部函数1：计算某一组参数下的周期分布
%% ============================================================
function [unique_Tc, Z] = get_cycle_distribution( ...
    n_range, alpha, beta, omega, map_type, Tc_max)

    results = cell(length(n_range), 1);

    for i = 1:length(n_range)

        n = n_range(i);
        m = 2^n;

        fprintf('  正在处理 %s, n = %d, m = %d ...\n', ...
            map_type, n, m);

        cycle_counts = get_cycle_counts_one_precision( ...
            n, alpha, beta, omega, map_type);

        results{i} = cycle_counts;
    end

    %% 汇总所有精度下出现过的周期长度
    all_Tc = [];

    for i = 1:length(n_range)
        if ~isempty(results{i})
            keys_i = cell2mat(results{i}.keys);
            all_Tc = [all_Tc, keys_i(keys_i <= Tc_max)];
        end
    end

    unique_Tc = sort(unique(all_Tc));

    %% 构造 Z 矩阵
    % 行：周期长度 Tc
    % 列：有限精度 n
    Z = zeros(length(unique_Tc), length(n_range));

    for j = 1:length(n_range)
        counts = results{j};

        for k = 1:length(unique_Tc)
            Tc = unique_Tc(k);

            if isKey(counts, Tc)
                Z(k, j) = counts(Tc);
            end
        end
    end
end

%% ============================================================
%% 局部函数2：单个精度下的周期统计
%% ============================================================
function cycle_counts = get_cycle_counts_one_precision( ...
    n, alpha, beta, omega, map_type)

    m = 2^n;

    next_state = zeros(m, 1);

    %% ---------------- 构造有限状态映射 ----------------
    for x = 0:(m - 1)

        switch map_type

            case 'f'
                % LC map
                nxt = mod(alpha * x + beta, m);

            case 'g'
                % TRI map
                xn = double(x) / m;
                term_idx = floor(omega * xn + 0.5);
                g_x = floor(m * abs(((-1)^term_idx) * ...
                    2 * (omega * xn - term_idx)));
                nxt = min(g_x, m - 1);

            case 'fg'
                % 保持你原代码中的 fg 定义：
                % 先 TRI，再 LC
                xn = double(x) / m;
                term_idx = floor(omega * xn + 0.5);
                g_x = floor(m * abs(((-1)^term_idx) * ...
                    2 * (omega * xn - term_idx)));
                g_x = min(g_x, m - 1);

                nxt = mod(alpha * g_x + beta, m);

            case 'gf'
                % 额外补充：
                % 先 LC，再 TRI
                f_x = mod(alpha * x + beta, m);

                xn = double(f_x) / m;
                term_idx = floor(omega * xn + 0.5);
                g_x = floor(m * abs(((-1)^term_idx) * ...
                    2 * (omega * xn - term_idx)));

                nxt = min(g_x, m - 1);

            otherwise
                error('map_type 只能为 f、g、fg 或 gf');
        end

        next_state(x + 1) = nxt + 1;
    end

    %% ---------------- 功能图周期环统计 ----------------
    state = zeros(m, 1);
    pos_in_path = zeros(m, 1);

    cycle_counts = containers.Map('KeyType', 'double', 'ValueType', 'double');

    for start_node = 1:m

        if state(start_node) ~= 0
            continue;
        end

        path = zeros(m, 1);
        path_len = 0;
        curr = start_node;

        while state(curr) == 0

            path_len = path_len + 1;
            path(path_len) = curr;

            state(curr) = 1;
            pos_in_path(curr) = path_len;

            curr = next_state(curr);
        end

        if state(curr) == 1

            Tc = path_len - pos_in_path(curr) + 1;

            if isKey(cycle_counts, Tc)
                cycle_counts(Tc) = cycle_counts(Tc) + 1;
            else
                cycle_counts(Tc) = 1;
            end
        end

        state(path(1:path_len)) = 2;
    end
end

%% ============================================================
%% 局部函数3：三维柱状图绘制与导出
%% ============================================================
function plot_cycle_bar3_beauty( ...
    unique_Tc, Z, n_range, Tc_max, ...
    map_type, map_name, alpha, beta, omega, save_dir)

    if isempty(unique_Tc)
        warning('当前参数下没有可绘制的周期数据：%s', map_name);
        return;
    end

    Z_plot   = Z';
    x_labels = log2(unique_Tc);
    y_labels = n_range;

    fig = figure('Color', 'w', ...
        'Position', [100, 100, 600, 500], ...
        'Name', map_name);

    ax = axes('Parent', fig);
    set(ax, 'Position', [0.12 0.20 0.80 0.72]);

    bar_w = 0.6;
    b = bar3(ax, Z_plot, bar_w);

    %% ---------------- 配色 ----------------
    num_x  = length(b);
    cmap_x = make_template_colormap(num_x);

    for k = 1:num_x
        b(k).FaceColor = cmap_x(k, :);
        b(k).FaceAlpha = 1.0;
        b(k).EdgeColor = [0.2 0.2 0.2];
        b(k).LineWidth = 0.2;
    end

    %% ---------------- 坐标轴基础设置 ----------------
    set(ax, 'Color', 'none', ...
        'FontName', 'Times New Roman', ...
        'FontSize', 10, ...
        'Box', 'off', ...
        'TickDir', 'out', ...
        'TickLength', [0.02 0.02]);

    ax.XDir = 'reverse';
    ax.YDir = 'normal';

    view(ax, [-37.5, 30]);

    ax.XColor = 'k';
    ax.YColor = 'k';
    ax.ZColor = 'k';

    grid(ax, 'on');
    ax.GridColor = [0.65 0.65 0.65];
    ax.GridAlpha = 0.5;

    %% ---------------- 刻度设置 ----------------
    if strcmp(map_type, 'f')
        target_x_vals = 1:2:ceil(max(x_labels));
        idx_x = [];

        for tv = target_x_vals
            [min_diff, best_idx] = min(abs(x_labels - tv));

            if min_diff < 0.5
                idx_x(end + 1) = best_idx;
            end
        end

        idx_x = unique(idx_x);

        if isempty(idx_x)
            idx_x = pick_sparse_ticks(length(x_labels), 8);
        end
    else
        idx_x = pick_sparse_ticks(length(x_labels), 8);
    end

    idx_y = pick_sparse_ticks(length(y_labels), 6);

    zmax = max(Z_plot(:));
    zticks = get_nice_ticks(zmax);

    set(ax, ...
        'XTick', idx_x, ...
        'XTickLabel', arrayfun(@(x) sprintf('%.0f', x), ...
        x_labels(idx_x), 'UniformOutput', false), ...
        'YTick', idx_y, ...
        'YTickLabel', y_labels(idx_y), ...
        'ZTick', zticks);

    %% ---------------- 坐标轴标签 ----------------
    hx = xlabel('$\log_2 T_c$', ...
        'Interpreter', 'latex', 'FontSize', 12);

    hy = ylabel('$m$', ...
        'Interpreter', 'latex', 'FontSize', 12);

    hz = zlabel('$N_{T_c,m}$', ...
        'Interpreter', 'latex', 'FontSize', 12);

    %% ---------------- 标题 ----------------
    title_str = sprintf('%s map: $\\alpha=%.3g$, $\\beta=%.3g$, $\\omega=%.3g$', ...
        upper(map_type), alpha, beta, omega);

    title(title_str, 'Interpreter', 'latex', ...
        'FontSize', 11, 'FontName', 'Times New Roman');

    drawnow;

    %% ---------------- 标签位置微调 ----------------
    if ~isempty(zticks)
        zref = max(zticks);
    else
        zref = 1;
    end

    pos_x = get(hx, 'Position');
    pos_x(1) = pos_x(1) + 0.05;
    pos_x(2) = pos_x(2) - 0.05;
    pos_x(3) = pos_x(3) - 0.005 * zref;
    set(hx, 'Position', pos_x, 'Clipping', 'off');

    pos_y = get(hy, 'Position');
    pos_y(1) = pos_y(1) + 0.40;
    pos_y(3) = pos_y(3) + 0.08 * zref;
    set(hy, 'Position', pos_y, 'Clipping', 'off');

    set(hz, 'Clipping', 'off');

    %% ---------------- 三维坐标比例 ----------------
    pbaspect(ax, [1.2 1 0.8]);

    %% ---------------- 设置论文图尺寸 ----------------
    set(fig, 'WindowStyle', 'normal');
    set(fig, 'Units', 'inches');

    pos = fig.Position;
    fig.Position(3:4) = [2.8, 2.8 * pos(4) / pos(3)];

    set(fig, 'PaperPositionMode', 'auto');

    drawnow;

    %% ---------------- 导出 ----------------
    safe_filename = regexprep(map_name, '[^\w-]', '_');
    base_path = fullfile(save_dir, safe_filename);

    exportgraphics(fig, [base_path, '.png'], ...
        'Resolution', 300, 'BackgroundColor', 'white');

    exportgraphics(fig, [base_path, '.pdf'], ...
        'ContentType', 'vector');

    print(fig, '-dsvg', [base_path, '.svg']);

    savefig(fig, [base_path, '.fig']);
end

%% ============================================================
%% 局部辅助函数1：配色
%% ============================================================
function cmap = make_template_colormap(N)

    base_colors = [ ...
        43  46 128; ...
        56 198 244; ...
        119 164 106; ...
        246 127  32; ...
        127  20  22] / 255;

    if N == 1
        cmap = base_colors(1, :);
    else
        cmap = interp1( ...
            linspace(0, 1, size(base_colors, 1)), ...
            base_colors, ...
            linspace(0, 1, N), ...
            'pchip');
    end
end

%% ============================================================
%% 局部辅助函数2：z 轴刻度
%% ============================================================
function ticks = get_nice_ticks(zmax)

    if zmax <= 0
        ticks = 0;
        return;
    end

    step = max(1, round(zmax / 5));
    ticks = 0:step:ceil(zmax);
end

%% ============================================================
%% 局部辅助函数3：稀疏刻度
%% ============================================================
function idx = pick_sparse_ticks(N, max_show)

    if N <= 0
        idx = [];
        return;
    end

    idx = unique(round(linspace(1, N, min(N, max_show))));
end