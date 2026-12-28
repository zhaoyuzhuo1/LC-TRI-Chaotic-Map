clc; clear; close all;

%% 1. 参数设置
n_range = 1:11;
alpha = 5;
beta  = 3;
omega = 3.5;
Tc_max = 300;   % 只统计并显示 Tc <= 300

fprintf('开始计算 f_map, g_map, fg_map 的周期分布...\n');

%% 2. 分别计算三个映射的周期分布
[unique_Tc_f,  Z_f ] = get_cycle_distribution(n_range, alpha, beta, omega, 'f',  Tc_max);
[unique_Tc_g,  Z_g ] = get_cycle_distribution(n_range, alpha, beta, omega, 'g',  Tc_max);
[unique_Tc_fg, Z_fg] = get_cycle_distribution(n_range, alpha, beta, omega, 'fg', Tc_max);

%% 3. 分别绘图
plot_cycle_bar3_logTc(unique_Tc_f,  Z_f,  n_range, Tc_max, 'f\_map');
plot_cycle_bar3_logTc(unique_Tc_g,  Z_g,  n_range, Tc_max, 'g\_map');
plot_cycle_bar3_logTc(unique_Tc_fg, Z_fg, n_range, Tc_max, 'fg\_map');

fprintf('绘图完成。\n');

%% ============================================================
%% 局部函数1：计算某个映射的周期分布
%% ============================================================
function [unique_Tc, Z] = get_cycle_distribution(n_range, alpha, beta, omega, map_type, Tc_max)

results = cell(length(n_range), 1);

for i = 1:length(n_range)
    n = n_range(i);
    m = 2^n;

    fprintf('  正在处理 %s, n = %d, m = %d ...\n', map_type, n, m);

    %----------------------------------------------------------
    % 构造映射表：next_state(x+1) = 下一个状态 + 1
    %----------------------------------------------------------
    next_state = zeros(m, 1);

    for x = 0:(m-1)
        switch map_type
            case 'f'
                % f_map = mod(alpha*x + beta, m)
                nxt = mod(alpha * x + beta, m);

            case 'g'
                % g_map
                xn = double(x) / m;
                term_idx = floor(omega * xn + 0.5);
                g_x = floor(m * abs(((-1)^term_idx) * 2 * (omega * xn - term_idx)));

                % 防止 g_x = m
                if g_x >= m
                    g_x = m - 1;
                end
                nxt = g_x;

            case 'fg'
                % fg_map = f(g(x))
                xn = double(x) / m;
                term_idx = floor(omega * xn + 0.5);
                g_x = floor(m * abs(((-1)^term_idx) * 2 * (omega * xn - term_idx)));

                % 防止 g_x = m
                if g_x >= m
                    g_x = m - 1;
                end
                nxt = mod(alpha * g_x + beta, m);

            otherwise
                error('未知映射类型');
        end

        next_state(x + 1) = nxt + 1;  % MATLAB下标从1开始
    end

    %----------------------------------------------------------
    % 搜索真正的周期环长度
    % state = 0: 未访问
    % state = 1: 当前路径中
    % state = 2: 已处理
    %----------------------------------------------------------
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

        % 如果回到当前路径中的某个点，则发现一个真正的周期环
        if state(curr) == 1
            Tc = path_len - pos_in_path(curr) + 1;

            if isKey(cycle_counts, Tc)
                cycle_counts(Tc) = cycle_counts(Tc) + 1;
            else
                cycle_counts(Tc) = 1;
            end
        end

        % 当前路径所有节点标记为已处理
        for k = 1:path_len
            node = path(k);
            state(node) = 2;
            pos_in_path(node) = 0;
        end
    end

    results{i} = cycle_counts;
end

%% 汇总所有 Tc <= Tc_max
all_Tc = [];
for i = 1:length(n_range)
    if ~isempty(results{i})
        keys_i = cell2mat(results{i}.keys);
        keys_i = keys_i(keys_i <= Tc_max);
        all_Tc = [all_Tc, keys_i];
    end
end

unique_Tc = sort(unique(all_Tc));

if isempty(unique_Tc)
    error('当前参数下没有找到 Tc <= %d 的周期环。', Tc_max);
end

%% 构造绘图矩阵 Z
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
%% 局部函数2：绘制三维柱状图（Tc轴取 log2）
%% ============================================================
function plot_cycle_bar3_logTc(unique_Tc, Z, n_range, Tc_max, map_name)

figure('Color', 'w');

% 把 Tc 轴改成 log2(Tc)
log2_Tc = log2(unique_Tc);

% bar3 的 Y 轴坐标使用 log2(Tc)
b = bar3(log2_Tc, Z);

% 颜色美化
for k = 1:length(b)
    zdata = b(k).ZData;
    b(k).CData = zdata;
    b(k).FaceColor = 'interp';
    b(k).EdgeColor = [0.25 0.25 0.25];
    b(k).LineWidth = 0.3;
end

set(gca, 'XTick', 1:length(n_range), ...
         'XTickLabel', n_range, ...
         'FontName', 'Times New Roman', ...
         'FontSize', 11, ...
         'LineWidth', 1.0, ...
         'Box', 'on');

xlabel(' n (Precision)', 'FontSize', 12);
ylabel('log_2(T_c)', 'FontSize', 12);
zlabel(' N_{T_c,n}', 'FontSize', 12);
title([map_name, '  (T_c \leq ', num2str(Tc_max), ')'], 'FontSize', 13);

view(-135, 30);
grid on;
colormap(parula);

%----------------------------------------------------------
% 设置 Y 轴刻度：
% 刻度位置 = log2(Tc)
% 刻度标签 = 原始 Tc
%----------------------------------------------------------
if length(unique_Tc) > 10
    idx = round(linspace(1, length(unique_Tc), 8));
    idx = unique(idx);
    y_tick_pos = log2(unique_Tc(idx));
    y_tick_lab = arrayfun(@num2str, unique_Tc(idx), 'UniformOutput', false);
else
    y_tick_pos = log2(unique_Tc);
    y_tick_lab = arrayfun(@num2str, unique_Tc, 'UniformOutput', false);
end

set(gca, 'YTick', y_tick_pos, 'YTickLabel', y_tick_lab);

end