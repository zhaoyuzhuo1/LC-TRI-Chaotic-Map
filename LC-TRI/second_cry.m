clc; clear; close all;

%% ============================================================
%  LC 级联 TRI 映射在不同参数与不同精度下的最短非平凡周期分析
%
%  LC 映射:
%      f(x) = mod(alpha * x + beta, m)
%
%  TRI 映射:
%      g(x) = floor(m * | (-1)^q * 2 * (omega*x/m - q) |)
%      q = floor(omega*x/m + 0.5)
%
%  级联映射:
%      h(x) = f(g(x)) = LC o TRI
%
%  状态空间:
%      x = 0,1,2,...,m-1,   m = 2^L
%
%  分析指标:
%      排除周期 1 后的最短周期长度 T_min^(>1)
%% ============================================================

%% ---------------- 0. 全局排版 ----------------
set(groot,'defaultTextInterpreter','latex');
set(groot,'defaultLegendInterpreter','latex');
set(groot,'defaultAxesTickLabelInterpreter','latex');

if ~exist('fig', 'dir')
    mkdir('fig');
end

%% ---------------- 1. 参数设置 ----------------
% 精度范围
L_range = 1:16;

% 固定参数
beta_fixed  = 3;
alpha_fixed = 5;
omega_fixed = 3.5;

% 小范围 alpha 参数
alpha_list = [1, 3, 5, 7, 9];

% 小范围 omega 参数
omega_list = [1.5, 2.5, 3.5, 4.5, 5.5];

% 指定精度下分析 alpha-omega 参数组合
L_selected = 10;

alpha_grid = [1, 3, 5, 7, 9];
omega_grid = [1.5, 2.5, 3.5, 4.5, 5.5];

%% ---------------- 2. 初始化结果矩阵 ----------------
% 行：alpha，列：精度 L
min_cycle_gt1_alpha_L = zeros(length(alpha_list), length(L_range));

% 行：omega，列：精度 L
min_cycle_gt1_omega_L = zeros(length(omega_list), length(L_range));

% 行：omega，列：alpha
min_cycle_gt1_alpha_omega = zeros(length(omega_grid), length(alpha_grid));

fprintf('============================================================\n');
fprintf('LC o TRI 最短非平凡周期分析开始...\n');
fprintf('L range: %d 到 %d\n', min(L_range), max(L_range));
fprintf('alpha list: ');
fprintf('%g ', alpha_list);
fprintf('\nomega list: ');
fprintf('%g ', omega_list);
fprintf('\n============================================================\n\n');

%% ============================================================
%% 3. 不同 alpha 与不同精度 L 下的 T_min^(>1)
%% ============================================================
fprintf('正在分析不同 alpha 与不同精度 L 下的最短非平凡周期...\n');

for i = 1:length(alpha_list)
    alpha = alpha_list(i);

    for j = 1:length(L_range)
        L = L_range(j);
        m = 2^L;

        next_map = generate_lc_tri_next_map(m, alpha, beta_fixed, omega_fixed);
        min_cycle_gt1_alpha_L(i,j) = compute_min_cycle_gt1(next_map);

        fprintf('[alpha-L] alpha = %g, omega = %.2f, L = %2d, m = %6d, T_min_gt1 = %g\n', ...
            alpha, omega_fixed, L, m, min_cycle_gt1_alpha_L(i,j));
    end
end

fprintf('\n');

%% ============================================================
%% 4. 不同 omega 与不同精度 L 下的 T_min^(>1)
%% ============================================================
fprintf('正在分析不同 omega 与不同精度 L 下的最短非平凡周期...\n');

for i = 1:length(omega_list)
    omega = omega_list(i);

    for j = 1:length(L_range)
        L = L_range(j);
        m = 2^L;

        next_map = generate_lc_tri_next_map(m, alpha_fixed, beta_fixed, omega);
        min_cycle_gt1_omega_L(i,j) = compute_min_cycle_gt1(next_map);

        fprintf('[omega-L] alpha = %g, omega = %.2f, L = %2d, m = %6d, T_min_gt1 = %g\n', ...
            alpha_fixed, omega, L, m, min_cycle_gt1_omega_L(i,j));
    end
end

fprintf('\n');

%% ============================================================
%% 5. 指定精度下 alpha-omega 参数组合的 T_min^(>1)
%% ============================================================
fprintf('正在分析指定精度 L = %d 下 alpha-omega 参数组合的最短非平凡周期...\n', L_selected);

m_selected = 2^L_selected;

for i = 1:length(omega_grid)
    omega = omega_grid(i);

    for j = 1:length(alpha_grid)
        alpha = alpha_grid(j);

        next_map = generate_lc_tri_next_map(m_selected, alpha, beta_fixed, omega);
        min_cycle_gt1_alpha_omega(i,j) = compute_min_cycle_gt1(next_map);

        fprintf('[alpha-omega] L = %2d, alpha = %g, omega = %.2f, T_min_gt1 = %g\n', ...
            L_selected, alpha, omega, min_cycle_gt1_alpha_omega(i,j));
    end
end

fprintf('\n');

%% ============================================================
%% 6. 保存数据
%% ============================================================
save_csv_alpha_L(alpha_list, L_range, min_cycle_gt1_alpha_L, ...
    fullfile('fig', 'min_cycle_gt1_alpha_L.csv'));

save_csv_omega_L(omega_list, L_range, min_cycle_gt1_omega_L, ...
    fullfile('fig', 'min_cycle_gt1_omega_L.csv'));

save_csv_alpha_omega(alpha_grid, omega_grid, min_cycle_gt1_alpha_omega, ...
    fullfile('fig', sprintf('min_cycle_gt1_alpha_omega_L%d.csv', L_selected)));

%% ============================================================
%% 7. 折线图：不同 alpha 下 T_min^(>1) 随 L 的变化
%% ============================================================
Y_alpha_line = log2_safe(min_cycle_gt1_alpha_L);

fig1 = figure('Color', 'w', 'Name', 'Minimum Nontrivial Cycle Length Line Plot: alpha-L');
set(fig1, 'Units', 'inches', 'Position', [1, 1, 3.6, 2.8]);

hold on;
marker_list = {'-o', '-s', '-^', '-d', '-v'};

for k = 1:length(alpha_list)
    plot(L_range, Y_alpha_line(k,:), marker_list{k}, ...
        'LineWidth', 1.5, ...
        'MarkerSize', 4, ...
        'DisplayName', sprintf('$\\alpha=%g$', alpha_list(k)));
end

xlabel('Precision $L$', 'FontSize', 9);
ylabel('$\log_2(T_{\min}^{(>1)})$', 'FontSize', 9);
title(sprintf('$LC\\circ TRI$: $\\omega=%.1f$, $\\beta=%g$', omega_fixed, beta_fixed), ...
    'FontSize', 9);

lgd1 = legend('Location', 'northwest', 'Box', 'off');
set(lgd1, 'FontName', 'Times New Roman', 'FontSize', 8);

format_line_bar(gca);
export_all(fig1, 'MinCycle_gt1_alpha_L_line');

%% ============================================================
%% 8. 分组柱状图：不同 alpha 下 T_min^(>1) 随 L 的变化
%% ============================================================
fig2 = figure('Color', 'w', 'Name', 'Minimum Nontrivial Cycle Length Bar Plot: alpha-L');
set(fig2, 'Units', 'inches', 'Position', [1, 1, 4.2, 2.8]);

bar(L_range, Y_alpha_line.', 'grouped');

xlabel('Precision $L$', 'FontSize', 9);
ylabel('$\log_2(T_{\min}^{(>1)})$', 'FontSize', 9);
title(sprintf('$LC\\circ TRI$: $\\omega=%.1f$, $\\beta=%g$', omega_fixed, beta_fixed), ...
    'FontSize', 9);

lgd2 = legend(make_alpha_labels(alpha_list), ...
    'Location', 'northwest', ...
    'Box', 'off');

set(lgd2, 'Interpreter', 'latex', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 8);

format_line_bar(gca);
export_all(fig2, 'MinCycle_gt1_alpha_L_bar');

%% ============================================================
%% 9. 折线图：不同 omega 下 T_min^(>1) 随 L 的变化
%% ============================================================
Y_omega_line = log2_safe(min_cycle_gt1_omega_L);

fig3 = figure('Color', 'w', 'Name', 'Minimum Nontrivial Cycle Length Line Plot: omega-L');
set(fig3, 'Units', 'inches', 'Position', [1, 1, 3.6, 2.8]);

hold on;

for k = 1:length(omega_list)
    plot(L_range, Y_omega_line(k,:), marker_list{k}, ...
        'LineWidth', 1.5, ...
        'MarkerSize', 4, ...
        'DisplayName', sprintf('$\\omega=%.1f$', omega_list(k)));
end

xlabel('Precision $L$', 'FontSize', 9);
ylabel('$\log_2(T_{\min}^{(>1)})$', 'FontSize', 9);
title(sprintf('$LC\\circ TRI$: $\\alpha=%g$, $\\beta=%g$', alpha_fixed, beta_fixed), ...
    'FontSize', 9);

lgd3 = legend('Location', 'northwest', 'Box', 'off');
set(lgd3, 'FontName', 'Times New Roman', 'FontSize', 8);

format_line_bar(gca);
export_all(fig3, 'MinCycle_gt1_omega_L_line');

%% ============================================================
%% 10. 分组柱状图：不同 omega 下 T_min^(>1) 随 L 的变化
%% ============================================================
fig4 = figure('Color', 'w', 'Name', 'Minimum Nontrivial Cycle Length Bar Plot: omega-L');
set(fig4, 'Units', 'inches', 'Position', [1, 1, 4.2, 2.8]);

bar(L_range, Y_omega_line.', 'grouped');

xlabel('Precision $L$', 'FontSize', 9);
ylabel('$\log_2(T_{\min}^{(>1)})$', 'FontSize', 9);
title(sprintf('$LC\\circ TRI$: $\\alpha=%g$, $\\beta=%g$', alpha_fixed, beta_fixed), ...
    'FontSize', 9);

lgd4 = legend(make_omega_labels(omega_list), ...
    'Location', 'northwest', ...
    'Box', 'off');

set(lgd4, 'Interpreter', 'latex', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 8);

format_line_bar(gca);
export_all(fig4, 'MinCycle_gt1_omega_L_bar');

%% ============================================================
%% 11. 指定精度下 alpha-omega 参数组合分组柱状图
%% ============================================================
Y_plane = log2_safe(min_cycle_gt1_alpha_omega);

fig5 = figure('Color', 'w', 'Name', 'Minimum Nontrivial Cycle Length Bar Plot: alpha-omega');
set(fig5, 'Units', 'inches', 'Position', [1, 1, 4.4, 3.0]);

bar(Y_plane.', 'grouped');

xlabel('$\alpha$', 'FontSize', 9);
ylabel('$\log_2(T_{\min}^{(>1)})$', 'FontSize', 9);
title(sprintf('$LC\\circ TRI$: Minimum Nontrivial Cycle Length at $L=%d$', L_selected), ...
    'FontSize', 9);

set(gca, 'XTick', 1:length(alpha_grid));
set(gca, 'XTickLabel', make_plain_labels(alpha_grid));

lgd5 = legend(make_omega_labels(omega_grid), ...
    'Location', 'northwest', ...
    'Box', 'off');

set(lgd5, 'Interpreter', 'latex', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 8);

format_line_bar(gca);
export_all(fig5, sprintf('MinCycle_gt1_alpha_omega_bar_L%d', L_selected));

fprintf('============================================================\n');
fprintf('分析完成！所有图片和 CSV 数据已保存到 fig 文件夹。\n');
fprintf('生成图片包括：\n');
fprintf('1. MinCycle_gt1_alpha_L_line\n');
fprintf('2. MinCycle_gt1_alpha_L_bar\n');
fprintf('3. MinCycle_gt1_omega_L_line\n');
fprintf('4. MinCycle_gt1_omega_L_bar\n');
fprintf('5. MinCycle_gt1_alpha_omega_bar_L%d\n', L_selected);
fprintf('============================================================\n');

%% ============================================================
%% 辅助函数 1：生成 LC o TRI 映射的 next map
%% ============================================================
function next_map = generate_lc_tri_next_map(m, alpha, beta, omega)

    % 状态从 0 到 m-1
    x = 0:m-1;

    % ---------- TRI 映射 ----------
    xn = double(x) / double(m);

    q = floor(omega .* xn + 0.5);

    tri_real = abs( ...
        (-1).^q .* ...
        2 .* (omega .* xn - q) ...
    );

    g = floor(double(m) .* tri_real);

    % 注意：
    % 这里不对 g 做截断，因为原始形式中 g 后面还会进入 LC 的 mod 运算。
    % 即使 g 超出 [0, m-1]，LC 映射仍会通过 mod 映射回有限状态空间。
    h = mod(alpha .* double(g) + beta, m);

    % 转换为 1-based 索引
    next_map = uint32(h + 1);

end

%% ============================================================
%% 辅助函数 2：计算排除周期 1 后的最短周期 T_min^(>1)
%% ============================================================
function min_cycle_gt1 = compute_min_cycle_gt1(next_map)

    m = length(next_map);

    visited = false(1, m);
    mark = zeros(1, m, 'uint32');
    pos = zeros(1, m, 'uint32');

    token = uint32(0);
    min_cycle_gt1 = inf;

    for start = 1:m

        if visited(start)
            continue;
        end

        token = token + 1;
        curr = uint32(start);
        path = zeros(1, m, 'uint32');
        step = uint32(0);

        while ~visited(curr) && mark(curr) ~= token
            step = step + 1;
            path(step) = curr;
            mark(curr) = token;
            pos(curr) = step;
            curr = next_map(curr);
        end

        % 如果 curr 在当前路径中出现，说明发现新的周期环
        if mark(curr) == token
            cycle_len = double(step - pos(curr) + 1);

            % 排除周期为 1 的不动点，只统计非平凡周期
            if cycle_len > 1
                min_cycle_gt1 = min(min_cycle_gt1, cycle_len);
            end
        end

        % 标记当前路径中的节点为已访问
        for k = 1:double(step)
            visited(path(k)) = true;
        end
    end

    % 如果该参数下只有不动点，没有周期长度大于 1 的周期环，则记为 NaN
    if isinf(min_cycle_gt1)
        min_cycle_gt1 = NaN;
    end

end

%% ============================================================
%% 辅助函数 3：安全 log2
%% ============================================================
function Y = log2_safe(X)

    Y = X;
    Y(X > 0) = log2(X(X > 0));
    Y(X <= 0) = NaN;

end

%% ============================================================
%% 辅助函数 4：折线图和柱状图统一格式
%% ============================================================
function format_line_bar(ax)

    ax.FontName = 'Times New Roman';
    ax.FontSize = 8;
    ax.LineWidth = 0.75;
    ax.Box = 'on';
    ax.TickDir = 'out';

    grid(ax, 'on');
    ax.GridLineStyle = '--';
    ax.GridAlpha = 0.15;

    try
        ax.YAxis.Exponent = 0;
        ax.XAxis.Exponent = 0;
    catch
    end

end

%% ============================================================
%% 辅助函数 5：统一导出 png / pdf / svg / fig
%% ============================================================
function export_all(fig_handle, filename)

    safe_filename = regexprep(filename, '[^\w-]', '_');
    base_path = fullfile('fig', safe_filename);

    set(fig_handle, 'PaperPositionMode', 'auto');

    % png
    try
        exportgraphics(fig_handle, [base_path, '.png'], ...
            'Resolution', 300, ...
            'BackgroundColor', 'white');
    catch
        print(fig_handle, [base_path, '.png'], '-dpng', '-r300');
    end

    % pdf
    try
        exportgraphics(fig_handle, [base_path, '.pdf'], ...
            'ContentType', 'vector');
    catch
        print(fig_handle, [base_path, '.pdf'], '-dpdf', '-painters');
    end

    % svg
    try
        print(fig_handle, '-dsvg', [base_path, '.svg']);
    catch
        warning('当前 MATLAB 版本可能不支持 SVG 导出。');
    end

    % fig
    savefig(fig_handle, [base_path, '.fig']);

end

%% ============================================================
%% 辅助函数 6：生成 alpha 图例
%% ============================================================
function labels = make_alpha_labels(alpha_list)

    labels = cell(1, length(alpha_list));

    for i = 1:length(alpha_list)
        labels{i} = sprintf('$\\alpha=%g$', alpha_list(i));
    end

end

%% ============================================================
%% 辅助函数 7：生成 omega 图例
%% ============================================================
function labels = make_omega_labels(omega_list)

    labels = cell(1, length(omega_list));

    for i = 1:length(omega_list)
        labels{i} = sprintf('$\\omega=%.1f$', omega_list(i));
    end

end

%% ============================================================
%% 辅助函数 8：生成普通坐标轴标签
%% ============================================================
function labels = make_plain_labels(value_list)

    labels = cell(1, length(value_list));

    for i = 1:length(value_list)
        labels{i} = sprintf('%g', value_list(i));
    end

end

%% ============================================================
%% 辅助函数 9：保存 alpha-L 数据
%% ============================================================
function save_csv_alpha_L(alpha_list, L_range, data, filename)

    fid = fopen(filename, 'w');

    fprintf(fid, 'alpha');

    for j = 1:length(L_range)
        fprintf(fid, ',L_%d', L_range(j));
    end

    fprintf(fid, '\n');

    for i = 1:length(alpha_list)
        fprintf(fid, '%g', alpha_list(i));

        for j = 1:length(L_range)
            fprintf(fid, ',%g', data(i,j));
        end

        fprintf(fid, '\n');
    end

    fclose(fid);

end

%% ============================================================
%% 辅助函数 10：保存 omega-L 数据
%% ============================================================
function save_csv_omega_L(omega_list, L_range, data, filename)

    fid = fopen(filename, 'w');

    fprintf(fid, 'omega');

    for j = 1:length(L_range)
        fprintf(fid, ',L_%d', L_range(j));
    end

    fprintf(fid, '\n');

    for i = 1:length(omega_list)
        fprintf(fid, '%g', omega_list(i));

        for j = 1:length(L_range)
            fprintf(fid, ',%g', data(i,j));
        end

        fprintf(fid, '\n');
    end

    fclose(fid);

end

%% ============================================================
%% 辅助函数 11：保存 alpha-omega 数据
%% ============================================================
function save_csv_alpha_omega(alpha_grid, omega_grid, data, filename)

    fid = fopen(filename, 'w');

    fprintf(fid, 'omega_alpha');

    for j = 1:length(alpha_grid)
        fprintf(fid, ',alpha_%g', alpha_grid(j));
    end

    fprintf(fid, '\n');

    for i = 1:length(omega_grid)
        fprintf(fid, '%g', omega_grid(i));

        for j = 1:length(alpha_grid)
            fprintf(fid, ',%g', data(i,j));
        end

        fprintf(fid, '\n');
    end

    fclose(fid);

end