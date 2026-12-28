clc; clear; close all;

%% ---------------- 0. 全局排版 ----------------
set(groot,'defaultTextInterpreter','latex');
set(groot,'defaultLegendInterpreter','latex');
set(groot,'defaultAxesTickLabelInterpreter','latex');

% 自动创建保存图片的文件夹
save_dir = 'fig';
if ~exist(save_dir, 'dir')
    mkdir(save_dir);
end

%% ---------------- 1. 参数设置 ----------------
n_range = 1:16;
alpha = 201;
beta  = 3;
omega = 200.5;
Tc_max = 2^26;

fprintf('开始计算 f_map, g_map, fg_map 的周期分布...\n');

%% ---------------- 2. 分别计算三个映射的周期分布 ----------------
[unique_Tc_f,  Z_f ] = get_cycle_distribution(n_range, alpha, beta, omega, 'f',  Tc_max);
[unique_Tc_g,  Z_g ] = get_cycle_distribution(n_range, alpha, beta, omega, 'g',  Tc_max);
[unique_Tc_fg, Z_fg] = get_cycle_distribution(n_range, alpha, beta, omega, 'fg', Tc_max);

%% ---------------- 3. 分别绘图并导出 ----------------
plot_cycle_bar3_beauty(unique_Tc_f,  Z_f,  n_range, Tc_max, 'f-map',  save_dir);
plot_cycle_bar3_beauty(unique_Tc_g,  Z_g,  n_range, Tc_max, 'g-map',  save_dir);
plot_cycle_bar3_beauty(unique_Tc_fg, Z_fg, n_range, Tc_max, 'fg-map', save_dir);

fprintf('\n绘图完成！所有图片已保存至 "%s" 文件夹下。\n', save_dir);

%% ============================================================
%% 局部函数1：计算映射周期分布
%% ============================================================
function [unique_Tc, Z] = get_cycle_distribution(n_range, alpha, beta, omega, map_type, Tc_max)

    results = cell(length(n_range), 1);

    for i = 1:length(n_range)

        n = n_range(i);
        m = 2^n;

        fprintf('  正在处理 %s, n = %d ...\n', map_type, n);

        next_state = zeros(m, 1);

        for x = 0:(m-1)

            switch map_type

                case 'f'
                    nxt = mod(alpha * x + beta, m);

                case 'g'
                    xn = double(x) / m;
                    term_idx = floor(omega * xn + 0.5);
                    g_x = floor(m * abs(((-1)^term_idx) * 2 * (omega * xn - term_idx)));
                    nxt = min(g_x, m-1);

                case 'fg'
                    xn = double(x) / m;
                    term_idx = floor(omega * xn + 0.5);
                    g_x = floor(m * abs(((-1)^term_idx) * 2 * (omega * xn - term_idx)));
                    nxt = mod(alpha * min(g_x, m-1) + beta, m);

            end

            next_state(x + 1) = nxt + 1;
        end

        state = zeros(m, 1);
        pos_in_path = zeros(m, 1);
        cycle_counts = containers.Map('KeyType', 'double', 'ValueType', 'double');

        for start_node = 1:m

            if state(start_node) ~= 0
                continue;
            end

            path = [];
            curr = start_node;

            while state(curr) == 0
                path = [path, curr];
                state(curr) = 1;
                pos_in_path(curr) = length(path);
                curr = next_state(curr);
            end

            if state(curr) == 1

                Tc = length(path) - pos_in_path(curr) + 1;

                if isKey(cycle_counts, Tc)
                    cycle_counts(Tc) = cycle_counts(Tc) + 1;
                else
                    cycle_counts(Tc) = 1;
                end
            end

            state(path) = 2;
        end

        results{i} = cycle_counts;
    end

    all_Tc = [];

    for i = 1:length(n_range)
        if ~isempty(results{i})
            keys_i = cell2mat(results{i}.keys);
            all_Tc = [all_Tc, keys_i(keys_i <= Tc_max)];
        end
    end

    unique_Tc = sort(unique(all_Tc));
    Z = zeros(length(unique_Tc), length(n_range));

    for j = 1:length(n_range)

        counts = results{j};

        for k = 1:length(unique_Tc)
            if isKey(counts, unique_Tc(k))
                Z(k, j) = counts(unique_Tc(k));
            end
        end

    end
end

%% ============================================================
%% 局部函数2：3D 柱状图绘制与导出
%% ============================================================
function plot_cycle_bar3_beauty(unique_Tc, Z, n_range, Tc_max, map_name, save_dir)

    Z_plot   = Z';
    x_labels = log2(unique_Tc);
    y_labels = n_range;

    % 字体大小：约为原来的一半
    tick_font_size  = 5;
    label_font_size = 6;

    % 屏幕预览尺寸
    fig_pos = [100, 100, 600, 500];
    fig = figure('Color', 'w', 'Position', fig_pos, 'Name', map_name);
    ax  = axes('Parent', fig);

    % 坐标轴区域
    set(ax, 'Position', [0.12 0.20 0.80 0.72]);

    bar_w = 0.6;
    b = bar3(ax, Z_plot, bar_w);

    % 配色
    num_x  = length(b);
    cmap_x = make_template_colormap(num_x);

    for k = 1:num_x
        b(k).FaceColor = cmap_x(k,:);
        b(k).FaceAlpha = 1.0;
    
        % 不要使用半透明边线，否则 painters 导出 PDF 时容易变浅或变白
        b(k).EdgeColor = [0.35 0.35 0.35];
        b(k).LineWidth = 0.05;
    
        if isprop(b(k),'EdgeAlpha')
            b(k).EdgeAlpha = 0.35;
        end
    end
    
    % Configure axis appearance
    set(ax,'Color','w', ...
           'FontName','Times New Roman', ...
           'FontSize',tick_font_size, ...
           'Box','off', ...
           'TickDir','out', ...
           'TickLength',[0.02 0.02]);
    
    ax.XDir = 'reverse';
    ax.YDir = 'normal';
    view(ax,[-37.5,30]);

    % 网格线设置
    ax.XColor = 'k';
    ax.YColor = 'k';
    ax.ZColor = 'k';

    grid(ax, 'on');
    ax.GridColor = [0.65 0.65 0.65];
    ax.GridAlpha = 0.5;

    % X 轴刻度设置
    if strcmp(map_name, 'f-map')

        target_x_vals = 1:2:ceil(max(x_labels));
        idx_x = [];

        for tv = target_x_vals
            [min_diff, best_idx] = min(abs(x_labels - tv));
            if min_diff < 0.5
                idx_x(end+1) = best_idx;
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

    set(ax, 'XTick', idx_x, ...
            'XTickLabel', arrayfun(@(x) sprintf('%.0f', x), x_labels(idx_x), 'UniformOutput', false), ...
            'YTick', idx_y, ...
            'YTickLabel', y_labels(idx_y), ...
            'ZTick', zticks, ...
            'FontSize', tick_font_size);

    % 坐标轴标签：x、y、z 统一跟随三维坐标轴
    hx = xlabel('$\log_2 T_c$', 'Interpreter', 'latex', 'FontSize', label_font_size);
    hy = ylabel('$m$',          'Interpreter', 'latex', 'FontSize', label_font_size);
    hz = zlabel('$N_{T_c,m}$',  'Interpreter', 'latex', 'FontSize', label_font_size);
    
    % x 轴标签轻微调整，保持与 x 轴方向一致
    pos_x = get(hx, 'Position');
    
    if strcmp(map_name, 'fg-map')
        pos_x(1) = pos_x(1) + 0.03;
        pos_x(2) = pos_x(2) - 0.02;
        pos_x(3) = pos_x(3) + 0.15 * max(zticks);
    else
        pos_x(1) = pos_x(1) + 0.05;
        pos_x(2) = pos_x(2) - 0.04;
        pos_x(3) = pos_x(3) + 0.02 * max(zticks);
    end
    
    set(hx, 'Position', pos_x, 'Clipping', 'off');

    drawnow;

    % ===== y 轴标签微调 =====
    pos_y = get(hy, 'Position');

    if strcmp(map_name, 'fg-map')
        pos_y(1) = pos_y(1) + 0.90;
        pos_y(3) = pos_y(3) + 0.2 * max(zticks);
    else
        pos_y(1) = pos_y(1) + 0.40;
        pos_y(3) = pos_y(3) + 0.08 * max(zticks);
    end

    set(hy, 'Position', pos_y, 'Clipping', 'off');

    % 内部三维坐标系比例
    pbaspect(ax, [1.2 1 0.8]);

    % 输出图片尺寸
    set(fig, 'WindowStyle', 'normal');
    set(fig, 'Units', 'inches');

    pos = fig.Position;
    fig.Position(3:4) = [2.8, 2.8 * pos(4) / pos(3)];

    set(fig, 'PaperPositionMode', 'auto');

    drawnow;

    % 文件名安全处理
    safe_filename = regexprep(map_name, '[^\w-]', '_');
    base_path = fullfile(save_dir, safe_filename);

    % 四格式批量导出
    exportgraphics(fig, [base_path, '.png'], 'Resolution', 300, 'BackgroundColor', 'white');
    exportgraphics(fig, [base_path, '.pdf'], 'ContentType', 'vector');
    print(fig, '-dsvg', [base_path, '.svg']);
    savefig(fig, [base_path, '.fig']);

end

%% ============================================================
%% 局部辅助函数1：配色
%% ============================================================
function cmap = make_template_colormap(N)

    base_colors = [
        43  46 128;
        56 198 244;
        119 164 106;
        246 127 32;
        127  20  22
    ] / 255;

    cmap = interp1( ...
        linspace(0,1,size(base_colors,1)), ...
        base_colors, ...
        linspace(0,1,N), ...
        'pchip');

end

%% ============================================================
%% 局部辅助函数2：Z 轴刻度
%% ============================================================
function ticks = get_nice_ticks(zmax)

    step = max(1, round(zmax/5));
    ticks = 0:step:ceil(zmax);

end

%% ============================================================
%% 局部辅助函数3：稀疏刻度
%% ============================================================
function idx = pick_sparse_ticks(N, max_show)

    idx = unique(round(linspace(1, N, min(N, max_show))));

end

