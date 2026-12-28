clc; clear;
%% ---------------- 1. 参数设置 ----------------
L_range = 1:12;              % 精度范围（建议先到11，L=13时矩阵较大计算较慢）
alpha = 201;                 % f(x) 参数
beta  = 3;
omega = 200.5;               % g(x) 参数

% 初始化存储数组
% fg_map 数据
mean_cycle_fg = zeros(size(L_range));
ROE_mean_fg = zeros(size(L_range));
num_cycles_fg = zeros(size(L_range));

% g_map 数据
mean_cycle_g = zeros(size(L_range));
ROE_mean_g = zeros(size(L_range));
num_cycles_g = zeros(size(L_range));

% f_map 数据
mean_cycle_f = zeros(size(L_range));
ROE_mean_f = zeros(size(L_range));
num_cycles_f = zeros(size(L_range));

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

%% ---------------- 3. 绘图 ----------------
% 公共颜色设置
c_f = [0.8500 0.3250 0.0980]; % 橙色
c_g = [0 0.4470 0.7410];      % 蓝色
c_fg = [0.4660 0.6740 0.1880]; % 绿色

% 图 1: 平均周期长度对比
figure('Color', 'w', 'Name', 'Average Cycle Length Comparison');
plot(L_range, mean_cycle_f, '-^', 'Color', c_f, 'LineWidth', 1.5, 'DisplayName', 'LC'); hold on;
plot(L_range, mean_cycle_g, '-o', 'Color', c_g, 'LineWidth', 1.5, 'DisplayName', 'TRI');
plot(L_range, mean_cycle_fg, '-s', 'Color', c_fg, 'LineWidth', 1.5, 'DisplayName', '级联');
grid on; xlabel('精度 L'); ylabel('平均周期长度'); title('平均周期长度对比');
legend('Location', 'best');

% 图 2: ROE_mean 对比图
figure('Color', 'w', 'Name', 'Mean ROE Comparison');
plot(L_range, ROE_mean_f, '-^', 'Color', c_f, 'LineWidth', 1.5, 'DisplayName', 'LC'); hold on;
plot(L_range, ROE_mean_g, '-o', 'Color', c_g, 'LineWidth', 1.5, 'DisplayName', 'TRI');
plot(L_range, ROE_mean_fg, '-s', 'Color', c_fg, 'LineWidth', 1.5, 'DisplayName', '级联');
grid on; xlabel('精度 L'); ylabel('ROE\_mean (%)'); title('ROE\_mean 对比分析');
legend('Location', 'best');

% 图 3: 周期环数量对比
figure('Color', 'w', 'Name', 'Number of Cycles Comparison');
plot(L_range, num_cycles_f, '-^', 'Color', c_f, 'LineWidth', 1.5, 'DisplayName', 'LC'); hold on;
plot(L_range, num_cycles_g, '-o', 'Color', c_g, 'LineWidth', 1.5, 'DisplayName', 'TRI');
plot(L_range, num_cycles_fg, '-s', 'Color', c_fg, 'LineWidth', 1.5, 'DisplayName', '级联');
grid on; xlabel('精度 L'); ylabel('周期环数量'); title('周期环总数对比');
legend('Location', 'best');

fprintf('✅ 所有分析图表已生成，三曲线对比已更新。\n');

%% ---------------- 辅助函数 ----------------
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
        % 针对大精度的优化：使用逻辑数组标记当前路径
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