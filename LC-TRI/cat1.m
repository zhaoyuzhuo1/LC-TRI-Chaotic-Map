clc; clear;

%% 1. 参数设置
n_range = 1:12; % 精度范围 N = 2^1 到 2^10
p = 6;
q = 7;
results = cell(length(n_range), 1); 

fprintf('开始分析 Arnold Cat Map (p=6, q=7) 对数分布...\n');

%% 2. 核心计算循环
for i = 1:length(n_range)
    n = n_range(i);
    N = 2^n;
    % 使用逻辑矩阵记录访问状态，内存占用为 N^2 bit
    visited = false(N, N); 
    cycle_counts = containers.Map('KeyType', 'double', 'ValueType', 'double');
    
    fprintf('正在处理 n = %d (状态总数: 2^%d)...\n', n, 2*n);
    
    for x0 = 0 : (N - 1)
        for y0 = 0 : (N - 1)
            if visited(x0 + 1, y0 + 1)
                continue;
            end
            
            curr_x = x0;
            curr_y = y0;
            Tc = 0;
            
            % 直接寻找周期环（置换映射特性）
            while ~visited(curr_x + 1, curr_y + 1)
                visited(curr_x + 1, curr_y + 1) = true;
                Tc = Tc + 1;
                
                % Arnold Cat Map 线性映射逻辑
                % x' = (x + p*y) mod N
                % y' = (q*x + (1+pq)*y) mod N
                next_x = mod(curr_x + p * curr_y, N);
                next_y = mod(q * curr_x + (1 + p*q) * curr_y, N);
                
                curr_x = next_x;
                curr_y = next_y;
            end
            
            % 记录周期长度
            if Tc > 0
                if isKey(cycle_counts, Tc)
                    cycle_counts(Tc) = cycle_counts(Tc) + 1;
                else
                    cycle_counts(Tc) = 1;
                end
            end
        end
    end
    results{i} = cycle_counts;
end

%% 3. 准备绘图数据 (双重 Log2 处理)
% 提取所有出现的 log2(Tc)
all_log_Tc = [];
for i = 1:length(n_range)
    if ~isempty(results{i})
        keys = cell2mat(results{i}.keys);
        all_log_Tc = [all_log_Tc, log2(keys)];
    end
end
unique_log_Tc = sort(unique(all_log_Tc));

% 构建绘图矩阵 Z
% 行：unique_log_Tc, 列：n_range
Z = zeros(length(unique_log_Tc), length(n_range));

for j = 1:length(n_range)
    counts = results{j};
    keys = cell2mat(counts.keys);
    for k = 1:length(keys)
        Tc = keys(k);
        lTc = log2(Tc);
        % 浮点数容差查找
        row_idx = find(abs(unique_log_Tc - lTc) < 1e-10);
        % 对周期个数取 log2
        Z(row_idx, j) = log2(counts(Tc)); 
    end
end

%% 4. 绘制三维柱状图
figure('Color', 'w');
% bar3(Y轴数据, 矩阵)
b = bar3(unique_log_Tc, Z); 

% 修正 X 轴刻度显示为真实的 n
set(gca, 'XTick', 1:length(n_range), 'XTickLabel', n_range);

% 颜色美化
for k = 1:length(b)
    zdata = b(k).ZData;
    b(k).CData = zdata;
    b(k).FaceColor = 'interp';
end

xlabel('精度 n (N=2^n)');
ylabel('log_2(T_c) (周期长度)');
zlabel('log_2(N_{T_c, n}) (周期个数)');
title(['Arnold Cat Map 周期分布 (p=', num2str(p), ', q=', num2str(q), ') - 对数刻度']);
view(-135, 30);
grid on;