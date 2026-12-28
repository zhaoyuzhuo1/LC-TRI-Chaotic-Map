clc; clear;
%% ---------------- 参数设置 ----------------
L = 16;                      % 位宽
m = 2^L;                     % 状态空间大小
alpha = 5;                   % f(x) 参数
beta  = 3;
omega = 3.5;                 % g(x) 参数
mu    = 3.99;                % logistic 控制参数
num_samples = 500000;         % 用于计算信息熵的迭代步数

excel_file = 'cycle_analysis_with_entropy.xlsx';

%% ---------------- 映射定义 ----------------
f_map = @(x) mod(alpha * double(x) + beta, m);
g_map = @(x) floor( m * abs( ...
                (-1).^floor(omega * double(x)/m + 0.5) .* ...
                2 .* (omega * double(x)/m - floor(omega * double(x)/m + 0.5)) ...
            ) );
h_map = @(x) floor( mu * double(x) .* ( 1 - double(x)/m ) );
Tent_map_func = @(x) Tent_map(x, m); 

% ---- 复合映射 ----
fg_map = @(x) f_map(g_map(x));
gf_map = @(x) g_map(f_map(x));

%% ---------------- 映射列表 ----------------
map_list = {
    'LC',       @(x) f_map(x);
    'TRI',      @(x) g_map(x);
    'Tent',     @(x) Tent_map_func(x);
    'LC_TRI',   @(x) fg_map(x);
    'TRI_LC',   @(x) gf_map(x);
    'Logistic', @(x) h_map(x);
};

%% ---------------- 主循环 ----------------
% 包含：映射类型、平均周期、平均轨道、周期环数、平均RoE、信息熵
results = cell(size(map_list,1)+1, 6);  
results(1,:) = {'映射类型', '平均周期长度', '平均轨道长度', '周期环数量', '平均RoE (%)', '信息熵 (bit)'};

for i = 1:size(map_list,1)
    name = map_list{i,1};
    map_func = map_list{i,2};
    fprintf('正在分析 %s ...\n', name);
    
    % 1. 遍历统计周期与暂态
    transient_all = zeros(1,m);
    cycle_all = zeros(1,m);
    for x0 = 0:m-1
        [TL, PL] = get_transient_and_cycle(x0, map_func, m);
        transient_all(x0+1) = TL;
        cycle_all(x0+1) = PL;
    end
    
    % 2. 计算信息熵 (基于长序列演化)
    seq = zeros(1, num_samples);
    curr = floor(m/3); % 选一个初始值
    for k = 1:num_samples
        curr = map_func(curr);
        seq(k) = curr;
    end
    % 统计频率计算熵
    [counts, ~] = groupcounts(seq'); 
    probs = counts / sum(counts);
    entropy_val = -sum(probs .* log2(probs));
    
    % 3. 指标计算（保留1位小数）
    mean_p     = round(mean(cycle_all), 1);                   
    Track_mean = round(mean(cycle_all + transient_all), 1); 
    [count_p, ~] = count_cycles(m, map_func);
    RoE_mean   = round(mean((transient_all + cycle_all) / m * 100), 1); 
    entropy_val = round(entropy_val, 1);
    
    % 4. 写入结果
    results{i+1,1} = name;
    results{i+1,2} = mean_p;
    results{i+1,3} = Track_mean;
    results{i+1,4} = count_p;
    results{i+1,5} = RoE_mean;
    results{i+1,6} = entropy_val;
end

%% ---------------- 写入 Excel ----------------
writecell(results, excel_file);
fprintf('✅ 包含信息熵的统计表已生成：%s\n', excel_file);