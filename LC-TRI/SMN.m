clc; clear;

%% 参数设置
L = 5;                  % 位宽，可改为 8~20 等
m = 2^L;                % 模数
alpha = 5;              % 整数形式 α
beta  = 4;              % 整数形式 β

% 注意：α, β 在整数域下处理
X = zeros(1,m);
v = 0:m-1;

for n = 1:m
    %% 单一 LCG 映射
    % 将原来的级联或Tent映射替换为纯 LCG 映射
    fx = mod(alpha * v(n) + beta, m);  
    
    % 将结果存入数组，保持原有数据类型
    X(n) = uint64(fx);
    
    % (原有的 Tent 映射及级联代码已移除/省略，保持主逻辑清爽)
end

%% 生成结果表格
X = reshape(X, [], 1);
v = reshape(v, [], 1);
T = table(v, X);
% disp(T(1:10))           % 显示前10行验证

%% 保存为文件（可选）
writetable(T, 'smn1.csv');