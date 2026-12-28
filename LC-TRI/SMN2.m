clc; clear;

%% 参数设置
L = 6;                  % 位宽，可改为 8~20 等
m = 2^L;                % 模数
omega = 3.5;            % ROE Tent 参数

alpha = 5;              % 整数形式 alpha
beta  = 3;              % 整数形式 beta

v = (0:m-1)';           % 状态空间列向量

%% 预分配
X_f  = zeros(m,1);      % f_map 输出
X_g  = zeros(m,1);      % g_map 输出
X_fg = zeros(m,1);      % fg_map = f(g(x)) 输出

%% 主循环
for n = 1:m
    x = v(n);

    %% 1) f_map = mod(alpha*x + beta, m)
    fx = mod(alpha * x + beta, m);
    X_f(n) = fx;

    %% 2) g_map
    xn = double(x) / m;
    term = floor(omega * xn + 0.5);
    Tval = abs((-1)^term * 2 * (omega * xn - term));
    gx = floor(m * Tval);

    % 防止 gx = m
    if gx >= m
        gx = m - 1;
    end
    X_g(n) = gx;

    %% 3) fg_map = f(g(x))
    fgx = mod(alpha * gx + beta, m);
    X_fg(n) = fgx;
end

%% 生成三个表格
T_f  = table(v, X_f,  'VariableNames', {'x', 'f_map'});
T_g  = table(v, X_g,  'VariableNames', {'x', 'g_map'});
T_fg = table(v, X_fg, 'VariableNames', {'x', 'fg_map'});

%% 显示前10行检查
disp('f_map 前10行：');
disp(T_f(1:min(10,m), :));

disp('g_map 前10行：');
disp(T_g(1:min(10,m), :));

disp('fg_map 前10行：');
disp(T_fg(1:min(10,m), :));

%% 保存为 CSV 文件
writetable(T_f,  'f_map_table.csv');
writetable(T_g,  'g_map_table.csv');
writetable(T_fg, 'fg_map_table.csv');

fprintf('三个表格已保存：\n');
fprintf('  f_map_table.csv\n');
fprintf('  g_map_table.csv\n');
fprintf('  fg_map_table.csv\n');