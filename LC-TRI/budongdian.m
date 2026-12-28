clc; clear; close all;

%% ===============================
% 参数设置
%% ===============================
m = 2^5;

alpha = 5;
beta  = 3;
omega = 3.5;

%% ===============================
% 映射定义
%% ===============================
f_map_func = @(x) mod(alpha * double(x) + beta, m);

g_map_func = @(x) floor( m * abs( ...
                (-1).^floor(omega * double(x)/m + 0.5) .* ...
                2 .* (omega * double(x)/m - floor(omega * double(x)/m + 0.5)) ...
            ) );

fg_map_func = @(x) f_map_func(g_map_func(x));

%% ===============================
% 枚举状态空间，计算不动点
%% ===============================
X = 0:m-1;

GX  = g_map_func(X);
FGX = fg_map_func(X);

fixed_idx = (FGX == X);

fixed_points = X(fixed_idx);
fixed_gx     = GX(fixed_idx);
fixed_fgx    = FGX(fixed_idx);

%% ===============================
% 输出结果
%% ===============================
fprintf('m = %d\n', m);
fprintf('状态空间大小 = %d\n', m);
fprintf('不动点数量 = %d\n\n', length(fixed_points));

if isempty(fixed_points)
    disp('没有找到不动点。');
else
    result_table = table(fixed_points(:), fixed_gx(:), fixed_fgx(:), ...
        'VariableNames', {'x', 'g_x', 'fg_x'});
    
    disp(result_table);
end

%% ===============================
% 可视化 fg(x) 与 y=x
%% ===============================
figure;
plot(X, FGX, 'o-', 'LineWidth', 1.2, 'MarkerSize', 5);
hold on;
plot(X, X, 'k--', 'LineWidth', 1.2);

xlabel('x');
ylabel('fg(x)');
title(['Fixed Points of fg(x), m = 2^6 = ', num2str(m)]);
legend('fg(x)', 'y = x', 'Location', 'best');
grid on;