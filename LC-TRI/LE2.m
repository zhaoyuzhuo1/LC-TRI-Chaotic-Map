clc
clear
close all

L = 32;
m = 2^L;

alpha = 5;
beta  = 1;

omega_list = 1:0.02:20;     % 扫描参数
LE22 = zeros(size(omega_list));

N = 5000;                  % 迭代长度

% LC map
f_map = @(x) mod(alpha * double(x) + beta, m);

for k = 1:length(omega_list)

    omega = omega_list(k);

    % TRI map
    g_TRI = @(x) floor( m * abs( ...
                (-1).^floor(omega * double(x)/m + 0.5) .* ...
                2 .* (omega * double(x)/m - floor(omega * double(x)/m + 0.5)) ...
            ) );

    % 反向级联 g(f(x))
    gf_map = @(x) g_TRI(f_map(x));

    % 初始值
    x = 123456;
    y = x + 1;

    sumLE = 0;

    for i = 1:N

        x = gf_map(x);
        y = gf_map(y);

        d = abs(double(x) - double(y)) + eps;

        sumLE = sumLE + log(d);

    end

    LE22(k) = sumLE / N;

end

figure

plot(omega_list, LE22,'LineWidth',1.5)

hold on
yline(0,'r--')

xlabel('\omega')
ylabel('Lyapunov Exponent')

title('Lyapunov Spectrum of g(f(x))')

grid on
