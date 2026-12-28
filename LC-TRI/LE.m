clc
clear
close all

L = 32;
m = 2^L;

alpha = 5;
beta  = 1;

omega_list = 1:0.02:10;     % 扫描参数
LE1 = zeros(size(omega_list));

N = 50000;                  % 迭代长度

% LC map
f_map = @(x) mod(alpha * double(x) + beta, m);

for k = 1:length(omega_list)

    omega = omega_list(k);

    % TRI map
    g_TRI = @(x) floor( m * abs( ...
                (-1).^floor(omega * double(x)/m + 0.5) .* ...
                2 .* (omega * double(x)/m - floor(omega * double(x)/m + 0.5)) ...
            ) );

    fg_map = @(x) f_map(g_TRI(x));

    % 两个邻近初值
    x = 123456;
    y = x + 1;

    sumLE = 0;

    for i = 1:N

        x = fg_map(x);
        y = fg_map(y);

        d = abs(double(x) - double(y)) + eps;

        sumLE = sumLE + log(d);

    end

    LE1(k) = sumLE / N;

end

figure

plot(omega_list, LE1,'LineWidth',1.5)

xlabel('\omega')
ylabel('Lyapunov Exponent')

title('Lyapunov Exponent Spectrum')

grid on