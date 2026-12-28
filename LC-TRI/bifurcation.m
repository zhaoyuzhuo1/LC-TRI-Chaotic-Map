clc
clear
close all

L = 32;
m = 2^L;

alpha = 5;
beta  = 1;

omega_list = 1:0.1:10;

N = 2000;        
trans = 150;

% LC map
f_map = @(x) mod(alpha * double(x) + beta, m);

%% 数据存储
omega_all_fg = [];
x_all_fg = [];

omega_all_gf = [];
x_all_gf = [];

%% =====================
%% 正向级联 f(g(x))
%% =====================

for k = 1:length(omega_list)

    omega = omega_list(k);

    g_TRI = @(x) floor( m * abs( ...
        (-1).^floor(omega * double(x)/m + 0.5) .* ...
        2 .* (omega * double(x)/m - floor(omega * double(x)/m + 0.5)) ...
        ));

    fg_map = @(x) f_map(g_TRI(x));

    x = 123456;

    for i = 1:N

        x = fg_map(x);

        if i > trans
            omega_all_fg = [omega_all_fg omega];
            x_all_fg = [x_all_fg x/m];
        end

    end
end


%% =====================
%% 反向级联 g(f(x))
%% =====================

for k = 1:length(omega_list)

    omega = omega_list(k);

    g_TRI = @(x) floor( m * abs( ...
        (-1).^floor(omega * double(x)/m + 0.5) .* ...
        2 .* (omega * double(x)/m - floor(omega * double(x)/m + 0.5)) ...
        ));

    gf_map = @(x) g_TRI(f_map(x));

    x = 123456;

    for i = 1:N

        x = gf_map(x);

        if i > trans
            omega_all_gf = [omega_all_gf omega];
            x_all_gf = [x_all_gf x/m];
        end

    end
end

%% =====================
%% 一次性画图
%% =====================

figure
tiledlayout(2,1)

nexttile
plot(omega_all_fg, x_all_fg,'.','MarkerSize',1)
xlabel('\omega')
ylabel('x_n')
title('Bifurcation Diagram: f(g(x))')
grid on

nexttile
plot(omega_all_gf, x_all_gf,'.','MarkerSize',1)
xlabel('\omega')
ylabel('x_n')
title('Bifurcation Diagram: g(f(x))')
grid on