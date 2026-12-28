clc; clear; close all;

%% ============================================================
%  LC-TRI finite-precision RoE analysis over omega
%  Figures:
%  Fig. 1: omega-m RoE heatmap
%  Fig. 2: RoE boxplot over m = 1:16 for each omega
%  Fig. 3: omega-m-RoE 3D surface
%  Fig. 4: Q(omega) parameter quality curve
%% ============================================================

%% ---------------- 0. Global settings ----------------
set(groot,'defaultTextInterpreter','latex');
set(groot,'defaultLegendInterpreter','latex');
set(groot,'defaultAxesTickLabelInterpreter','latex');

save_dir = 'LC_TRI_RoE_omega_results';
if ~exist(save_dir, 'dir')
    mkdir(save_dir);
end

%% ---------------- 1. Parameters ----------------
alpha = 201;        % fixed alpha
zeta  = 3;

% 注意：当前整数 TRI 实现要求 2*omega 是整数
% 因此推荐使用 0.5 间隔或者整数/半整数 omega
% 例如：omega = 1.5, 3.5, 5.5, ..., 200.5
omega_list = 0.5:1:200.5;

m_list = 1:16;

lambda = 0.3;      % Q(omega) = mean(RoE) - lambda * var(RoE)

num_omega = length(omega_list);
num_m     = length(m_list);

RoE_mat  = zeros(num_m, num_omega);
Lbar_mat = zeros(num_m, num_omega);

%% ---------------- 2. Exact functional-graph enumeration ----------------
fprintf('Computing exact RoE of LC-TRI map over omega...\n');

for i = 1:num_m
    m = m_list(i);

    for j = 1:num_omega
        omega = omega_list(j);

        [RoE_mat(i,j), Lbar_mat(i,j)] = compute_lc_tri_roe_exact(alpha, zeta, omega, m);

        fprintf('m = %2d, omega = %7.2f, RoE = %.6f\n', ...
            m, omega, RoE_mat(i,j));
    end
end

%% ---------------- 3. Save numerical data ----------------
omega_var_names = compose('omega_%s', strrep(string(omega_list), '.', 'p'));

RoE_table = array2table(RoE_mat, ...
    'VariableNames', omega_var_names, ...
    'RowNames', compose('m_%d', m_list));

writetable(RoE_table, fullfile(save_dir, 'LC_TRI_RoE_omega_matrix.csv'), ...
    'WriteRowNames', true);

Lbar_table = array2table(Lbar_mat, ...
    'VariableNames', omega_var_names, ...
    'RowNames', compose('m_%d', m_list));

writetable(Lbar_table, fullfile(save_dir, 'LC_TRI_Lbar_omega_matrix.csv'), ...
    'WriteRowNames', true);

mean_RoE   = mean(RoE_mat, 1);
median_RoE = median(RoE_mat, 1);
IQR_RoE    = iqr(RoE_mat, 1);
var_RoE    = var(RoE_mat, 1, 1);     % population variance
Q_omega    = mean_RoE - lambda * var_RoE;

theta_list = round(2 * omega_list);
two_omega_integer_flag = abs(theta_list - 2 * omega_list) < 1e-12;

stat_table = table(omega_list(:), theta_list(:), mean_RoE(:), median_RoE(:), ...
    IQR_RoE(:), var_RoE(:), Q_omega(:), two_omega_integer_flag(:), ...
    'VariableNames', {'Omega','Theta_2omega','MeanRoE','MedianRoE', ...
    'IQR','Variance','Q','TwoOmega_Integer'});

stat_table = sortrows(stat_table, 'Q', 'descend');
writetable(stat_table, fullfile(save_dir, 'LC_TRI_RoE_omega_ranking.csv'));

disp('Top-ranked omega values:');
disp(stat_table(1:10,:));

%% ---------------- 4. X-axis tick control ----------------
% omega 数量较多时，不显示全部横坐标，避免图像过挤
tick_step = max(1, ceil(num_omega / 20));
omega_tick_idx = 1:tick_step:num_omega;
omega_xticks   = omega_list(omega_tick_idx);

%% ============================================================
% Fig. 1: 2D heatmap of measured RoE
%% ============================================================
fig1 = figure('Color','w');

imagesc(omega_list, m_list, RoE_mat);
set(gca, 'YDir', 'normal');

colormap(parula);
cb = colorbar;
cb.Label.String = 'Measured RoE';

xlabel('$\omega$', 'FontSize', 12);
ylabel('$m$', 'FontSize', 12);
title('Exact RoE Map of LC-TRI Map over $\omega$', 'FontSize', 12);

set(gca, 'FontSize', 11, ...
    'LineWidth', 1.0, ...
    'Box', 'on', ...
    'XTick', omega_xticks, ...
    'YTick', m_list);

xtickangle(45);

exportgraphics(fig1, fullfile(save_dir, 'Fig1_LC_TRI_RoE_omega_heatmap.png'), ...
    'Resolution', 600);
exportgraphics(fig1, fullfile(save_dir, 'Fig1_LC_TRI_RoE_omega_heatmap.pdf'), ...
    'ContentType', 'vector');

%% ============================================================
% Fig. 2: Boxplot of RoE over m = 1:16 for each omega
%% ============================================================
fig2 = figure('Color','w');

empty_labels = repmat({''}, 1, num_omega);

boxplot(RoE_mat, ...
    'Labels', empty_labels, ...
    'Symbol', 'o', ...
    'Whisker', 1.5);

xlabel('$\omega$', 'FontSize', 12);
ylabel('Measured RoE', 'FontSize', 12);
title('RoE Distribution Across Precision Levels', 'FontSize', 12);

set(gca, 'FontSize', 11, ...
    'LineWidth', 1.0, ...
    'Box', 'on', ...
    'XTick', omega_tick_idx, ...
    'XTickLabel', string(omega_xticks));

xtickangle(45);
grid on;

exportgraphics(fig2, fullfile(save_dir, 'Fig2_LC_TRI_RoE_omega_boxplot.png'), ...
    'Resolution', 600);
exportgraphics(fig2, fullfile(save_dir, 'Fig2_LC_TRI_RoE_omega_boxplot.pdf'), ...
    'ContentType', 'vector');

%% ============================================================
% Fig. 3: 3D phase surface of RoE(omega,m)
%% ============================================================
[Omega_grid, M_grid] = meshgrid(omega_list, m_list);

fig3 = figure('Color','w');

surf(Omega_grid, M_grid, RoE_mat, ...
    'EdgeColor', 'none', ...
    'FaceAlpha', 0.95);

colormap(parula);
cb = colorbar;
cb.Label.String = 'Measured RoE';

xlabel('$\omega$', 'FontSize', 12);
ylabel('$m$', 'FontSize', 12);
zlabel('Measured RoE', 'FontSize', 12);
title('3D Phase Surface of LC-TRI RoE over $\omega$', 'FontSize', 12);

set(gca, 'FontSize', 11, ...
    'LineWidth', 1.0, ...
    'Box', 'on', ...
    'XTick', omega_xticks, ...
    'YTick', m_list);

view(45, 28);
grid on;

exportgraphics(fig3, fullfile(save_dir, 'Fig3_LC_TRI_RoE_omega_3D_surface.png'), ...
    'Resolution', 600);
exportgraphics(fig3, fullfile(save_dir, 'Fig3_LC_TRI_RoE_omega_3D_surface.pdf'), ...
    'ContentType', 'vector');

%% ============================================================
% Fig. 4: Q(omega) curve
%% ============================================================
fig4 = figure('Color','w');

plot(omega_list, Q_omega, '-o', ...
    'LineWidth', 1.5, ...
    'MarkerSize', 4);

xlabel('$\omega$', 'FontSize', 12);
ylabel('$Q(\omega)$', 'FontSize', 12);
title('RoE-Guided Parameter Quality Function over $\omega$', 'FontSize', 12);

set(gca, 'FontSize', 11, ...
    'LineWidth', 1.0, ...
    'Box', 'on', ...
    'XTick', omega_xticks);

xtickangle(45);
grid on;

exportgraphics(fig4, fullfile(save_dir, 'Fig4_LC_TRI_Q_omega.png'), ...
    'Resolution', 600);
exportgraphics(fig4, fullfile(save_dir, 'Fig4_LC_TRI_Q_omega.pdf'), ...
    'ContentType', 'vector');

fprintf('\nAll figures and data have been saved to: %s\n', save_dir);

%% ============================================================
% Local function 1:
% Exact RoE calculation by full functional graph enumeration
%% ============================================================
function [RoE, Lbar] = compute_lc_tri_roe_exact(alpha, zeta, omega, m)

    N = 2^m;
    states = 0:N-1;

    next_state = zeros(N, 1);

    for idx = 1:N
        x = states(idx);

        % LC map:
        % u = (alpha * x + zeta) mod 2^m
        u = mod(alpha * x + zeta, N);

        % TRI map:
        y = tri_fixed_integer(u, omega, m);

        next_state(idx) = y + 1;   % MATLAB index: state y corresponds to y+1
    end

    % cycle_len_for_state(i):
    % the eventual cycle length reached from initial state i
    cycle_len_for_state = zeros(N, 1);

    mark = zeros(N, 1);
    pos  = zeros(N, 1);
    run_id = 0;

    for start = 1:N

        if cycle_len_for_state(start) ~= 0
            continue;
        end

        run_id = run_id + 1;
        path = zeros(N, 1);
        path_len = 0;

        v = start;

        while cycle_len_for_state(v) == 0 && mark(v) ~= run_id
            path_len = path_len + 1;
            path(path_len) = v;

            mark(v) = run_id;
            pos(v)  = path_len;

            v = next_state(v);
        end

        if cycle_len_for_state(v) ~= 0
            % This path enters a previously processed component
            c_len = cycle_len_for_state(v);
        else
            % A new cycle is found in the current path
            c_len = path_len - pos(v) + 1;
        end

        % Every node in this path eventually reaches a cycle with length c_len
        for k = 1:path_len
            cycle_len_for_state(path(k)) = c_len;
        end
    end

    % State-weighted average cycle length
    Lbar = mean(cycle_len_for_state);

    % RoE = average cycle length / state-space size
    RoE = Lbar / N;
end

%% ============================================================
% Local function 2:
% Fixed-point TRI map
%% ============================================================
function y = tri_fixed_integer(u, omega, m)

    N = 2^m;

    % This implementation assumes 2*omega is an integer.
    % For omega = 3.5, theta = 7.
    % For omega = 200.5, theta = 401.
    theta = round(2 * omega);

    if abs(theta - 2 * omega) > 1e-12
        error('This integer TRI implementation requires 2*omega to be an integer.');
    end

    % Integer triangular-wave folding:
    % q = floor((theta*u + 2^m) / 2^(m+1))
    q = floor((theta * u + N) / (2 * N));

    % y = |theta*u - 2*q*2^m| mod 2^m
    y = mod(abs(theta * u - 2 * q * N), N);
end