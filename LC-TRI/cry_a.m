clc; clear; close all;

%% ============================================================
%  LC-TRI finite-precision RoE analysis
%  Figures:
%  Fig. 1: alpha-m RoE heatmap
%  Fig. 2: RoE boxplot over m = 1:16 for each alpha
%  Fig. 3: alpha-m-RoE 3D surface
%  Fig. 4: Q(alpha) parameter quality curve
%% ============================================================

%% ---------------- 0. Global settings ----------------
set(groot,'defaultTextInterpreter','latex');
set(groot,'defaultLegendInterpreter','latex');
set(groot,'defaultAxesTickLabelInterpreter','latex');

save_dir = 'LC_TRI_RoE_results';
if ~exist(save_dir, 'dir')
    mkdir(save_dir);
end

%% ---------------- 1. Parameters ----------------
alpha_list = 3:2:49;
m_list     = 1:24;

zeta   = 3;
omega  = 3.5;      % 如果要和原文 omega=200.5 对齐，改成 200.5
lambda = 0.3;      % Q(alpha) = mean(RoE) - lambda * var(RoE)

num_alpha = length(alpha_list);
num_m     = length(m_list);

RoE_mat  = zeros(num_m, num_alpha);
Lbar_mat = zeros(num_m, num_alpha);

%% ---------------- 2. Exact functional-graph enumeration ----------------
fprintf('Computing exact RoE of LC-TRI map...\n');

for i = 1:num_m
    m = m_list(i);
    for j = 1:num_alpha
        alpha = alpha_list(j);

        [RoE_mat(i,j), Lbar_mat(i,j)] = compute_lc_tri_roe_exact(alpha, zeta, omega, m);

        fprintf('m = %2d, alpha = %2d, RoE = %.6f\n', ...
            m, alpha, RoE_mat(i,j));
    end
end

%% ---------------- 3. Save numerical data ----------------
RoE_table = array2table(RoE_mat, ...
    'VariableNames', compose('alpha_%d', alpha_list), ...
    'RowNames', compose('m_%d', m_list));
writetable(RoE_table, fullfile(save_dir, 'LC_TRI_RoE_matrix.csv'), ...
    'WriteRowNames', true);

mean_RoE   = mean(RoE_mat, 1);
median_RoE = median(RoE_mat, 1);
IQR_RoE    = iqr(RoE_mat, 1);
var_RoE    = var(RoE_mat, 1, 1);     % population variance
Q_alpha    = mean_RoE - lambda * var_RoE;

full_period_flag = mod(alpha_list, 4) == 1;

stat_table = table(alpha_list(:), mean_RoE(:), median_RoE(:), ...
    IQR_RoE(:), var_RoE(:), Q_alpha(:), full_period_flag(:), ...
    'VariableNames', {'Alpha','MeanRoE','MedianRoE','IQR','Variance','Q','Alpha_1_mod_4'});

stat_table = sortrows(stat_table, 'Q', 'descend');
writetable(stat_table, fullfile(save_dir, 'LC_TRI_RoE_parameter_ranking.csv'));

disp('Top-ranked alpha values:');
disp(stat_table(1:10,:));

%% ============================================================
% Fig. 1: 2D heatmap of measured RoE
%% ============================================================
fig1 = figure('Color','w');
imagesc(alpha_list, m_list, RoE_mat);
set(gca, 'YDir', 'normal');
colormap(parula);
cb = colorbar;
cb.Label.String = 'Measured RoE';

xlabel('$\alpha$', 'FontSize', 12);
ylabel('$m$', 'FontSize', 12);
title('Exact RoE Map of LC-TRI Map', 'FontSize', 12);

set(gca, 'FontSize', 11, ...
    'LineWidth', 1.0, ...
    'Box', 'on', ...
    'XTick', alpha_list, ...
    'YTick', m_list);

xtickangle(45);

exportgraphics(fig1, fullfile(save_dir, 'Fig1_LC_TRI_RoE_heatmap.png'), ...
    'Resolution', 600);
exportgraphics(fig1, fullfile(save_dir, 'Fig1_LC_TRI_RoE_heatmap.pdf'), ...
    'ContentType', 'vector');

%% ============================================================
% Fig. 2: Boxplot of RoE over m = 1:16 for each alpha
%% ============================================================
fig2 = figure('Color','w');

boxplot(RoE_mat, ...
    'Labels', string(alpha_list), ...
    'Symbol', 'o', ...
    'Whisker', 1.5);

xlabel('$\alpha$', 'FontSize', 12);
ylabel('Measured RoE', 'FontSize', 12);
title('RoE Distribution Across Precision Levels', 'FontSize', 12);

set(gca, 'FontSize', 11, ...
    'LineWidth', 1.0, ...
    'Box', 'on');

xtickangle(45);
grid on;

exportgraphics(fig2, fullfile(save_dir, 'Fig2_LC_TRI_RoE_boxplot.png'), ...
    'Resolution', 600);
exportgraphics(fig2, fullfile(save_dir, 'Fig2_LC_TRI_RoE_boxplot.pdf'), ...
    'ContentType', 'vector');

%% ============================================================
% Fig. 3: 3D phase surface of RoE(alpha,m)
%% ============================================================
[Alpha_grid, M_grid] = meshgrid(alpha_list, m_list);

fig3 = figure('Color','w');
surf(Alpha_grid, M_grid, RoE_mat, ...
    'EdgeColor', 'none', ...
    'FaceAlpha', 0.95);

colormap(parula);
cb = colorbar;
cb.Label.String = 'Measured RoE';

xlabel('$\alpha$', 'FontSize', 12);
ylabel('$m$', 'FontSize', 12);
zlabel('Measured RoE', 'FontSize', 12);
title('3D Phase Surface of LC-TRI RoE', 'FontSize', 12);

set(gca, 'FontSize', 11, ...
    'LineWidth', 1.0, ...
    'Box', 'on', ...
    'XTick', alpha_list, ...
    'YTick', m_list);

view(45, 28);
grid on;

exportgraphics(fig3, fullfile(save_dir, 'Fig3_LC_TRI_RoE_3D_surface.png'), ...
    'Resolution', 600);
exportgraphics(fig3, fullfile(save_dir, 'Fig3_LC_TRI_RoE_3D_surface.pdf'), ...
    'ContentType', 'vector');

%% ============================================================
% Fig. 4: Q(alpha) curve
%% ============================================================
fig4 = figure('Color','w');

plot(alpha_list, Q_alpha, '-o', ...
    'LineWidth', 1.5, ...
    'MarkerSize', 5);

xlabel('$\alpha$', 'FontSize', 12);
ylabel('$Q(\alpha)$', 'FontSize', 12);
title('RoE-Guided Parameter Quality Function', 'FontSize', 12);

set(gca, 'FontSize', 11, ...
    'LineWidth', 1.0, ...
    'Box', 'on', ...
    'XTick', alpha_list);

xtickangle(45);
grid on;

exportgraphics(fig4, fullfile(save_dir, 'Fig4_LC_TRI_Q_alpha.png'), ...
    'Resolution', 600);
exportgraphics(fig4, fullfile(save_dir, 'Fig4_LC_TRI_Q_alpha.pdf'), ...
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