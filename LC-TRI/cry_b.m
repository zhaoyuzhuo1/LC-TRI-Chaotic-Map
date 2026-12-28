clc; clear; close all;

%% ============================================================
%  LC-TRI beta finite-precision RoE analysis
%
%  Figures:
%  Fig. 1: beta-m RoE heatmap
%  Fig. 2: RoE boxplot over m = 1:16 for each beta
%  Fig. 3: beta-m-RoE 3D surface
%  Fig. 4: Q(beta) parameter quality curve
%
%  RoE = state-weighted average cycle length / 2^m
%% ============================================================

%% ---------------- 0. Global settings ----------------
set(groot,'defaultTextInterpreter','latex');
set(groot,'defaultLegendInterpreter','latex');
set(groot,'defaultAxesTickLabelInterpreter','latex');

save_dir = 'LC_TRI_beta_RoE_results';
if ~exist(save_dir, 'dir')
    mkdir(save_dir);
end

%% ---------------- 1. Parameters ----------------
alpha_fixed = 5;        % 固定 alpha
omega       = 3.5;      % 如果要对应原论文常用设置，可改成 200.5
beta_list   = 1:2:49;   % 扫描 beta，建议先取奇数
m_list      = 1:16;

lambda = 0.3;           % Q(beta) = mean(RoE) - lambda * var(RoE)

num_beta = length(beta_list);
num_m    = length(m_list);

RoE_mat  = zeros(num_m, num_beta);
Lbar_mat = zeros(num_m, num_beta);

%% ---------------- 2. Exact functional-graph enumeration ----------------
fprintf('Computing exact RoE of LC-TRI map with varying beta...\n');

for i = 1:num_m
    m = m_list(i);

    for j = 1:num_beta
        beta = beta_list(j);

        [RoE_mat(i,j), Lbar_mat(i,j)] = ...
            compute_lc_tri_roe_exact_beta(alpha_fixed, beta, omega, m);

        fprintf('m = %2d, beta = %2d, RoE = %.6f\n', ...
            m, beta, RoE_mat(i,j));
    end
end

%% ---------------- 3. Save numerical data ----------------
RoE_table = array2table(RoE_mat, ...
    'VariableNames', compose('beta_%d', beta_list), ...
    'RowNames', compose('m_%d', m_list));

writetable(RoE_table, fullfile(save_dir, 'LC_TRI_beta_RoE_matrix.csv'), ...
    'WriteRowNames', true);

mean_RoE   = mean(RoE_mat, 1);
median_RoE = median(RoE_mat, 1);
IQR_RoE    = iqr(RoE_mat, 1);
var_RoE    = var(RoE_mat, 1, 1);
Q_beta     = mean_RoE - lambda * var_RoE;

odd_beta_flag = mod(beta_list, 2) == 1;

stat_table = table(beta_list(:), mean_RoE(:), median_RoE(:), ...
    IQR_RoE(:), var_RoE(:), Q_beta(:), odd_beta_flag(:), ...
    'VariableNames', {'Beta','MeanRoE','MedianRoE','IQR','Variance','Q','OddBeta'});

stat_table = sortrows(stat_table, 'Q', 'descend');
writetable(stat_table, fullfile(save_dir, 'LC_TRI_beta_RoE_parameter_ranking.csv'));

disp('Top-ranked beta values:');
disp(stat_table(1:min(10,height(stat_table)),:));

%% ============================================================
% Fig. 1: 2D heatmap of measured RoE(beta,m)
%% ============================================================
fig1 = figure('Color','w');

imagesc(beta_list, m_list, RoE_mat);
set(gca, 'YDir', 'normal');

colormap(parula);
cb = colorbar;
cb.Label.String = 'Measured RoE';

xlabel('$\beta$', 'FontSize', 12);
ylabel('$m$', 'FontSize', 12);
title(['Exact RoE Map of LC-TRI Map, $\alpha=', num2str(alpha_fixed), '$'], ...
    'FontSize', 12);

set(gca, 'FontSize', 11, ...
    'LineWidth', 1.0, ...
    'Box', 'on', ...
    'XTick', beta_list, ...
    'YTick', m_list);

xtickangle(45);

exportgraphics(fig1, fullfile(save_dir, 'Fig1_LC_TRI_beta_RoE_heatmap.png'), ...
    'Resolution', 600);

exportgraphics(fig1, fullfile(save_dir, 'Fig1_LC_TRI_beta_RoE_heatmap.pdf'), ...
    'ContentType', 'vector');

%% ============================================================
% Fig. 2: Boxplot of RoE over m = 1:16 for each beta
%% ============================================================
fig2 = figure('Color','w');

boxplot(RoE_mat, ...
    'Labels', string(beta_list), ...
    'Symbol', 'o', ...
    'Whisker', 1.5);

xlabel('$\beta$', 'FontSize', 12);
ylabel('Measured RoE', 'FontSize', 12);
title(['RoE Distribution Across Precision Levels, $\alpha=', num2str(alpha_fixed), '$'], ...
    'FontSize', 12);

set(gca, 'FontSize', 11, ...
    'LineWidth', 1.0, ...
    'Box', 'on');

xtickangle(45);
grid on;

exportgraphics(fig2, fullfile(save_dir, 'Fig2_LC_TRI_beta_RoE_boxplot.png'), ...
    'Resolution', 600);

exportgraphics(fig2, fullfile(save_dir, 'Fig2_LC_TRI_beta_RoE_boxplot.pdf'), ...
    'ContentType', 'vector');

%% ============================================================
% Fig. 3: 3D phase surface of RoE(beta,m)
%% ============================================================
[Beta_grid, M_grid] = meshgrid(beta_list, m_list);

fig3 = figure('Color','w');

surf(Beta_grid, M_grid, RoE_mat, ...
    'EdgeColor', 'none', ...
    'FaceAlpha', 0.95);

colormap(parula);
cb = colorbar;
cb.Label.String = 'Measured RoE';

xlabel('$\beta$', 'FontSize', 12);
ylabel('$m$', 'FontSize', 12);
zlabel('Measured RoE', 'FontSize', 12);

title(['3D Phase Surface of LC-TRI RoE, $\alpha=', num2str(alpha_fixed), '$'], ...
    'FontSize', 12);

set(gca, 'FontSize', 11, ...
    'LineWidth', 1.0, ...
    'Box', 'on', ...
    'XTick', beta_list, ...
    'YTick', m_list);

view(45, 28);
grid on;

exportgraphics(fig3, fullfile(save_dir, 'Fig3_LC_TRI_beta_RoE_3D_surface.png'), ...
    'Resolution', 600);

exportgraphics(fig3, fullfile(save_dir, 'Fig3_LC_TRI_beta_RoE_3D_surface.pdf'), ...
    'ContentType', 'vector');

%% ============================================================
% Fig. 4: Q(beta) curve
%% ============================================================
fig4 = figure('Color','w');

plot(beta_list, Q_beta, '-o', ...
    'LineWidth', 1.5, ...
    'MarkerSize', 5);

xlabel('$\beta$', 'FontSize', 12);
ylabel('$Q(\beta)$', 'FontSize', 12);

title(['RoE-Guided Quality Function, $\alpha=', num2str(alpha_fixed), '$'], ...
    'FontSize', 12);

set(gca, 'FontSize', 11, ...
    'LineWidth', 1.0, ...
    'Box', 'on', ...
    'XTick', beta_list);

xtickangle(45);
grid on;

exportgraphics(fig4, fullfile(save_dir, 'Fig4_LC_TRI_Q_beta.png'), ...
    'Resolution', 600);

exportgraphics(fig4, fullfile(save_dir, 'Fig4_LC_TRI_Q_beta.pdf'), ...
    'ContentType', 'vector');

fprintf('\nAll beta-analysis figures and data have been saved to: %s\n', save_dir);

%% ============================================================
% Local function 1:
% Exact RoE calculation by full functional graph enumeration
%% ============================================================
function [RoE, Lbar] = compute_lc_tri_roe_exact_beta(alpha, beta, omega, m)

    N = 2^m;
    states = 0:N-1;

    next_state = zeros(N, 1);

    for idx = 1:N
        x = states(idx);

        % LC map:
        % u = (alpha * x + beta) mod 2^m
        u = mod(alpha * x + beta, N);

        % TRI map:
        y = tri_fixed_integer(u, omega, m);

        next_state(idx) = y + 1;
    end

    % cycle_len_for_state(i):
    % eventual cycle length reached from initial state i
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
            c_len = cycle_len_for_state(v);
        else
            c_len = path_len - pos(v) + 1;
        end

        for k = 1:path_len
            cycle_len_for_state(path(k)) = c_len;
        end
    end

    Lbar = mean(cycle_len_for_state);
    RoE  = Lbar / N;
end

%% ============================================================
% Local function 2:
% Fixed-point TRI map
%% ============================================================
function y = tri_fixed_integer(u, omega, m)

    N = 2^m;

    % This implementation assumes 2*omega is an integer.
    % omega = 3.5   -> theta = 7
    % omega = 200.5 -> theta = 401
    theta = round(2 * omega);

    if abs(theta - 2 * omega) > 1e-12
        error('This integer TRI implementation requires 2*omega to be an integer.');
    end

    q = floor((theta * u + N) / (2 * N));

    y = mod(abs(theta * u - 2 * q * N), N);
end