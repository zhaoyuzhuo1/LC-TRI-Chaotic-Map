clc;
clear;
close all;

%% ============================================================
%  LC-TRI RoE boxplot versus zeta
%
%  Fixed parameters:
%    alpha = 21
%    omega = 200.5
%    zeta  = 1:39
%    m     = 1:24 bits
%
%  Input file:
%    lc_tri_roe_alpha21_omega200_5_zeta1_39_m1_24.csv
%
%  The script supports common CSV layouts:
%    1) Long format: columns contain zeta, m/precision, and RoE;
%    2) 24-by-39 matrix: rows are m=1:24, columns are zeta=1:39;
%    3) 39-by-24 matrix: rows are zeta=1:39, columns are m=1:24;
%    4) A matrix with an additional first row/column used as labels.
%
%  MATLAB R2020b or later is recommended because boxchart is used.
%% ============================================================

%% ---------------- 0. Global graphics settings ----------------
set(groot, 'defaultTextInterpreter', 'latex');
set(groot, 'defaultLegendInterpreter', 'latex');
set(groot, 'defaultAxesTickLabelInterpreter', 'latex');

%% ---------------- 1. Parameters and files ----------------
alpha = 201;
omega = 200.5;
zeta_expected = 1:20;
m_expected = 1:24;

csv_file = 'lc_tri_roe_alpha201_omega200_5_zeta1_19_m1_24.csv';
output_prefix = 'LC_TRI_RoE_alpha21_omega200_5_zeta1_19_m1_24';

if ~isfile(csv_file)
    error(['Input CSV file was not found: %s\n' ...
           'Place this script and the CSV file in the same folder, ' ...
           'or replace csv_file with the full path.'], csv_file);
end

%% ---------------- 2. Read and normalize data ----------------
T = readtable(csv_file, 'VariableNamingRule', 'preserve');
[zeta_data, m_data, roe_data] = normalize_roe_table(T, zeta_expected, m_expected);

% Remove invalid rows and sort by zeta and precision.
valid = isfinite(zeta_data) & isfinite(m_data) & isfinite(roe_data);
zeta_data = zeta_data(valid);
m_data = m_data(valid);
roe_data = roe_data(valid);

[zeta_m_pair, order] = sortrows([zeta_data, m_data], [1, 2]);
zeta_data = zeta_m_pair(:, 1);
m_data = zeta_m_pair(:, 2);
roe_data = roe_data(order);

% Basic validation.
actual_zeta = unique(zeta_data(:)).';
if ~all(ismember(zeta_expected, actual_zeta))
    missing_zeta = zeta_expected(~ismember(zeta_expected, actual_zeta));
    warning('Missing zeta values in the CSV file: %s', mat2str(missing_zeta));
end

counts_per_zeta = arrayfun(@(z) sum(zeta_data == z), zeta_expected);
if any(counts_per_zeta ~= numel(m_expected))
    warning(['The expected number of samples is %d per zeta, but the actual ' ...
             'counts are not all equal to %d.'], numel(m_expected), numel(m_expected));
end

%% ---------------- 3. Per-zeta statistics ----------------
mean_roe   = nan(size(zeta_expected));
median_roe = nan(size(zeta_expected));
q1_roe     = nan(size(zeta_expected));
q3_roe     = nan(size(zeta_expected));
iqr_roe    = nan(size(zeta_expected));
std_roe    = nan(size(zeta_expected));
min_roe    = nan(size(zeta_expected));
max_roe    = nan(size(zeta_expected));

for k = 1:numel(zeta_expected)
    z = zeta_expected(k);
    values = roe_data(zeta_data == z);
    values = values(isfinite(values));

    if isempty(values)
        continue;
    end

    mean_roe(k)   = mean(values);
    median_roe(k) = median(values);
    q1_roe(k)     = percentile_linear(values, 25);
    q3_roe(k)     = percentile_linear(values, 75);
    iqr_roe(k)    = q3_roe(k) - q1_roe(k);
    std_roe(k)    = std(values, 0);
    min_roe(k)    = min(values);
    max_roe(k)    = max(values);
end

is_odd_zeta  = mod(zeta_data, 2) == 1;
is_even_zeta = ~is_odd_zeta;
odd_positions  = zeta_expected(mod(zeta_expected, 2) == 1);
even_positions = zeta_expected(mod(zeta_expected, 2) == 0);

odd_index  = mod(zeta_expected, 2) == 1;
even_index = mod(zeta_expected, 2) == 0;

% Plot only zeta = 1:19 without changing the original statistical analysis.
zeta_plot = 1:20;
plot_data_index = ismember(zeta_data, zeta_plot);
odd_plot_index  = plot_data_index & is_odd_zeta;
even_plot_index = plot_data_index & is_even_zeta;

odd_plot_positions  = zeta_plot(mod(zeta_plot, 2) == 1);
even_plot_positions = zeta_plot(mod(zeta_plot, 2) == 0);

odd_mean_index  = ismember(zeta_expected, odd_plot_positions);
even_mean_index = ismember(zeta_expected, even_plot_positions);

%% ---------------- 4. Draw interleaved boxplots ----------------
fig = figure('Color', 'w', 'Units', 'pixels', 'Position', [100, 100, 1800, 760]);
ax = axes(fig);
hold(ax, 'on');

% Use 30% of the adjacent zeta spacing as the box width.
% For zeta = 1:20, the spacing is 1, so BoxWidth = 0.30.
box_width_ratio = 0.30;
box_width = box_width_ratio * min(diff(zeta_plot));

% Each zeta position contains exactly one box. Odd and even zeta values are
% drawn by separate calls only to control their appearance and legend.
b_odd = boxchart(ax, zeta_data(odd_plot_index), roe_data(odd_plot_index), ...
    'BoxFaceColor', [0.20, 0.45, 0.75], ...
    'BoxFaceAlpha', 0.42, ...
    'BoxWidth', box_width, ...
    'MarkerStyle', 'o', ...
    'WhiskerLineColor', [0.20, 0.20, 0.20]);

b_even = boxchart(ax, zeta_data(even_plot_index), roe_data(even_plot_index), ...
    'BoxFaceColor', [0.85, 0.40, 0.18], ...
    'BoxFaceAlpha', 0.42, ...
    'BoxWidth', box_width, ...
    'MarkerStyle', 'o', ...
    'WhiskerLineColor', [0.20, 0.20, 0.20]);

% Mean trends: connect only positions of the same parity.
p_mean_odd = plot(ax, odd_plot_positions, mean_roe(odd_mean_index), '-o', ...
    'LineWidth', 1.8, 'MarkerSize', 5.5, ...
    'MarkerFaceColor', [0.20, 0.45, 0.75], ...
    'Color', [0.10, 0.30, 0.62]);

p_mean_even = plot(ax, even_plot_positions, mean_roe(even_mean_index), '-o', ...
    'LineWidth', 1.8, 'MarkerSize', 5.5, ...
    'MarkerFaceColor', [0.85, 0.40, 0.18], ...
    'Color', [0.70, 0.25, 0.08]);

% Median trends: connect only positions of the same parity.
p_median_odd = plot(ax, odd_plot_positions, median_roe(odd_mean_index), '--s', ...
    'LineWidth', 1.5, 'MarkerSize', 5.0, ...
    'MarkerFaceColor', 'w', ...
    'Color', [0.10, 0.30, 0.62]);

p_median_even = plot(ax, even_plot_positions, median_roe(even_mean_index), '--s', ...
    'LineWidth', 1.5, 'MarkerSize', 5.0, ...
    'MarkerFaceColor', 'w', ...
    'Color', [0.70, 0.25, 0.08]);

xlabel(ax, '$\zeta$', 'FontSize', 18);
ylabel(ax, 'Average RoE over precisions $m=1\sim24$', 'FontSize', 18);


xlim(ax, [0.4, 20.6]);
ylim(ax, [0, 1.10]);
xticks(ax, 1:20);
yticks(ax, 0:0.1:1.0);

% Reduce the tick-mark length to one-half of its current value.
original_tick_length = ax.TickLength;

set(ax, ...
    'FontName', 'Times New Roman', ...
    'FontSize', 14, ...
    'LineWidth', 1.0, ...
    'TickDir', 'in', ...
    'Box', 'off', ...
    'XGrid', 'off', ...
    'YGrid', 'on', ...
    'GridAlpha', 0.18, ...
    'Layer', 'top');

ax.TickLength = original_tick_length / 2;

% Keep the upper and right axis lines, but do not add ticks on those sides.
% Box remains off so that ticks are displayed only on the left and bottom.
x_limits = xlim(ax);
y_limits = ylim(ax);

line(ax, x_limits, [y_limits(2), y_limits(2)], ...
    'Color', ax.XColor, ...
    'LineWidth', ax.LineWidth, ...
    'HandleVisibility', 'off', ...
    'Clipping', 'off');

line(ax, [x_limits(2), x_limits(2)], y_limits, ...
    'Color', ax.YColor, ...
    'LineWidth', ax.LineWidth, ...
    'HandleVisibility', 'off', ...
    'Clipping', 'off');

lgd = legend(ax, ...
    [b_odd, b_even, p_mean_odd, p_mean_even, p_median_odd, p_median_even], ...
    {'Full-period $\zeta$: boxplot', 'Non-full-period $\zeta$: boxplot', ...
     'Full-period $\zeta$: mean', 'Non-full-period $\zeta$: mean', ...
     'Full-period $\zeta$: median', 'Non-full-period $\zeta$: median'}, ...
    'Location', 'north', ...
    'Orientation', 'horizontal', ...
    'NumColumns', 6, ...
    'FontSize', 13, ...
    'Box', 'off');

hold(ax, 'off');

%% ---------------- 5. Odd-even aggregate statistics ----------------
odd_values  = roe_data(is_odd_zeta);
even_values = roe_data(is_even_zeta);

odd_stats  = calculate_summary(odd_values);
even_stats = calculate_summary(even_values);

fprintf('\n============================================================\n');
fprintf('LC-TRI RoE summary: alpha=%d, omega=%.1f, m=1:24\n', alpha, omega);
fprintf('============================================================\n');
fprintf('Odd zeta  : N=%d, Mean=%.6f, Median=%.6f, Std=%.6f, IQR=%.6f\n', ...
    odd_stats.N, odd_stats.Mean, odd_stats.Median, odd_stats.Std, odd_stats.IQR);
fprintf('Even zeta : N=%d, Mean=%.6f, Median=%.6f, Std=%.6f, IQR=%.6f\n', ...
    even_stats.N, even_stats.Mean, even_stats.Median, even_stats.Std, even_stats.IQR);
fprintf('Mean difference (odd-even) = %.6f\n', odd_stats.Mean - even_stats.Mean);
fprintf('Mean ratio      (odd/even) = %.6f\n', odd_stats.Mean / even_stats.Mean);
fprintf('============================================================\n\n');

%% ---------------- 6. Save tables ----------------
per_zeta_summary = table( ...
    zeta_expected(:), counts_per_zeta(:), mean_roe(:), median_roe(:), ...
    std_roe(:), q1_roe(:), q3_roe(:), iqr_roe(:), min_roe(:), max_roe(:), ...
    mod(zeta_expected(:), 2) == 1, ...
    'VariableNames', {'zeta', 'SampleCount', 'MeanRoE', 'MedianRoE', ...
                      'StdRoE', 'Q1', 'Q3', 'IQR', 'MinRoE', 'MaxRoE', ...
                      'IsOdd'});

odd_even_summary = table( ...
    ["Odd"; "Even"], ...
    [odd_stats.N; even_stats.N], ...
    [numel(odd_positions); numel(even_positions)], ...
    [odd_stats.Mean; even_stats.Mean], ...
    [odd_stats.Median; even_stats.Median], ...
    [odd_stats.Std; even_stats.Std], ...
    [odd_stats.IQR; even_stats.IQR], ...
    'VariableNames', {'ZetaType', 'SampleCount', 'ParameterCount', ...
                      'MeanRoE', 'MedianRoE', 'StdRoE', 'IQR'});

writetable(per_zeta_summary, [output_prefix '_per_zeta_summary.csv']);
writetable(odd_even_summary, [output_prefix '_odd_even_summary.csv']);

%% ---------------- 7. Export figure ----------------
exportgraphics(fig, [output_prefix '.png'], ...
    'Resolution', 300, 'BackgroundColor', 'white');
exportgraphics(fig, [output_prefix '.pdf'], ...
    'ContentType', 'vector', 'BackgroundColor', 'white');

fprintf('Saved figure: %s.png\n', output_prefix);
fprintf('Saved figure: %s.pdf\n', output_prefix);
fprintf('Saved table : %s_per_zeta_summary.csv\n', output_prefix);
fprintf('Saved table : %s_odd_even_summary.csv\n', output_prefix);

%% ============================================================
%  Local functions
%% ============================================================
function [zeta, precision, roe] = normalize_roe_table(T, zeta_expected, m_expected)
%NORMALIZE_ROE_TABLE Convert common CSV layouts to long-form vectors.

    names_original = string(T.Properties.VariableNames);
    names = lower(regexprep(names_original, '[^a-zA-Z0-9\x{03B6}]', ''));

    zeta_idx = find(contains(names, 'zeta') | contains(names_original, 'ζ'), 1);
    roe_idx = find(contains(names, 'roe'), 1);

    % Find a precision/bit-width column without accidentally matching mean.
    precision_candidates = contains(names, 'precision') | contains(names, 'bit') | ...
                           strcmp(names, 'm') | strcmp(names, 'bits') | ...
                           strcmp(names, 'wordlength');
    precision_idx = find(precision_candidates, 1);

    % Case 1: conventional long-format table.
    if ~isempty(zeta_idx) && ~isempty(precision_idx) && ~isempty(roe_idx)
        zeta = to_numeric_column(T{:, zeta_idx});
        precision = to_numeric_column(T{:, precision_idx});
        roe = to_numeric_column(T{:, roe_idx});
        return;
    end

    % Convert every column that can be interpreted numerically.
    A = nan(height(T), width(T));
    numeric_column = false(1, width(T));
    for j = 1:width(T)
        try
            v = to_numeric_column(T{:, j});
            if numel(v) == height(T) && any(isfinite(v))
                A(:, j) = v;
                numeric_column(j) = true;
            end
        catch
            % Ignore nonnumeric columns.
        end
    end
    A = A(:, numeric_column);

    if isempty(A)
        error('No numeric RoE data could be identified in the CSV file.');
    end

    % Remove columns and rows that are entirely NaN.
    A = A(:, any(isfinite(A), 1));
    A = A(any(isfinite(A), 2), :);

    n_m = numel(m_expected);
    n_z = numel(zeta_expected);

    % Detect and remove an explicit precision column (1:24).
    if size(A, 2) == n_z + 1 && size(A, 1) == n_m
        first_col = A(:, 1);
        if all(abs(first_col(:) - m_expected(:)) < 1e-10)
            A = A(:, 2:end);
        end
    end

    % Detect and remove an explicit zeta column (1:39).
    if size(A, 1) == n_z && size(A, 2) == n_m + 1
        first_col = A(:, 1);
        if all(abs(first_col(:) - zeta_expected(:)) < 1e-10)
            A = A(:, 2:end);
        end
    end

    % Case 2: rows are precision, columns are zeta.
    if isequal(size(A), [n_m, n_z])
        [Z, M] = meshgrid(zeta_expected, m_expected);
        zeta = Z(:);
        precision = M(:);
        roe = A(:);
        return;
    end

    % Case 3: rows are zeta, columns are precision.
    if isequal(size(A), [n_z, n_m])
        [M, Z] = meshgrid(m_expected, zeta_expected);
        zeta = Z(:);
        precision = M(:);
        roe = A(:);
        return;
    end

    % Case 4: header-like first row/column survived numeric conversion.
    if isequal(size(A), [n_m + 1, n_z + 1])
        body = A(2:end, 2:end);
        [Z, M] = meshgrid(zeta_expected, m_expected);
        zeta = Z(:);
        precision = M(:);
        roe = body(:);
        return;
    end

    error(['Unsupported CSV layout. Expected long format or a %d-by-%d / ' ...
           '%d-by-%d RoE matrix, but detected a %d-by-%d numeric matrix.'], ...
          n_m, n_z, n_z, n_m, size(A, 1), size(A, 2));
end

function x = to_numeric_column(x)
%TO_NUMERIC_COLUMN Convert table content to a numeric column vector.
    if isnumeric(x) || islogical(x)
        x = double(x(:));
    elseif iscell(x)
        x = str2double(string(x(:)));
    elseif isstring(x) || ischar(x) || iscategorical(x)
        x = str2double(string(x(:)));
    else
        x = double(x(:));
    end
end

function value = percentile_linear(x, p)
%PERCENTILE_LINEAR Percentile with linear interpolation, no toolbox needed.
    x = sort(x(isfinite(x)));
    n = numel(x);
    if n == 0
        value = NaN;
        return;
    elseif n == 1
        value = x(1);
        return;
    end

    position = 1 + (n - 1) * p / 100;
    lower_index = floor(position);
    upper_index = ceil(position);
    weight = position - lower_index;

    value = x(lower_index) * (1 - weight) + x(upper_index) * weight;
end

function stats = calculate_summary(values)
%CALCULATE_SUMMARY Return aggregate statistics for a numeric vector.
    values = values(isfinite(values));
    stats.N = numel(values);
    stats.Mean = mean(values);
    stats.Median = median(values);
    stats.Std = std(values, 0);
    stats.Q1 = percentile_linear(values, 25);
    stats.Q3 = percentile_linear(values, 75);
    stats.IQR = stats.Q3 - stats.Q1;
end
