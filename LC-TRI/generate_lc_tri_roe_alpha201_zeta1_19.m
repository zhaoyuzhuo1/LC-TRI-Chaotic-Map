clc;
clear;
close all;

%% ============================================================
%  Generate exact LC-TRI RoE data
%
%  Fixed parameters:
%    alpha = 201
%    omega = 200.5
%
%  Scanned parameters:
%    zeta = 1:20
%    m    = 1:24 bits
%
%  Finite-precision LC-TRI map:
%    N = 2^m
%    u = (alpha*x + zeta) mod N
%    theta = 2*omega = 401
%    q = floor((theta*u + N)/(2*N))
%    F(x) = |theta*u - 2*q*N| mod N
%
%  RoE:
%    RoE = mean eventual cycle length / N
%% ============================================================

%% ---------------- 1. Parameter settings ----------------
zeta_list = 1:20;
m_list    = 1:24;

alpha = 201;
omega = 200.5;
theta = round(2 * omega);

if abs(theta - 2 * omega) > 1e-12
    error('This implementation requires 2*omega to be an integer.');
end

output_csv = ...
    'lc_tri_roe_alpha201_omega200_5_zeta1_19_m1_24.csv';

num_rows = numel(zeta_list) * numel(m_list);

alpha_col             = repmat(alpha, num_rows, 1);
omega_col             = repmat(omega, num_rows, 1);
zeta_col              = zeros(num_rows, 1);
m_col                 = zeros(num_rows, 1);
state_count_col       = zeros(num_rows, 1);
roe_col               = zeros(num_rows, 1);
mean_cycle_length_col = zeros(num_rows, 1);
num_cycles_col        = zeros(num_rows, 1);
min_cycle_length_col  = zeros(num_rows, 1);
max_cycle_length_col  = zeros(num_rows, 1);
lc_full_period_col    = false(num_rows, 1);

%% ---------------- 2. Exact RoE calculation ----------------
row = 0;

fprintf('\nGenerating exact LC-TRI RoE data...\n');
fprintf('Fixed alpha = %d, omega = %.1f\n', alpha, omega);
fprintf('zeta = 1:20; m = 1:24\n\n');

for iz = 1:numel(zeta_list)
    zeta = zeta_list(iz);

    for im = 1:numel(m_list)
        m = m_list(im);
        N = 2^m;

        row = row + 1;

        fprintf('zeta = %2d, m = %2d, N = %10d ... ', ...
            zeta, m, N);

        [roe, mean_cycle_length, num_cycles, ...
            min_cycle_length, max_cycle_length] = ...
            calculate_exact_roe(alpha, zeta, theta, m);

        zeta_col(row)              = zeta;
        m_col(row)                 = m;
        state_count_col(row)       = N;
        roe_col(row)               = roe;
        mean_cycle_length_col(row) = mean_cycle_length;
        num_cycles_col(row)        = num_cycles;
        min_cycle_length_col(row)  = min_cycle_length;
        max_cycle_length_col(row)  = max_cycle_length;

        % For modulus 2^m, the LC map has a full period when:
        %   m = 1: alpha and zeta are both odd;
        %   m >= 2: alpha = 1 mod 4 and zeta is odd.
        if m == 1
            lc_full_period_col(row) = ...
                mod(alpha, 2) == 1 && mod(zeta, 2) == 1;
        else
            lc_full_period_col(row) = ...
                mod(alpha - 1, 4) == 0 && mod(zeta, 2) == 1;
        end

        fprintf('RoE = %.10f\n', roe);
    end
end

%% ---------------- 3. Save CSV ----------------
result_table = table( ...
    alpha_col, ...
    omega_col, ...
    zeta_col, ...
    m_col, ...
    state_count_col, ...
    roe_col, ...
    mean_cycle_length_col, ...
    num_cycles_col, ...
    min_cycle_length_col, ...
    max_cycle_length_col, ...
    lc_full_period_col, ...
    'VariableNames', { ...
        'alpha', ...
        'omega', ...
        'zeta', ...
        'm', ...
        'state_count', ...
        'RoE', ...
        'mean_cycle_length', ...
        'num_cycles', ...
        'min_cycle_length', ...
        'max_cycle_length', ...
        'LC_full_period'});

writetable(result_table, output_csv);

fprintf('\n============================================================\n');
fprintf('CSV generation completed.\n');
fprintf('Saved file: %s\n', output_csv);
fprintf('Total rows: %d\n', height(result_table));
fprintf('============================================================\n');

%% ============================================================
%  Local functions
%% ============================================================
function [roe, mean_cycle_length, num_cycles, ...
          min_cycle_length, max_cycle_length] = ...
          calculate_exact_roe(alpha, zeta, theta, m)
%CALCULATE_EXACT_ROE Enumerate the complete functional graph.

    N = 2^m;

    next_state = build_next_state(alpha, zeta, theta, N);

    cycle_length = zeros(N, 1, 'uint32');
    path_position = zeros(N, 1, 'uint32');
    path = zeros(N, 1, 'uint32');

    total_cycle_length = 0;
    num_cycles = 0;
    min_cycle_length = inf;
    max_cycle_length = 0;

    for start_state = 1:N
        if cycle_length(start_state) ~= 0
            continue;
        end

        current = uint32(start_state);
        path_length = uint32(0);

        while cycle_length(current) == 0 && ...
              path_position(current) == 0

            path_length = path_length + 1;
            path(path_length) = current;
            path_position(current) = path_length;
            current = next_state(current);
        end

        if cycle_length(current) ~= 0
            current_cycle_length = cycle_length(current);
        else
            cycle_start = path_position(current);
            current_cycle_length = path_length - cycle_start + 1;

            num_cycles = num_cycles + 1;
            min_cycle_length = min( ...
                min_cycle_length, double(current_cycle_length));
            max_cycle_length = max( ...
                max_cycle_length, double(current_cycle_length));
        end

        visited_states = path(1:double(path_length));

        cycle_length(visited_states) = current_cycle_length;
        path_position(visited_states) = 0;

        total_cycle_length = total_cycle_length + ...
            double(current_cycle_length) * double(path_length);
    end

    mean_cycle_length = total_cycle_length / N;
    roe = mean_cycle_length / N;

    if num_cycles == 0
        min_cycle_length = 0;
    end
end

function next_state = build_next_state(alpha, zeta, theta, N)
%BUILD_NEXT_STATE Construct the LC-TRI state-transition vector.

    next_state = zeros(N, 1, 'uint32');
    block_size = 2^20;

    for first_index = 0:block_size:(N - 1)
        last_index = min(first_index + block_size - 1, N - 1);

        x = double((first_index:last_index).');

        % LC stage.
        u = mod(alpha .* x + zeta, N);

        % TRI stage.
        theta_u = theta .* u;
        q = floor((theta_u + N) ./ (2 * N));
        y = mod(abs(theta_u - 2 .* q .* N), N);

        % Convert zero-based states to MATLAB indices.
        next_state(first_index + 1:last_index + 1) = ...
            uint32(y + 1);
    end
end
