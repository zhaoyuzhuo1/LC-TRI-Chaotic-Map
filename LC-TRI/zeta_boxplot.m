clc;
clear;
close all;

%% ============================================================
%  LC-TRI RoE boxplot versus zeta
%
%  Fixed parameters:
%    alpha = 201
%    omega = 200.5
%
%  Zeta classification:
%
%  Class 1:
%       zeta mod 2 = 1
%       Full-period zeta
%
%  Class 2:
%       zeta mod 2 = 0
%       Bijective zeta
%
%  zeta = 1:20
%  m = 1:24
%% ============================================================


%% ---------------- 0. Graphics settings ----------------

set(groot,'defaultTextInterpreter','latex');
set(groot,'defaultLegendInterpreter','latex');
set(groot,'defaultAxesTickLabelInterpreter','latex');


%% ---------------- 1. Parameters ----------------

alpha = 201;
omega = 200.5;

zeta_expected = 1:20;
m_expected = 1:24;

csv_file = ...
    'lc_tri_roe_alpha201_omega200_5_zeta1_19_m1_24.csv';

output_prefix = ...
    'zeta_RoE_boxplot';


%% ---------------- 2. Read CSV ----------------

if ~isfile(csv_file)

    error('Cannot find CSV file: %s',csv_file);

end

T = readtable(csv_file,...
    'VariableNamingRule','preserve');

[zeta_data,m_data,roe_data] = ...
    normalize_roe_table(T,zeta_expected,m_expected);


valid = isfinite(zeta_data) & ...
        isfinite(m_data) & ...
        isfinite(roe_data) & ...
        ismember(zeta_data,zeta_expected) & ...
        ismember(m_data,m_expected);

zeta_data = zeta_data(valid);
m_data    = m_data(valid);
roe_data  = roe_data(valid);


[zeta_m_pair,order] = ...
    sortrows([zeta_data,m_data],[1 2]);

zeta_data = zeta_m_pair(:,1);
m_data    = zeta_m_pair(:,2);
roe_data  = roe_data(order);


%% ---------------- 3. Data validation ----------------

actual_zeta = unique(zeta_data(:)).';

if ~all(ismember(zeta_expected,actual_zeta))

    missing_zeta = ...
        zeta_expected(~ismember(zeta_expected,actual_zeta));

    warning('Missing zeta values in the CSV file: %s',...
        mat2str(missing_zeta));

end


counts_per_zeta = arrayfun(...
    @(z) sum(zeta_data==z),...
    zeta_expected);


if any(counts_per_zeta~=numel(m_expected))

    warning(['The expected number of samples is %d per zeta, '...
             'but the actual counts are not all equal to %d.'],...
             numel(m_expected),...
             numel(m_expected));

end


%% ---------------- 4. Per-zeta statistics ----------------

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

    values = roe_data(zeta_data==z);
    values = values(isfinite(values));

    if ~isempty(values)

        mean_roe(k) = mean(values);

        median_roe(k) = median(values);

        q1_roe(k) = percentile_linear(values,25);

        q3_roe(k) = percentile_linear(values,75);

        iqr_roe(k) = q3_roe(k)-q1_roe(k);

        std_roe(k) = std(values,0);

        min_roe(k) = min(values);

        max_roe(k) = max(values);

    end

end


%% ---------------- 5. Two zeta classes ----------------

% Class 1:
% odd zeta
is_odd_zeta = mod(zeta_data,2)==1;

% Class 2:
% even zeta
is_even_zeta = mod(zeta_data,2)==0;


%% ---------------- 6. Draw figure ----------------

fig = figure(...
    'Color','w',...
    'Units','inches');

fig.Position = [1,1,7.5,2.8];

ax = axes(fig);
hold(ax,'on');


%% -------- Boxplot width --------

% Keep the same width as the alpha boxplot
box_width = 0.38*min(diff(zeta_expected));


%% -------- Boxplots --------

b_odd = boxchart(ax,...
    zeta_data(is_odd_zeta),...
    roe_data(is_odd_zeta),...
    'BoxFaceColor',[0.20 0.45 0.75],...
    'BoxFaceAlpha',0.42,...
    'BoxWidth',box_width,...
    'MarkerStyle','o',...
    'MarkerSize',3,...
    'MarkerColor',[0.20 0.45 0.75],...
    'WhiskerLineColor',[0.20 0.20 0.20]);


b_even = boxchart(ax,...
    zeta_data(is_even_zeta),...
    roe_data(is_even_zeta),...
    'BoxFaceColor',[0.85 0.40 0.18],...
    'BoxFaceAlpha',0.42,...
    'BoxWidth',box_width,...
    'MarkerStyle','o',...
    'MarkerSize',3,...
    'MarkerColor',[0.85 0.40 0.18],...
    'WhiskerLineColor',[0.20 0.20 0.20]);


%% -------- Axis labels --------

xlabel(ax,...
    '$\zeta$',...
    'FontSize',16);

ylabel(ax,...
    '${RoE}$',...
    'FontSize',16);


%% -------- Axis ranges and ticks --------

xlim(ax,[0.5 20.5]);

ylim(ax,[0 1.1]);

xticks(ax,1:2:20);

yticks(ax,0:0.2:1);


original_tick_length = ax.TickLength;


set(ax,...
    'FontName','Times New Roman',...
    'FontSize',16,...
    'LineWidth',0.8,...
    'TickDir','in',...
    'Box','off',...
    'XMinorTick','on',...
    'YMinorTick','on',...
    'YGrid','on',...
    'GridAlpha',0.18,...
    'Layer','top');


% Shorten major and minor tick lengths
ax.TickLength = original_tick_length/2;


%% -------- Add upper and right borders --------

x_limits = xlim(ax);
y_limits = ylim(ax);


line(ax,...
    x_limits,...
    [y_limits(2),y_limits(2)],...
    'Color',ax.XColor,...
    'LineWidth',0.8,...
    'HandleVisibility','off');


line(ax,...
    [x_limits(2),x_limits(2)],...
    y_limits,...
    'Color',ax.YColor,...
    'LineWidth',0.8,...
    'HandleVisibility','off');


%% -------- Legend --------

% lgd = legend(ax,...
%     [b_odd,b_even],...
%     {...
%     'Full-period',...
%     'Bijective'},...
%     'Location','northoutside',...
%     'Orientation','horizontal',...
%     'NumColumns',2,...
%     'FontSize',16,...
%     'Box','off');
% 
% 
% lgd.ItemTokenSize = [12,4];
% 
% hold(ax,'off');
% % Move the legend downward
% lgd.Units = 'normalized';
% 
% legend_position = lgd.Position;
%  legend_position(2) = legend_position(2) + 0.075;
% lgd.Position = legend_position;


%% ---------------- 7. Aggregate statistics ----------------

odd_values = roe_data(is_odd_zeta);

even_values = roe_data(is_even_zeta);


odd_stats = calculate_summary(odd_values);

even_stats = calculate_summary(even_values);


fprintf('\n============================================================\n');

fprintf('LC-TRI RoE classification summary\n');

fprintf('alpha = %d, omega = %.1f, zeta = 1:20, m = 1:24\n',...
    alpha,omega);

fprintf('============================================================\n\n');


fprintf(['Odd zeta (zeta mod 2 = 1):\n'...
         'N=%d, Mean=%.6f, Median=%.6f, Std=%.6f, IQR=%.6f\n\n'],...
         odd_stats.N,...
         odd_stats.Mean,...
         odd_stats.Median,...
         odd_stats.Std,...
         odd_stats.IQR);


fprintf(['Even zeta (zeta mod 2 = 0):\n'...
         'N=%d, Mean=%.6f, Median=%.6f, Std=%.6f, IQR=%.6f\n\n'],...
         even_stats.N,...
         even_stats.Mean,...
         even_stats.Median,...
         even_stats.Std,...
         even_stats.IQR);


fprintf('Mean difference (odd-even) = %.6f\n',...
    odd_stats.Mean-even_stats.Mean);


fprintf('Mean ratio (odd/even) = %.6f\n',...
    odd_stats.Mean/even_stats.Mean);


fprintf('============================================================\n');


%% ---------------- 8. Save per-zeta summary ----------------

class_label = strings(numel(zeta_expected),1);


for k = 1:numel(zeta_expected)

    z = zeta_expected(k);

    if mod(z,2)==1

        class_label(k) = "Full-period";

    else

        class_label(k) = "Bijective";

    end

end


per_zeta_summary = table(...
    zeta_expected(:),...
    class_label,...
    counts_per_zeta(:),...
    mean_roe(:),...
    median_roe(:),...
    std_roe(:),...
    q1_roe(:),...
    q3_roe(:),...
    iqr_roe(:),...
    min_roe(:),...
    max_roe(:),...
    'VariableNames',...
    {...
    'zeta',...
    'ZetaClass',...
    'SampleCount',...
    'MeanRoE',...
    'MedianRoE',...
    'StdRoE',...
    'Q1',...
    'Q3',...
    'IQR',...
    'MinRoE',...
    'MaxRoE'});


writetable(per_zeta_summary,...
    [output_prefix '_per_zeta_summary.csv']);


%% ---------------- 9. Save class summary ----------------

class_summary = table(...
    ["odd zeta";...
     "even zeta"],...
    [odd_stats.N;...
     even_stats.N],...
    [odd_stats.Mean;...
     even_stats.Mean],...
    [odd_stats.Median;...
     even_stats.Median],...
    [odd_stats.Std;...
     even_stats.Std],...
    [odd_stats.IQR;...
     even_stats.IQR],...
    'VariableNames',...
    {...
    'ZetaClass',...
    'SampleCount',...
    'MeanRoE',...
    'MedianRoE',...
    'StdRoE',...
    'IQR'});


writetable(class_summary,...
    [output_prefix '_class_summary.csv']);


%% ---------------- 10. Export figure ----------------

exportgraphics(fig,...
    [output_prefix '.png'],...
    'Resolution',300,...
    'BackgroundColor','white');


exportgraphics(fig,...
    [output_prefix '.pdf'],...
    'ContentType','vector',...
    'BackgroundColor','white');


fprintf('\nSaved figure:\n%s.png\n%s.pdf\n',...
    output_prefix,...
    output_prefix);


fprintf('Saved tables:\n');

fprintf('%s_per_zeta_summary.csv\n',...
    output_prefix);

fprintf('%s_class_summary.csv\n',...
    output_prefix);


%% ============================================================
% Local functions
%% ============================================================

function [zeta,precision,roe] = ...
    normalize_roe_table(T,zeta_expected,m_expected)
% Convert common CSV layouts to long-form vectors


names_original = string(T.Properties.VariableNames);

names = lower(regexprep(...
    names_original,...
    '[^a-zA-Z0-9\x{03B6}]',...
    ''));


zeta_idx = find(...
    contains(names,'zeta') | ...
    contains(names_original,'ζ'),...
    1);


roe_idx = find(...
    contains(names,'roe'),...
    1);


precision_candidates = ...
    contains(names,'precision') | ...
    contains(names,'bit') | ...
    strcmp(names,'m') | ...
    strcmp(names,'bits') | ...
    strcmp(names,'wordlength');


precision_idx = find(precision_candidates,1);


%% Conventional long-format table

if ~isempty(zeta_idx) && ...
   ~isempty(precision_idx) && ...
   ~isempty(roe_idx)

    zeta = to_numeric_column(T{:,zeta_idx});

    precision = ...
        to_numeric_column(T{:,precision_idx});

    roe = to_numeric_column(T{:,roe_idx});

    return;

end


%% Convert all usable columns to numeric data

A = nan(height(T),width(T));

numeric_column = false(1,width(T));


for j = 1:width(T)

    try

        v = to_numeric_column(T{:,j});

        if numel(v)==height(T) && any(isfinite(v))

            A(:,j) = v;

            numeric_column(j) = true;

        end

    catch

        % Ignore nonnumeric columns

    end

end


A = A(:,numeric_column);


if isempty(A)

    error('No numeric RoE data could be identified.');

end


A = A(:,any(isfinite(A),1));

A = A(any(isfinite(A),2),:);


n_m = numel(m_expected);

n_z = numel(zeta_expected);


%% Remove an explicit precision column

if size(A,2)==n_z+1 && size(A,1)==n_m

    first_col = A(:,1);

    if all(abs(first_col(:)-m_expected(:))<1e-10)

        A = A(:,2:end);

    end

end


%% Remove an explicit zeta column

if size(A,1)==n_z && size(A,2)==n_m+1

    first_col = A(:,1);

    if all(abs(first_col(:)-zeta_expected(:))<1e-10)

        A = A(:,2:end);

    end

end


%% Rows are precision, columns are zeta

if isequal(size(A),[n_m,n_z])

    [Z,M] = meshgrid(zeta_expected,m_expected);

    zeta = Z(:);

    precision = M(:);

    roe = A(:);

    return;

end


%% Rows are zeta, columns are precision

if isequal(size(A),[n_z,n_m])

    [M,Z] = meshgrid(m_expected,zeta_expected);

    zeta = Z(:);

    precision = M(:);

    roe = A(:);

    return;

end


%% Header-like first row and first column

if isequal(size(A),[n_m+1,n_z+1])

    body = A(2:end,2:end);

    [Z,M] = meshgrid(zeta_expected,m_expected);

    zeta = Z(:);

    precision = M(:);

    roe = body(:);

    return;

end


error(['Unsupported CSV layout. Expected long format or a '...
       '%d-by-%d / %d-by-%d RoE matrix, but detected a '...
       '%d-by-%d numeric matrix.'],...
       n_m,n_z,n_z,n_m,size(A,1),size(A,2));

end


function x = to_numeric_column(x)
% Convert table content to a numeric column vector

if isnumeric(x) || islogical(x)

    x = double(x(:));

elseif iscell(x)

    x = str2double(string(x(:)));

elseif isstring(x) || ...
       ischar(x) || ...
       iscategorical(x)

    x = str2double(string(x(:)));

else

    x = double(x(:));

end

end


function value = percentile_linear(x,p)
% Percentile with linear interpolation

x = sort(x(isfinite(x)));

n = numel(x);


if n==0

    value = NaN;

    return;

elseif n==1

    value = x(1);

    return;

end


position = 1+(n-1)*p/100;

lower_index = floor(position);

upper_index = ceil(position);

weight = position-lower_index;


value = x(lower_index)*(1-weight)+...
        x(upper_index)*weight;

end


function stats = calculate_summary(values)
% Calculate statistical quantities

values = values(isfinite(values));


stats.N = numel(values);

stats.Mean = mean(values);

stats.Median = median(values);

stats.Std = std(values,0);

stats.Q1 = percentile_linear(values,25);

stats.Q3 = percentile_linear(values,75);

stats.IQR = stats.Q3-stats.Q1;

end