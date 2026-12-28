clc; clear; close all;

%% Global graphics settings
set(groot,'defaultTextInterpreter','latex');
set(groot,'defaultLegendInterpreter','latex');
set(groot,'defaultAxesTickLabelInterpreter','latex');

% Create output directory if it does not exist
save_dir = 'fig';
if ~exist(save_dir,'dir')
    mkdir(save_dir);
end

%% Parameter settings
n_range = 1:16;
alpha = 201;
beta  = 3;
omega = 200.5;
Tc_max = 2^26;

fprintf('Computing cycle-length distributions for f-map, g-map, and fg-map...\n');

%% Compute cycle-length distributions
[unique_Tc_f,Z_f]   = get_cycle_distribution(n_range,alpha,beta,omega,'f',Tc_max);
[unique_Tc_g,Z_g]   = get_cycle_distribution(n_range,alpha,beta,omega,'g',Tc_max);
[unique_Tc_fg,Z_fg] = get_cycle_distribution(n_range,alpha,beta,omega,'fg',Tc_max);

%% Plot and export figures
plot_cycle_bar3_beauty(unique_Tc_f,Z_f,n_range,'f-map',save_dir);
plot_cycle_bar3_beauty(unique_Tc_g,Z_g,n_range,'g-map',save_dir);
plot_cycle_bar3_beauty(unique_Tc_fg,Z_fg,n_range,'fg-map',save_dir);

fprintf('\nAll figures have been saved to "%s".\n',save_dir);

%% Compute cycle-length distribution
function [unique_Tc,Z] = get_cycle_distribution(n_range,alpha,beta,omega,map_type,Tc_max)

results = cell(length(n_range),1);

for i = 1:length(n_range)
    n = n_range(i);
    m = 2^n;

    fprintf('  Processing %s, n = %d ...\n',map_type,n);

    next_state = zeros(m,1);

    for x = 0:(m-1)
        xn = double(x)/m;
        term_idx = floor(omega*xn + 0.5);
        g_x = floor(m*abs(((-1)^term_idx)*2*(omega*xn-term_idx)));

        switch map_type
            case 'f'
                nxt = mod(alpha*x + beta,m);
            case 'g'
                nxt = min(g_x,m-1);
            case 'fg'
                nxt = mod(alpha*min(g_x,m-1) + beta,m);
        end

        next_state(x+1) = nxt + 1;
    end

    % Graph traversal for cycle detection
    state = zeros(m,1);
    pos_in_path = zeros(m,1);
    cycle_counts = containers.Map('KeyType','double','ValueType','double');

    for start_node = 1:m
        if state(start_node) ~= 0
            continue;
        end

        path = [];
        curr = start_node;

        while state(curr) == 0
            path = [path,curr];
            state(curr) = 1;
            pos_in_path(curr) = length(path);
            curr = next_state(curr);
        end

        if state(curr) == 1
            Tc = length(path) - pos_in_path(curr) + 1;

            if isKey(cycle_counts,Tc)
                cycle_counts(Tc) = cycle_counts(Tc) + 1;
            else
                cycle_counts(Tc) = 1;
            end
        end

        state(path) = 2;
    end

    results{i} = cycle_counts;
end

all_Tc = [];

for i = 1:length(n_range)
    if ~isempty(results{i})
        keys_i = cell2mat(results{i}.keys);
        all_Tc = [all_Tc,keys_i(keys_i <= Tc_max)];
    end
end

unique_Tc = sort(unique(all_Tc));
Z = zeros(length(unique_Tc),length(n_range));

for j = 1:length(n_range)
    counts = results{j};

    for k = 1:length(unique_Tc)
        if isKey(counts,unique_Tc(k))
            Z(k,j) = counts(unique_Tc(k));
        end
    end
end
end

%% Generate 3D bar plot and export
function plot_cycle_bar3_beauty(unique_Tc,Z,n_range,map_name,save_dir)

Z_plot = Z';
x_labels = log2(unique_Tc);
y_labels = n_range;

tick_font_size = 5;
label_font_size = 6;

% Use MATLAB default figure size and axes layout
fig = figure('Color','w','Name',map_name);
ax = axes('Parent',fig);

b = bar3(ax,Z_plot,0.6);

% Generate interpolated colormap
num_x = length(b);
cmap_x = make_template_colormap(num_x);

for k = 1:num_x
    b(k).FaceColor = cmap_x(k,:);
    b(k).FaceAlpha = 1.0;

    % 不要使用半透明边线，否则 painters 导出 PDF 时容易变浅或变白
    b(k).EdgeColor = [0.45 0.45 0.45];
    b(k).LineWidth = 0.08;

    if isprop(b(k),'EdgeAlpha')
        b(k).EdgeAlpha = 1.0;
    end
end

% Configure axis appearance
set(ax,'Color','w', ...
       'FontName','Times New Roman', ...
       'FontSize',tick_font_size, ...
       'Box','off', ...
       'TickDir','out', ...
       'TickLength',[0.02 0.02]);

ax.XDir = 'reverse';
ax.YDir = 'normal';
view(ax,[-37.5,30]);

% Configure grid appearance
ax.XColor = 'k';
ax.YColor = 'k';
ax.ZColor = 'k';
grid(ax,'on');
ax.GridColor = [0.65 0.65 0.65];
ax.GridAlpha = 0.5;

% Determine x-axis tick locations
if strcmp(map_name,'f-map')
    target_x_vals = 1:2:ceil(max(x_labels));
    idx_x = [];

    for tv = target_x_vals
        [min_diff,best_idx] = min(abs(x_labels-tv));
        if min_diff < 0.5
            idx_x(end+1) = best_idx;
        end
    end

    idx_x = unique(idx_x);

    if isempty(idx_x)
        idx_x = pick_sparse_ticks(length(x_labels),8);
    end
else
    idx_x = pick_sparse_ticks(length(x_labels),8);
end

idx_y = pick_sparse_ticks(length(y_labels),6);
zticks = get_nice_ticks(max(Z_plot(:)));

set(ax,'XTick',idx_x, ...
       'XTickLabel',arrayfun(@(x)sprintf('%.0f',x),x_labels(idx_x),'UniformOutput',false), ...
       'YTick',idx_y, ...
       'YTickLabel',y_labels(idx_y), ...
       'ZTick',zticks, ...
       'FontSize',tick_font_size);

% Axis labels
hx = xlabel('$\log_2 T_c$','Interpreter','latex','FontSize',label_font_size);
hy = ylabel('$m$','Interpreter','latex','FontSize',label_font_size);
zlabel('$N_{T_c,m}$','Interpreter','latex','FontSize',label_font_size);

% Fine adjustment of x-axis label position
pos_x = get(hx,'Position');

if strcmp(map_name,'fg-map')
    pos_x(1)=pos_x(1)+0.03;
    pos_x(2)=pos_x(2)-0.02;
    pos_x(3)=pos_x(3)+0.15*max(zticks);
else
    pos_x(1)=pos_x(1)+0.05;
    pos_x(2)=pos_x(2)-0.04;
    pos_x(3)=pos_x(3)+0.02*max(zticks);
end

set(hx,'Position',pos_x,'Clipping','off');

% Fine adjustment of y-axis label position
pos_y = get(hy,'Position');

if strcmp(map_name,'fg-map')
    pos_y(1)=pos_y(1)+0.90;
    pos_y(3)=pos_y(3)+0.2*max(zticks);
else
    pos_y(1)=pos_y(1)+0.40;
    pos_y(3)=pos_y(3)+0.08*max(zticks);
end

set(hy,'Position',pos_y,'Clipping','off');

pbaspect(ax,[1.2 1 0.8]);

% Export figure in multiple formats
safe_filename = regexprep(map_name,'[^\w-]','_');
base_path = fullfile(save_dir,safe_filename);

%exportgraphics(fig,[base_path,'.png'],'Resolution',300,'BackgroundColor','white');
%exportgraphics(fig,[base_path,'.pdf'],'ContentType','vector');
%print(fig,'-dsvg',[base_path,'.svg']);
savefig(fig,[base_path,'.fig']);
end

%% Generate interpolated colormap
function cmap = make_template_colormap(N)
base_colors = [43 46 128; 56 198 244; 119 164 106; 246 127 32; 127 20 22]/255;

cmap = interp1(linspace(0,1,size(base_colors,1)), ...
               base_colors, ...
               linspace(0,1,N), ...
               'pchip');
end

%% Generate suitable z-axis tick values
function ticks = get_nice_ticks(zmax)
step = max(1,round(zmax/5));
ticks = 0:step:ceil(zmax);
end

%% Select sparse tick positions
function idx = pick_sparse_ticks(N,max_show)
idx = unique(round(linspace(1,N,min(N,max_show))));
end
