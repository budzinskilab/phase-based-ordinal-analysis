% Fig. 3: spatial permutation entropy of asynchronous and chimera-like phase configurations
clearvars; clc; close all;
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'functions')));

%% Parameters and spatial permutation entropy of the different states
N = 100;                             % number of nodes
Ns = 10000;                          % realizations per state
tau = 1;                             % spacing between the nodes of a window
sigma = pi/30;                       % equality threshold
nPatterns = 13;

% Nodes forming the synchronized cluster of each state (empty: asynchronous)
cluster_indices = {[], 45:50, 40:50, 30:50, 20:50, 20:60, 25:75, 20:80};
nConfigs = length(cluster_indices);

Hnorm_all = nan(nConfigs, Ns);

for c = 1:nConfigs
    c_idx = cluster_indices{c};
    H_temp = nan(1, Ns);
    
    parfor ii_s = 1:Ns
        rng(ii_s);
        theta = 2 * pi * (rand(N, 1) - 0.5);
        
        if ~isempty(c_idx)
            theta(c_idx) = 0;
        end
        
        aux = ordinal_patterns_circular_m3(theta, tau, sigma);
        p_ord = aux(aux > 0);
        H_temp(ii_s) = -sum(p_ord .* log(p_ord)) / log(nPatterns);
    end
    
    Hnorm_all(c, :) = H_temp;
end

%% Example phase configurations
rng(1); theta_as = 2 * pi * (rand(N, 1) - 0.5);
rng(1); theta_10 = 2 * pi * (rand(N, 1) - 0.5); theta_10(40:50) = 0;
rng(1); theta_40 = 2 * pi * (rand(N, 1) - 0.5); theta_40(20:60) = 0;

%% Colors (Okabe-Ito palette)
color_1 = [204, 121, 167]/255;
color_2 = [213, 94, 0]/255;
color_3 = [0, 114, 178]/255;
color_4 = [240, 228, 66]/255;
color_5 = [86, 180, 233]/255;
color_6 = [230, 159, 0]/255;
color_7 = [0, 158, 115]/255;

%% Fig. 3 (bottom) - Distribution of the normalized entropy
fg1 = figure('OuterPosition', [570 643 855 282]); 
hold on;

[f, x] = ksdensity(Hnorm_all(1, :));
plot(x, f, 'LineWidth', 2, 'Color', 'black', 'LineStyle', '-');

[f, x] = ksdensity(Hnorm_all(2, :));
plot(x, f, 'LineWidth', 2, 'Color', color_1, 'LineStyle', '--');

[f, x] = ksdensity(Hnorm_all(3, :));
plot(x, f, 'LineWidth', 2, 'Color', color_2, 'LineStyle', ':');

[f, x] = ksdensity(Hnorm_all(4, :));
plot(x, f, 'LineWidth', 2, 'Color', color_3, 'LineStyle', '-.');

[f, x] = ksdensity(Hnorm_all(5, :));
plot(x, f, 'LineWidth', 2, 'Color', color_4, 'LineStyle', '-', ...
     'Marker', 'o', 'MarkerIndices', 1:20:length(x), 'MarkerSize', 4);

[f, x] = ksdensity(Hnorm_all(6, :));
plot(x, f, 'LineWidth', 2, 'Color', color_5, 'LineStyle', '-', ...
     'Marker', 'pentagram', 'MarkerIndices', 1:20:length(x), 'MarkerSize', 4);

[f, x] = ksdensity(Hnorm_all(7, :));
plot(x, f, 'LineWidth', 2, 'Color', color_6, 'LineStyle', '-', ...
     'Marker', '^', 'MarkerIndices', 1:20:length(x), 'MarkerSize', 4);

[f, x] = ksdensity(Hnorm_all(8, :));
plot(x, f, 'LineWidth', 2, 'Color', color_7, 'LineStyle', '-', ...
     'Marker', 'x', 'MarkerIndices', 1:20:length(x), 'MarkerSize', 7);

ylabel('Density', 'Interpreter', 'latex');
xlabel('Normalized entropy', 'Interpreter', 'latex');

labels = {'Asynchronous', 'Chimera 5', 'Chimera 10', 'Chimera 20', ...
          'Chimera 30', 'Chimera 40', 'Chimera 50', 'Chimera 60'};
lg = legend(labels, 'Interpreter', 'latex', 'TextColor', 'black', 'box', 'off');
lg.NumColumns = 1;
lg.EdgeColor = [1 1 1];
xlim([0.5 1.0]);
set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 12, 'LineWidth', 2, 'XColor', 'black', 'YColor', 'black');

%% Fig. 3 (top left) - Asynchronous state
fg2 = figure('OuterPosition', [570, 926, 275, 205]);
scatter(1:N, theta_as, 25, 'filled', 'o', 'MarkerEdgeColor', 'black', 'MarkerFaceColor', 'black');
xlim([0 N+1]);
ylim([-3.5 3.5]);

xlabel('Node position', 'Interpreter', 'latex');
ylabel('Phase (rad)', 'Interpreter', 'latex');
title('Asynchronous', 'Interpreter', 'latex', 'FontSize', 12, 'Color', 'black');

xticks([1 N]);
yticks([-pi 0 pi]);
yticklabels({'$-\pi$', '$0$', '$\pi$'});

set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 12, 'LineWidth', 2, 'XColor', 'black', 'YColor', 'black');
box off;

%% Fig. 3 (top middle) - Chimera 10 state
fg3 = figure('OuterPosition', [863, 926, 275, 205]);
scatter(1:N, theta_10, 25, 'filled', 'o', 'MarkerEdgeColor', color_2, 'MarkerFaceColor', color_2);
xlim([0 N+1]);
ylim([-3.5 3.5]);

xlabel('Node position', 'Interpreter', 'latex');
ylabel('Phase (rad)', 'Interpreter', 'latex');
title('Chimera 10', 'Interpreter', 'latex', 'FontSize', 12, 'Color', color_2);

xticks([1 N]);
yticks([-pi 0 pi]);
yticklabels({'$-\pi$', '$0$', '$\pi$'});

set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 12, 'LineWidth', 2, 'XColor', color_2, 'YColor', color_2);
box off;

%% Fig. 3 (top right) - Chimera 40 state
fg4 = figure('OuterPosition', [1150, 926, 275, 205]);
scatter(1:N, theta_40, 25, 'filled', 'o', 'MarkerEdgeColor', color_5, 'MarkerFaceColor', color_5);
xlim([0 N+1]);
ylim([-3.5 3.5]);

xlabel('Node position', 'Interpreter', 'latex');
ylabel('Phase (rad)', 'Interpreter', 'latex');
title('Chimera 40', 'Interpreter', 'latex', 'FontSize', 12, 'Color', color_5);

xticks([1 N]);
yticks([-pi 0 pi]);
yticklabels({'$-\pi$', '$0$', '$\pi$'});

set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 12, 'LineWidth', 2, 'XColor', color_5, 'YColor', color_5);
box off;