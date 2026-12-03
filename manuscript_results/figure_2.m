% Fig. 2: transition to phase synchronization in a globally connected Kuramoto network
clearvars; clc; close all;
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'functions')));

%% Parameters
dt = 0.001; T = 5.0; t = 0:dt:T;
N = 100;                             % number of oscillators
epsilon = 0.04;                      % coupling strength
f_mu = 1;                            % natural frequency (Hz)
omega = 2 * pi * f_mu * ones(N, 1);
phi = zeros(N, N);                   % phase-lag matrix

%% Network and simulation
k = floor(N / 2);                    % all-to-all coupling
a = double(ring_graph(N, k));

rng(12);
theta0 = 2 * pi * (rand(N, 1) - 0.5);
theta = simulate_KM_phase_lag(a, omega, epsilon, theta0, t, dt, phi);

%% Ordinal patterns, spatial permutation entropy and order parameter
tau = 1;                             % spacing between the nodes of a window
sigma = pi/30;                       % equality threshold
nPatterns = 13;
p = nan(length(t), nPatterns);
Hnorm = nan(length(t), 1);
r = nan(length(t), 1);
for tt = 1:length(t)
    r(tt) = order_parameter(theta(tt,:));

    % periodic boundary: the windows wrap around the ring, giving N windows per snapshot
    theta_pbc = [theta(tt,:), theta(tt, 1:2*tau)];
    
    aux = ordinal_patterns_circular_m3(theta_pbc, tau, sigma);
    p(tt,:) = aux;
    
    p_ord = aux(aux > 0); 
    H = -sum(p_ord .* log(p_ord));
    Hnorm(tt) = H / log(nPatterns);
end

%% Fig. 2a - Spatiotemporal dynamics
fg1 = figure('OuterPosition', [169 937 796 194]);
imagesc(theta');
ylabel('Node position', 'Interpreter', 'latex'); 
yticks([1 N]);
xlabel('Time', 'Interpreter', 'latex');
clim([-pi pi]);
colormap(hsv);
cb = colorbar;
set(cb, 'TickLabelInterpreter', 'latex', 'Color', 'black');
cb.Ticks = [-pi, 0, pi];
cb.TickLabels = {'$-\pi$', '$0$', '$\pi$'};
set(cb.Label, 'Interpreter', 'latex', 'String', 'Phase (rad)', 'FontSize', 12);
set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 12, 'LineWidth', 2, 'XColor', 'black', 'YColor', 'black');

%% Fig. 2b - Order parameter and normalized entropy
fg2 = figure('Units', 'pixels', 'OuterPosition', [171 742 721 194]); 
hold on;
plot(r, '--', 'LineWidth', 3, 'Color', [0.7 0.7 0.7]);
plot(Hnorm, 'LineWidth', 3, 'Color', 'black');
ylim([-0.05 1.05]); xlim([1 length(t)]);
xlabel('Time', 'Interpreter', 'latex');
legend('Order parameter', 'Normalized entropy', 'Interpreter', 'latex', 'TextColor', 'black', 'box', 'off');
set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 12, 'LineWidth', 2, 'XColor', 'black', 'YColor', 'black');

%% Fig. 2c - Snapshot at T = 500: phases and pattern probabilities
T_snap = 500;
fg3 = figure('OuterPosition', [222 561 330 180]);
scatter(1:N, theta(T_snap,:), 25, 'filled', 'o', 'MarkerEdgeColor', 'black', 'MarkerFaceColor', 'black');
xlim([0 N+1]);
ylim([-3.5 3.5]);
xlabel('Node position', 'Interpreter', 'latex');
ylabel('Phase (rad)', 'Interpreter', 'latex');
xticks([1 N]);
yticks([-pi 0 pi]);
yticklabels({'-$\pi$', '$0$', '$\pi$'});
set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 12, 'LineWidth', 2, 'XColor', 'black', 'YColor', 'black');
box off;

fg4 = figure('OuterPosition', [222 379 330 181]);
bar(p(T_snap,:), 0.7, 'FaceColor', [0.7 0.7 0.7], 'EdgeColor', [0.7 0.7 0.7]);
set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 12, 'LineWidth', 2, 'XColor', 'black', 'YColor', 'black', 'XTickLabelRotation', 45);

ax = gca;
val_max = max(p(T_snap,:));
val_tick = [0, round(val_max / 2, 2), round(val_max, 2)];
ax.YLim = [0, round(val_max, 2)]; 
ax.YTick = val_tick;
ax.YTickLabel = arrayfun(@num2str, val_tick, 'UniformOutput', false);

xlabel('$\mathcal{P}_j$', 'Interpreter', 'latex');
ylabel('$\mathrm{P}(\mathcal{P}_j)$', 'Interpreter', 'latex');
box off;

%% Fig. 2d - Snapshot at T = 1400
T_snap = 1400;
fg5 = figure('OuterPosition', [553 561 330 180]);
scatter(1:N, theta(T_snap,:), 25, 'filled', 'o', 'MarkerEdgeColor', 'black', 'MarkerFaceColor', 'black');
xlim([0 N+1]);
ylim([-3.5 3.5]);
xlabel('Node position', 'Interpreter', 'latex');
ylabel('Phase (rad)', 'Interpreter', 'latex');
xticks([1 N]);
yticks([-pi 0 pi]);
yticklabels({'-$\pi$', '$0$', '$\pi$'});
set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 12, 'LineWidth', 2, 'XColor', 'black', 'YColor', 'black');
box off;

fg6 = figure('OuterPosition', [553 379 330 181]);
bar(p(T_snap,:), 0.7, 'FaceColor', [0.7 0.7 0.7], 'EdgeColor', [0.7 0.7 0.7]);
set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 12, 'LineWidth', 2, 'XColor', 'black', 'YColor', 'black', 'XTickLabelRotation', 45);

ax = gca;
val_max = max(p(T_snap,:));
val_tick = [0, round(val_max / 2, 2), round(val_max, 2)];
ax.YLim = [0, round(val_max, 2)]; 
ax.YTick = val_tick;
ax.YTickLabel = arrayfun(@num2str, val_tick, 'UniformOutput', false);

xlabel('$\mathcal{P}_j$', 'Interpreter', 'latex');
ylabel('$\mathrm{P}(\mathcal{P}_j)$', 'Interpreter', 'latex');
box off;

%% Fig. 2e - Snapshot at T = 1600
T_snap = 1600;
fg7 = figure('OuterPosition', [222 198 330 180]);
scatter(1:N, theta(T_snap,:), 25, 'filled', 'o', 'MarkerEdgeColor', 'black', 'MarkerFaceColor', 'black');
xlim([0 N+1]);
ylim([-3.5 3.5]);
xlabel('Node position', 'Interpreter', 'latex');
ylabel('Phase (rad)', 'Interpreter', 'latex');
xticks([1 N]);
yticks([-pi 0 pi]);
yticklabels({'-$\pi$', '$0$', '$\pi$'});
set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 12, 'LineWidth', 2, 'XColor', 'black', 'YColor', 'black');
box off;

fg8 = figure('OuterPosition', [222  16 330 181]);
bar(p(T_snap,:), 0.7, 'FaceColor', [0.7 0.7 0.7], 'EdgeColor', [0.7 0.7 0.7]);
set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 12, 'LineWidth', 2, 'XColor', 'black', 'YColor', 'black', 'XTickLabelRotation', 45);

ax = gca;
val_max = max(p(T_snap,:));
val_tick = [0, round(val_max / 2, 2), round(val_max, 2)];
ax.YLim = [0, round(val_max, 2)]; 
ax.YTick = val_tick;
ax.YTickLabel = arrayfun(@num2str, val_tick, 'UniformOutput', false);

xlabel('$\mathcal{P}_j$', 'Interpreter', 'latex');
ylabel('$\mathrm{P}(\mathcal{P}_j)$', 'Interpreter', 'latex');
box off;

%% Fig. 2f - Snapshot at T = 3500
T_snap = 3500;
fg9 = figure('OuterPosition', [553 198 330 180]);
scatter(1:N, theta(T_snap,:), 25, 'filled', 'o', 'MarkerEdgeColor', 'black', 'MarkerFaceColor', 'black');
xlim([0 N+1]);
ylim([-3.5 3.5]);
xlabel('Node position', 'Interpreter', 'latex');
ylabel('Phase (rad)', 'Interpreter', 'latex');
xticks([1 N]);
yticks([-pi 0 pi]);
yticklabels({'-$\pi$', '$0$', '$\pi$'});
set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 12, 'LineWidth', 2, 'XColor', 'black', 'YColor', 'black');
box off;

fg10 = figure('OuterPosition', [553  16 330 181]);
bar(p(T_snap,:), 0.7, 'FaceColor', [0.7 0.7 0.7], 'EdgeColor', [0.7 0.7 0.7]);
set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 12, 'LineWidth', 2, 'XColor', 'black', 'YColor', 'black', 'XTickLabelRotation', 45);

ax = gca;
val_max = max(p(T_snap,:));
val_tick = [0, round(val_max / 2, 2), round(val_max, 2)];
ax.YLim = [0, round(val_max, 2)]; 
ax.YTick = val_tick;
ax.YTickLabel = arrayfun(@num2str, val_tick, 'UniformOutput', false);

xlabel('$\mathcal{P}_j$', 'Interpreter', 'latex');
ylabel('$\mathrm{P}(\mathcal{P}_j)$', 'Interpreter', 'latex');
box off;