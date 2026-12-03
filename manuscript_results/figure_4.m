% Fig. 4: transition to synchronization in different networks
%   (a) random network, (b) distance-dependent network with fixed phase lag,
%   (c) k-ring graph with distance-dependent phase lags
clearvars; clc; close all;
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'functions')));

%% Global parameters
dt = 0.001; T = 25.0; t = 0:dt:T;
N = 101;                             % number of oscillators
f_mu = 1;                            % natural frequency (Hz)
omega = 2 * pi * f_mu * ones(N, 1);
nPatterns = 13;
tau = 1;                             % spacing between the nodes of a window
sigma = pi/30;                       % equality threshold

%% (a) Random network (Watts-Strogatz, rewiring probability 1)
k_a = 10;
A_ws = WattsStrogatz(N, k_a, 1.0, 1);
aux_edges = table2array(A_ws.Edges);
a_a = zeros(N, N);
for ii = 1:(k_a * N)
    a_a(aux_edges(ii,1), aux_edges(ii,2)) = 1;
    a_a(aux_edges(ii,2), aux_edges(ii,1)) = 1;
end
phi_a = zeros(N, N);
epsilon_a = 0.05;
name_a = 'Random network';

rng(1000);
theta0_a = 2 * pi * (rand(N, 1) - 0.5);
theta_a = simulate_KM_phase_lag(a_a, omega, epsilon_a, theta0_a, t, dt, phi_a);

p_a = nan(length(t), nPatterns);
Hnorm_a = nan(length(t), 1);
r_a = nan(length(t), 1);
for tt = 1:length(t)
    r_a(tt) = order_parameter(theta_a(tt,:));
    
    aux = ordinal_patterns_circular_m3(theta_a(tt,:), tau, sigma);
    p_a(tt,:) = aux;
    
    p_ord = aux(aux > 0);
    Hnorm_a(tt) = -sum(p_ord .* log(p_ord)) / log(nPatterns);
end

%% Fig. 4a - Random network
fg1 = figure('OuterPosition', [442 930 859 201]);
imagesc(theta_a');
ylabel('Node position', 'Interpreter', 'latex'); yticks([1 N]);
xlabel('Time', 'Interpreter', 'latex');
title(name_a, 'Interpreter', 'latex', 'FontSize', 12, 'Color', 'black');

cb = colorbar;
clim([-pi pi]);
colormap(hsv);
set(cb, 'TickLabelInterpreter', 'latex', 'Color', 'black');
cb.Ticks = [-pi, 0, pi];
cb.TickLabels = {'$-\pi$', '$0$', '$\pi$'};
set(cb.Label, 'Interpreter', 'latex', 'String', 'Phase (rad)', 'FontSize', 12, 'Color', 'black');
set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 12, 'LineWidth', 2, 'XColor', 'black', 'YColor', 'black');

fg2 = figure('OuterPosition', [441 763 793 201]); 
hold on;
plot(r_a, '-.', 'LineWidth', 3, 'Color', [0.7 0.7 0.7]);
plot(Hnorm_a, 'LineWidth', 3, 'Color', 'black');
ylim([-0.05 1.05]); xlim([1 length(t)]);
xlabel('Time', 'Interpreter', 'latex');
legend('Order parameter', 'Normalized entropy', 'Interpreter', 'latex', 'TextColor', 'black', 'box', 'off');
set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 12, 'LineWidth', 2, 'XColor', 'black', 'YColor', 'black');

%% (b) Distance-dependent network with fixed phase lag
a_b = distance_dependent_graph(N, 0.85);
phi_b = 1.29 * ones(N, N);
epsilon_b = 10;
name_b = 'Distance-dependent network with fixed phase-lag';

rng(1000);
theta0_b = 2 * pi * (rand(N, 1) - 0.5);
theta_b = simulate_KM_phase_lag(a_b, omega, epsilon_b, theta0_b, t, dt, phi_b);

p_b = nan(length(t), nPatterns);
Hnorm_b = nan(length(t), 1);
r_b = nan(length(t), 1);
for tt = 1:length(t)
    r_b(tt) = order_parameter(theta_b(tt,:));

    % periodic boundary: the windows wrap around the ring, giving N windows per snapshot
    theta_pbc = [theta_b(tt,:), theta_b(tt, 1:2*tau)];
    
    aux = ordinal_patterns_circular_m3(theta_pbc, tau, sigma);
    p_b(tt,:) = aux;
    
    p_ord = aux(aux > 0);
    Hnorm_b(tt) = -sum(p_ord .* log(p_ord)) / log(nPatterns);
end

%% Fig. 4b - Distance-dependent network
fg3 = figure('OuterPosition', [441 561 859 201]);
imagesc(theta_b');
ylabel('Node position', 'Interpreter', 'latex'); yticks([1 N]);
xlabel('Time', 'Interpreter', 'latex');
title(name_b, 'Interpreter', 'latex', 'FontSize', 12, 'Color', 'black');

cb = colorbar;
clim([-pi pi]);
colormap(hsv);
set(cb, 'TickLabelInterpreter', 'latex', 'Color', 'black');
cb.Ticks = [-pi, 0, pi];
cb.TickLabels = {'$-\pi$', '$0$', '$\pi$'};
set(cb.Label, 'Interpreter', 'latex', 'String', 'Phase (rad)', 'FontSize', 12, 'Color', 'black');
set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 12, 'LineWidth', 2, 'XColor', 'black', 'YColor', 'black');

fg4 = figure('OuterPosition', [441 388 794 201]); 
hold on;
plot(r_b, '-.', 'LineWidth', 3, 'Color', [0.7 0.7 0.7]);
plot(Hnorm_b, 'LineWidth', 3, 'Color', 'black');
ylim([-0.05 1.05]); xlim([1 length(t)]);
xlabel('Time', 'Interpreter', 'latex');
legend('Order parameter', 'Normalized entropy', 'Interpreter', 'latex', 'TextColor', 'black', 'box', 'off');
set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 12, 'LineWidth', 2, 'XColor', 'black', 'YColor', 'black');

%% (c) k-ring graph with distance-dependent phase lags
k_c = 10;
a_c = double(ring_graph(N, k_c));
phi_c = heterogeneous_phase_lag(a_c, pi, k_c);
epsilon_c = 0.1;
name_c = 'k-ring graph with distance-dependent phase-lag';

rng(1000);
theta0_c = 2 * pi * (rand(N, 1) - 0.5);
theta_c = simulate_KM_phase_lag(a_c, omega, epsilon_c, theta0_c, t, dt, phi_c);

p_c = nan(length(t), nPatterns);
Hnorm_c = nan(length(t), 1);
r_c = nan(length(t), 1);
for tt = 1:length(t)
    r_c(tt) = order_parameter(theta_c(tt,:));

    % periodic boundary: the windows wrap around the ring, giving N windows per snapshot
    theta_pbc = [theta_c(tt,:), theta_c(tt, 1:2*tau)];
    
    aux = ordinal_patterns_circular_m3(theta_pbc, tau, sigma);
    p_c(tt,:) = aux;
    
    p_ord = aux(aux > 0);
    Hnorm_c(tt) = -sum(p_ord .* log(p_ord)) / log(nPatterns);
end

%% Fig. 4c - k-ring graph
fg5 = figure('OuterPosition', [441 186 859 201]);
imagesc(theta_c');
ylabel('Node position', 'Interpreter', 'latex'); yticks([1 N]);
xlabel('Time', 'Interpreter', 'latex');
title(name_c, 'Interpreter', 'latex', 'FontSize', 12, 'Color', 'black');

cb = colorbar;
clim([-pi pi]);
colormap(hsv);
set(cb, 'TickLabelInterpreter', 'latex', 'Color', 'black');
cb.Ticks = [-pi, 0, pi];
cb.TickLabels = {'$-\pi$', '$0$', '$\pi$'};
set(cb.Label, 'Interpreter', 'latex', 'String', 'Phase (rad)', 'FontSize', 12, 'Color', 'black');
set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 12, 'LineWidth', 2, 'XColor', 'black', 'YColor', 'black');

fg6 = figure('OuterPosition', [439 9 793 201]); 
hold on;
plot(r_c, '-.', 'LineWidth', 3, 'Color', [0.7 0.7 0.7]);
plot(Hnorm_c, 'LineWidth', 3, 'Color', 'black');
ylim([-0.05 1.05]); xlim([1 length(t)]);
xlabel('Time', 'Interpreter', 'latex');
legend('Order parameter', 'Normalized entropy', 'Interpreter', 'latex', 'TextColor', 'black', 'box', 'off');
set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 12, 'LineWidth', 2, 'XColor', 'black', 'YColor', 'black');
