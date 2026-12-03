% Fig. 1b-c: spatiotemporal dynamics and phase snapshot of a Kuramoto ring network
clearvars; clc; close all;
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'functions')));

%% Parameters
dt = 0.001; T = 3.0; t = 0:dt:T;
N = 20;                              % number of oscillators
epsilon = 0.6;                       % coupling strength
f_mu = 5;                            % natural frequency (Hz)
omega = 2 * pi * f_mu * ones(N, 1);
phi = zeros(N, N);                   % phase-lag matrix
snapshot_idx = 400;                  % time step of the snapshot

%% Network and simulation
k = 2;                               % neighbors on each side of the ring
a = double(ring_graph(N, k));

rng(123);
theta0 = 2 * pi * (rand(N, 1) - 0.5);
theta = simulate_KM_phase_lag(a, omega, epsilon, theta0, t, dt, phi);

%% Fig. 1b - Spatiotemporal dynamics
fg1 = figure('Units', 'pixels', 'OuterPosition', [842   575   574   277]);
imagesc(theta');
ylabel('Node position', 'Interpreter', 'latex'); 
yticks([1 N]);
xlabel('Time', 'Interpreter', 'latex');

cb = colorbar;
clim([-pi pi]);
colormap(hsv);
set(cb, 'TickLabelInterpreter', 'latex', 'Color', 'black');
cb.Ticks = [-pi, pi];
cb.TickLabels = {'$-\pi$', '$\pi$'};
set(cb.Label, 'Interpreter', 'latex', 'String', 'Phase (rad)', 'FontSize', 12, 'Color', 'black');

set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 12, 'LineWidth', 2, 'XColor', 'black', 'YColor', 'black');

%% Fig. 1c - Phase snapshot
fg2 = figure('Units', 'pixels', 'OuterPosition', [842   325   574   249]);
plot(theta(snapshot_idx, :), '-o', 'LineWidth', 2, 'Color', 'black', 'MarkerEdgeColor', 'black', 'MarkerFaceColor', 'black');
xlim([0, N+1]);
ylim([-3.5, 3.5]);

xlabel('Node index', 'Interpreter', 'latex', 'Color', 'black');
ylabel('Phase (rad)', 'Interpreter', 'latex', 'Color', 'black');
xticks([1, N]);
yticks([-pi, 0, pi]);
yticklabels({'$-\pi$', '$0$', '$\pi$'});

set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 12, 'LineWidth', 2, 'XColor', 'black', 'YColor', 'black');
box off;
