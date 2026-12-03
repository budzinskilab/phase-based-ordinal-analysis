%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%                                                                              %%
%% Phase-based spatial ordinal patterns for characterizing oscillatory dynamics %%
%% Robison J. Santos-Silva & Roberto Budzinski                                  %%
%% December 2026                                                                  %%
%%                                                                              %%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% ========================================================================
% CIRCULAR ORDINAL PATTERNS & ENTROPY ANALYSIS
% ========================================================================
% This script loads a phase matrix (T time steps x N nodes) and computes, at each
% time step, the spatial circular ordinal patterns (windows of three nodes along
% the node index, anchored at the central node) and their normalized entropy.
% Requires only base MATLAB (no additional toolboxes).
%
% ========================================================================

clearvars; clc; close all;

%% 1. System & Algorithm Parameters (User Editable)

tau = 1;             % Time delay
sigma = pi/18;       % Threshold for circular patterns
nPatterns = 13;      % Number of possible ordinal patterns (Embedding M=3)

fs = 100;            % Sampling frequency of experimental data or integration step - used for the time axis
trim_start = 1;      % Number of initial points to discard (transient removal)
T_snapshot_1 = 10;   % Specific time step index for the snapshot figures (row number in the data file)
T_snapshot_2 = 2250; % Specific time step index for the snapshot figures (row number in the data file)

%% 2. Data Selection & Loading
% Define the file name directly (no pop-up window)
%Three examples are available here: example_1.txt, example_2.txt, and example_3.txt
filename = 'data_example/example_1.txt'; % Place to put the file

fprintf('Processing file: %s\n', filename);

% Load the data and remove the initial transient frames
theta_data = readmatrix(filename);
theta_data = theta_data(trim_start:end, :);

N = size(theta_data, 2); % Number of oscillators (nodes) = number of columns

% Dynamic time variables based on the file size
Tmax = size(theta_data, 1);
t = 1:Tmax;
time_seconds = t / fs; 

% Calculating order parameter for synchronization
order_p = order_parameter(theta_data, size(theta_data,2));

%% 3. Processing: Ordinal Patterns and Entropy
H = nan(Tmax, 1);
P_all = nan(Tmax, nPatterns); % Stores probabilities for all time steps

fprintf('Computing patterns and entropy for %.2f seconds (%d time steps)...\n', time_seconds(end), Tmax);

for tt = 1:Tmax
    % Compute patterns for the current time step (tt)
    aux_p = ordinal_patterns_circular_m3(theta_data(tt,:), tau, sigma);
    
    % Filter probabilities greater than zero to avoid log(0) errors
    p_ord = aux_p(aux_p > 0);
    
    % Compute Normalized Shannon Entropy
    H(tt) = (-sum(p_ord .* log(p_ord))) / log(nPatterns);
    
    % Save raw probabilities for later visualization
    P_all(tt, :) = aux_p;
end

fprintf('Processing complete! Generating plots...\n');

%% =========================================================================
%% 4. VISUALIZATIONS
%% =========================================================================

%% Figure 1: Entropy Time Series
fig1 = figure('Name', 'Entropy over Time', 'OuterPosition', [567   552   600   219]); 
box off; hold on;
plot(time_seconds, H, 'LineWidth', 1.5, 'Color', 'black');
xlim([0 time_seconds(end)]); 
ylim([-0.05 1.05]);
xlabel('Time', 'Interpreter', 'latex'); 
ylabel('Normalized entropy', 'Interpreter', 'latex');
title('Time Series of Entropy', 'Interpreter', 'latex', 'FontSize', 12);
set(gca, 'TickLabelInterpreter', 'latex', 'fontsize', 12, 'linewidth', 2, 'XColor', 'k', 'YColor', 'k');

%% Figure 2: Snapshot - Phase Dynamics

snapshot_time_sec_1 = time_seconds(T_snapshot_1); % Convert snapshot index to seconds
snapshot_time_sec_2 = time_seconds(T_snapshot_2); % Convert snapshot index to seconds

fig2 = figure('Name', 'Phase Snapshot', 'OuterPosition', [59   284   400   211]); 
box off;
scatter(1:N, theta_data(T_snapshot_1,:), 35, 'filled', 'o', 'MarkerEdgeColor', 'black', 'MarkerFaceColor', 'black');
xlim([0 N+1]); ylim([-3.5 3.5]);
xlabel('Node position', 'Interpreter', 'latex'); 
ylabel('Phase (rad)', 'Interpreter', 'latex');
title(sprintf('Phases at T = %.2f s', snapshot_time_sec_1), 'Interpreter', 'latex', 'FontSize', 12);
xticks([1 round(N/2) N]); 
yticks([-pi 0 pi]); yticklabels({'-$\pi$', '$0$', '$\pi$'});
set(gca, 'TickLabelInterpreter', 'latex', 'fontsize', 12, 'linewidth', 2, 'XColor', 'black', 'YColor', 'black');

fig3 = figure('Name', 'Phase Snapshot', 'OuterPosition', [861   284   400   211]); 
box off;
scatter(1:N, theta_data(T_snapshot_2,:), 35, 'filled', 'o', 'MarkerEdgeColor', 'black', 'MarkerFaceColor', 'black');
xlim([0 N+1]); ylim([-3.5 3.5]);
xlabel('Node position', 'Interpreter', 'latex'); 
ylabel('Phase (rad)', 'Interpreter', 'latex');
title(sprintf('Phases at T = %.2f s', snapshot_time_sec_2), 'Interpreter', 'latex', 'FontSize', 12);
xticks([1 round(N/2) N]); 
yticks([-pi 0 pi]); yticklabels({'-$\pi$', '$0$', '$\pi$'});
set(gca, 'TickLabelInterpreter', 'latex', 'fontsize', 12, 'linewidth', 2, 'XColor', 'black', 'YColor', 'black');

%% Figure 3: Snapshot - Pattern Distribution (Bar Chart)

snapshot_time_sec_1 = time_seconds(T_snapshot_1); % Convert snapshot index to seconds
snapshot_time_sec_2 = time_seconds(T_snapshot_2); % Convert snapshot index to seconds

fig4 = figure('Name', 'Pattern Snapshot', 'OuterPosition', [460   284   400   211]); 
box off;
bar(P_all(T_snapshot_1,:), 0.7, 'FaceColor', 'black', 'EdgeColor', 'black');
xlabel('$\mathcal{P}_j$', 'Interpreter', 'latex'); 
ylabel('$\mathrm{P}(\mathcal{P}_j)$', 'Interpreter', 'latex');
title(sprintf('Pattern Distribution at T = %.2f s', snapshot_time_sec_1), 'Interpreter', 'latex', 'FontSize', 12);

val_max = max(P_all(T_snapshot_1,:));
if val_max == 0; val_max = 1; end % Prevents errors if all values are zero
val_tick = [0, round(val_max / 2, 2), round(val_max, 2)];
ylim([0, val_max * 1.1]); 
yticks(val_tick);
yticklabels(arrayfun(@num2str, val_tick, 'UniformOutput', false));
set(gca, 'TickLabelInterpreter', 'latex', 'fontsize', 12, 'linewidth', 2, 'XColor', 'black', 'YColor', 'black', 'XTickLabelRotation', 45);

fig5 = figure('Name', 'Pattern Snapshot', 'OuterPosition', [1262         284         400         211]); 
box off;
bar(P_all(T_snapshot_2,:), 0.7, 'FaceColor', 'black', 'EdgeColor', 'black');
xlabel('$\mathcal{P}_j$', 'Interpreter', 'latex'); 
ylabel('$\mathrm{P}(\mathcal{P}_j)$', 'Interpreter', 'latex');
title(sprintf('Pattern Distribution at T = %.2f s', snapshot_time_sec_2), 'Interpreter', 'latex', 'FontSize', 12);

val_max = max(P_all(T_snapshot_2,:));
if val_max == 0; val_max = 1; end % Prevents errors if all values are zero
val_tick = [0, round(val_max / 2, 2), round(val_max, 2)];
ylim([0, val_max * 1.1]); 
yticks(val_tick);
yticklabels(arrayfun(@num2str, val_tick, 'UniformOutput', false));
set(gca, 'TickLabelInterpreter', 'latex', 'fontsize', 12, 'linewidth', 2, 'XColor', 'black', 'YColor', 'black', 'XTickLabelRotation', 45);

%% Figure 4: Phase Dynamics

name1 = 'Phase dynamics';

fig6 = figure('OuterPosition', [419   828   852   201]);

imagesc(time_seconds, 1:N, theta_data'); 
ylabel('Node position', 'Interpreter', 'latex'); 
yticks([1 floor(N/2) N]);
xlabel('Time', 'Interpreter', 'latex');
title(name1, 'Interpreter', 'latex', 'FontSize', 12, 'Color', 'black');
cb = colorbar;
clim([-pi pi]);
colormap('hsv'); 
set(cb, 'TickLabelInterpreter', 'latex', 'Color', 'black');
cb.Ticks = [-pi, 0, pi];
cb.TickLabels = {'$-\pi$', '$0$', '$\pi$'};
set(cb.Label, 'Interpreter', 'latex', 'String', 'Phase (rad)', 'FontSize', 12, 'Color', 'black');
set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 12, 'LineWidth', 2, 'XColor', 'black', 'YColor', 'black');

%% Figure 5: Order Parameter (synchronization level)

fig7 = figure('OuterPosition', [88   552   478   219]);

plot(time_seconds, order_p, 'LineWidth', 1.5, 'Color', 'black');
xlim([0 time_seconds(end)]); 
ylim([-0.05 1.05]);
xlabel('Time', 'Interpreter', 'latex'); 
ylabel('Order parameter', 'Interpreter', 'latex');
title('Phase synchronization level', 'Interpreter', 'latex', 'FontSize', 12);
set(gca, 'TickLabelInterpreter', 'latex', 'fontsize', 12, 'linewidth', 2, 'XColor', 'k', 'YColor', 'k');
box off;

fprintf('Script finished successfully.\n');

%% =========================================================================
%% AUXILIARY FUNCTIONS
%% =========================================================================

function [p, counts, patterns] = ordinal_patterns_circular_m3(theta, tau, sigma)
% Spatial circular ordinal patterns (embedding dimension M = 3) of ONE snapshot.
%
% Inputs:
%   theta   : phases (radians) of the N nodes at a single time instant, ordered by
%             node position. The windows run along the node index, not along time.
%   tau     : spacing between the nodes of a window (tau >= 1; tau = 1: consecutive nodes)
%   sigma   : circular equality threshold (radians), sigma > 0
%
% Outputs:
%   p        : probability of each of the 13 patterns (13 x 1)
%   counts   : raw counts of each pattern (13 x 1)
%   patterns : pattern index (1-13) of each window (N - 2*tau x 1); every window is classified
%
% Symbol of a window (x1, x2, x3)
%   1. The window is anchored at its central node x2: the outer phases are measured
%      relative to it and wrapped to a half-open interval of length 2*pi,
%          Delta_minus = W(x1 - x2),   Delta_plus = W(x3 - x2)     (Delta_minus -> phi1, Delta_plus -> phi3 below).
%      Only phase differences enter, so the pattern is invariant under a common
%      rotation theta -> theta + c and does not depend on the interval used to
%      represent the phases. The wrap is implemented on the interval
%      [(N0-2)*pi, N0*pi) with N0 = 0.76; any other N0 gives the same patterns.
%   2. Equality flags (circular distance < sigma):
%          e12 = |x1 - x2| < sigma,  e23 = |x2 - x3| < sigma,  e13 = |x1 - x3| < sigma.
%      Equality within sigma is not transitive, so all flag combinations are resolved
%      explicitly:
%          two or more flags -> 7  (x1 = x2 = x3)
%          only e12          -> 8 (x1 = x2 < x3) or 9 (x1 = x2 > x3), sign of Delta_plus
%          only e23          -> 10 (x2 = x3 > x1) or 11 (x2 = x3 < x1), sign of Delta_minus
%          only e13          -> 12 (x1 = x3 < x2) or 13 (x1 = x3 > x2), sign of Delta_minus
%          no flag           -> 1-6, strict order of (Delta_minus, 0, Delta_plus):
%                               1: x1<x2<x3   2: x1<x3<x2   3: x2<x1<x3
%                               4: x2<x3<x1   5: x3<x1<x2   6: x3<x2<x1

theta = theta(:);
nNodes = length(theta);
maxLag = 2 * tau;

if nNodes <= maxLag
    error('Fewer than 2*tau+1 nodes: increase the number of nodes or decrease tau');
end

nWin = nNodes - maxLag;   % number of windows in the snapshot

% Wrap to the half-open interval [(N0-2)*pi, N0*pi) (N0 arbitrary; the results do not depend on it)
N0 = 0.76;
lower_bound = (N0 - 2) * pi;
upper_bound = N0 * pi;
center_val  = (lower_bound + upper_bound) / 2;
wrapToN0Pi  = @(z) lower_bound + mod(z - lower_bound, 2*pi);

% Windows along the node index
x1 = theta(1:nWin);
x2 = theta(1+tau:nWin+tau);
x3 = theta(1+2*tau:nWin+2*tau);

% Anchor at x2: phi1 = Delta_minus and phi3 = Delta_plus (shifted by center_val, which plays the role of 0)
phi1 = wrapToN0Pi(x1 - x2 + center_val);
phi3 = wrapToN0Pi(x3 - x2 + center_val);

% Circular distances
d12 = abs(phi1 - center_val);
d23 = abs(phi3 - center_val);
d13 = abs(wrapToN0Pi(phi1 - phi3 + center_val) - center_val);

% Equality flags
e12 = d12 < sigma;
e23 = d23 < sigma;
e13 = d13 < sigma;

patterns = zeros(nWin, 1);

% Two or more flags: all three phases are (circularly) equal
idx_full = (e12 & e23) | (e12 & e13) | (e23 & e13);
patterns(idx_full) = 7;

% Exactly one flag: ordered by the sign of the remaining phase difference
idx_rem = (patterns == 0);
patterns(idx_rem & e12 & (phi3 > center_val)) = 8;   % x1 = x2 < x3
patterns(idx_rem & e12 & (phi3 < center_val)) = 9;   % x1 = x2 > x3
patterns(idx_rem & e23 & (phi1 < center_val)) = 10;  % x2 = x3 > x1
patterns(idx_rem & e23 & (phi1 > center_val)) = 11;  % x2 = x3 < x1
patterns(idx_rem & e13 & (phi1 < center_val)) = 12;  % x1 = x3 < x2
patterns(idx_rem & e13 & (phi1 > center_val)) = 13;  % x1 = x3 > x2

% No flag: strict order of (Delta_minus, 0, Delta_plus)
idx = (patterns == 0);
patterns(idx & (phi1 < center_val) & (center_val < phi3)) = 1;  % x1 < x2 < x3
patterns(idx & (phi1 < phi3) & (phi3 < center_val)) = 2;        % x1 < x3 < x2
patterns(idx & (center_val < phi1) & (phi1 < phi3)) = 3;        % x2 < x1 < x3
patterns(idx & (center_val < phi3) & (phi3 < phi1)) = 4;        % x2 < x3 < x1
patterns(idx & (phi3 < phi1) & (phi1 < center_val)) = 5;        % x3 < x1 < x2
patterns(idx & (phi3 < center_val) & (center_val < phi1)) = 6;  % x3 < x2 < x1

% Counts and probabilities (vectorized)
counts = histcounts(patterns, 0.5:13.5)';
p = counts / sum(counts);
end

function r = order_parameter( ang, NN )

r = (1/NN) * sum( exp(1i*ang), 2 );
r = abs(r);

end