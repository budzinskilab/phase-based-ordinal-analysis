% Fig. 5: phase-based spatial ordinal analysis of resting-state EEG (eyes open vs. eyes closed)
% Requires the alpha-band phase files produced by eeg_preprocessing.m (see the EEG data section of the README).
clearvars; clc; close all;
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'functions')));

%% Parameters
data_root     = fullfile(fileparts(mfilename('fullpath')), 'eeg_phase_data');
folder_open   = fullfile(data_root, 'open');
folder_closed = fullfile(data_root, 'closed');

N = 64;                              % number of channels
tau = 1;                             % spacing between the nodes of a window
sigma = pi/18;                       % equality threshold
nPatterns = 13;
Tmax = 9410;                         % samples analyzed per recording (after discarding the first 29)
t = 1:Tmax;
fs = 160;                            % sampling frequency (Hz)
x_pdf = linspace(0, 1, 300);

T1 = 2000;                           % time step of the snapshots (participants A and B)
rep_parts = [50, 80];                % indices of participants A and B

%% Colors (Okabe-Ito palette)
color_c = [213, 94, 0]/255;          % eyes closed
color_o = [0, 114, 178]/255;         % eyes open

%% Files
if ~isfolder(folder_open) || ~isfolder(folder_closed)
    error('Phase files not found in %s. Run eeg_preprocessing.m first (see the EEG data section of the README).', data_root);
end
files_open   = dir(fullfile(folder_open, '*.txt'));
files_closed = dir(fullfile(folder_closed, '*.txt'));
[~, idx] = sort({files_open.name}); files_open = files_open(idx);
[~, idx] = sort({files_closed.name}); files_closed = files_closed(idx);

if length(files_open) ~= length(files_closed)
    error('The folders contain a different number of files.');
end
nPart = length(files_open);
fprintf('Total participants: %d\n', nPart);

%% Spatial permutation entropy of every participant and condition
H_open   = zeros(nPart, Tmax);
H_closed = zeros(nPart, Tmax);

% phases and pattern probabilities are stored only for participants A and B
theta_rep_open = cell(2,1); theta_rep_closed = cell(2,1);
p_rep_open     = cell(2,1); p_rep_closed     = cell(2,1);

for s = 1:nPart
    fprintf('Processing Participant %d/%d\n', s, nPart);
    
    theta_open_s   = readmatrix(fullfile(folder_open, files_open(s).name));
    theta_closed_s = readmatrix(fullfile(folder_closed, files_closed(s).name));
    theta_open_s   = theta_open_s(30:end, :);
    theta_closed_s = theta_closed_s(30:end, :);
    
    H_open_s   = nan(length(t), 1);
    H_closed_s = nan(length(t), 1);
    
    is_rep = find(s == rep_parts); 
    if ~isempty(is_rep)
        p_open_temp   = nan(length(t), nPatterns);
        p_closed_temp = nan(length(t), nPatterns);
    end
    
    for tt = 1:length(t)
        aux_open = ordinal_patterns_circular_m3(theta_open_s(tt,:), tau, sigma);
        p_ord_open = aux_open(aux_open > 0);
        H_open_s(tt) = (-sum(p_ord_open .* log(p_ord_open))) / log(nPatterns);
        
        aux_closed = ordinal_patterns_circular_m3(theta_closed_s(tt,:), tau, sigma);
        p_ord_closed = aux_closed(aux_closed > 0);
        H_closed_s(tt) = (-sum(p_ord_closed .* log(p_ord_closed))) / log(nPatterns);
        
        if ~isempty(is_rep)
            p_open_temp(tt,:)   = aux_open * N;
            p_closed_temp(tt,:) = aux_closed * N;
        end
    end
    
    H_open(s, :)   = H_open_s;
    H_closed(s, :) = H_closed_s;
    
    if ~isempty(is_rep)
        theta_rep_open{is_rep}   = theta_open_s;
        theta_rep_closed{is_rep} = theta_closed_s;
        p_rep_open{is_rep}       = p_open_temp;
        p_rep_closed{is_rep}     = p_closed_temp;
    end
end

%% Participant A
i_A = 1;
part_idx_A = rep_parts(i_A);
x_pos_A = 413;

%% Fig. 5c (top) - Participant A: density of the entropy
pdf_open_A   = ksdensity(H_open(part_idx_A, :), x_pdf);
pdf_closed_A = ksdensity(H_closed(part_idx_A, :), x_pdf);

fg1 = figure('OuterPosition', [x_pos_A 680 629 400]); hold on; box off;
plot(x_pdf, pdf_open_A, 'Color', color_o, 'LineWidth', 3);
plot(x_pdf, pdf_closed_A, '-.', 'Color', color_c, 'LineWidth', 3);
xlim([0.3, inf]);
xlabel('Normalized entropy', 'Interpreter', 'latex'); ylabel('Density', 'Interpreter', 'latex');
legend({'Open', 'Closed'}, 'Interpreter', 'latex', 'TextColor', 'black', 'box', 'off', 'Location', 'best');
set(gca, 'TickLabelInterpreter', 'latex', 'fontsize', 12, 'linewidth', 2, 'XColor', 'k', 'YColor', 'k');

%% Fig. 5c (bottom) - Participant A: snapshot, eyes open
fg2 = figure('OuterPosition', [x_pos_A 472 314 207]); box off;
scatter(1:N, theta_rep_open{i_A}(T1,:), 25, 'filled', 'o', 'MarkerEdgeColor', color_o, 'MarkerFaceColor', color_o);
xlim([0 N+1]); ylim([-3.5 3.5]);
xlabel('Node position', 'Interpreter', 'latex'); ylabel('Phase (rad)', 'Interpreter', 'latex');
xticks([1 N]); yticks([-pi 0 pi]); yticklabels({'-$\pi$', '$0$', '$\pi$'});
set(gca, 'TickLabelInterpreter', 'latex', 'fontsize', 12, 'linewidth', 2, 'XColor', color_o, 'YColor', color_o);

fg3 = figure('OuterPosition', [x_pos_A 264 314 207]); box off;
bar(p_rep_open{i_A}(T1,:) / N, 0.7, 'FaceColor', color_o, 'EdgeColor', color_o);
set(gca, 'TickLabelInterpreter', 'latex', 'fontsize', 12, 'linewidth', 2, 'XColor', color_o, 'YColor', color_o, 'XTickLabelRotation', 45);
val_max_A_op = max(p_rep_open{i_A}(T1,:) / N);
val_tick_A_op = [0, round(val_max_A_op / 2, 2), round(val_max_A_op, 2)];
ylim([0, round(val_max_A_op, 2) + 0.01]); yticks(val_tick_A_op);
yticklabels(arrayfun(@num2str, val_tick_A_op, 'UniformOutput', false));
xlabel('$\mathcal{P}_j$', 'Interpreter', 'latex'); ylabel('$\mathrm{P}(\mathcal{P}_j)$', 'Interpreter', 'latex');

%% Fig. 5c (bottom) - Participant A: snapshot, eyes closed
fg4 = figure('OuterPosition', [x_pos_A+315 472 314 207]); box off;
scatter(1:N, theta_rep_closed{i_A}(T1,:), 25, 'filled', 'o', 'MarkerEdgeColor', color_c, 'MarkerFaceColor', color_c);
xlim([0 N+1]); ylim([-3.5 3.5]);
xlabel('Node position', 'Interpreter', 'latex'); ylabel('Phase (rad)', 'Interpreter', 'latex');
xticks([1 N]); yticks([-pi 0 pi]); yticklabels({'-$\pi$', '$0$', '$\pi$'});
set(gca, 'TickLabelInterpreter', 'latex', 'fontsize', 12, 'linewidth', 2, 'XColor', color_c, 'YColor', color_c);

fg5 = figure('OuterPosition', [x_pos_A+315 264 314 207]); box off;
bar(p_rep_closed{i_A}(T1,:) / N, 0.7, 'FaceColor', color_c, 'EdgeColor', color_c);
set(gca, 'TickLabelInterpreter', 'latex', 'fontsize', 12, 'linewidth', 2, 'XColor', color_c, 'YColor', color_c, 'XTickLabelRotation', 45);
val_max_A_cl = max(p_rep_closed{i_A}(T1,:) / N);
val_tick_A_cl = [0, round(val_max_A_cl / 2, 2), round(val_max_A_cl, 2)];
ylim([0, round(val_max_A_cl, 2) + 0.01]); yticks(val_tick_A_cl);
yticklabels(arrayfun(@num2str, val_tick_A_cl, 'UniformOutput', false));
xlabel('$\mathcal{P}_j$', 'Interpreter', 'latex'); ylabel('$\mathrm{P}(\mathcal{P}_j)$', 'Interpreter', 'latex');

%% Participant B
i_B = 2;
part_idx_B = rep_parts(i_B);
x_pos_B = 1043;

%% Fig. 5d (top) - Participant B: density of the entropy
pdf_open_B   = ksdensity(H_open(part_idx_B, :), x_pdf);
pdf_closed_B = ksdensity(H_closed(part_idx_B, :), x_pdf);

fg6 = figure('OuterPosition', [x_pos_B 680 629 400]); hold on; box off;
plot(x_pdf, pdf_open_B, 'Color', color_o, 'LineWidth', 3);
plot(x_pdf, pdf_closed_B, '-.', 'Color', color_c, 'LineWidth', 3);
xlim([0.3, inf]);
xlabel('Normalized entropy', 'Interpreter', 'latex'); ylabel('Density', 'Interpreter', 'latex');
legend({'Open', 'Closed'}, 'Interpreter', 'latex', 'TextColor', 'black', 'box', 'off', 'Location', 'best');
set(gca, 'TickLabelInterpreter', 'latex', 'fontsize', 12, 'linewidth', 2, 'XColor', 'k', 'YColor', 'k');

%% Fig. 5d (bottom) - Participant B: snapshot, eyes open
fg7 = figure('OuterPosition', [x_pos_B 472 314 207]); box off;
scatter(1:N, theta_rep_open{i_B}(T1,:), 25, 'filled', 'o', 'MarkerEdgeColor', color_o, 'MarkerFaceColor', color_o);
xlim([0 N+1]); ylim([-3.5 3.5]);
xlabel('Node position', 'Interpreter', 'latex'); ylabel('Phase (rad)', 'Interpreter', 'latex');
xticks([1 N]); yticks([-pi 0 pi]); yticklabels({'-$\pi$', '$0$', '$\pi$'});
set(gca, 'TickLabelInterpreter', 'latex', 'fontsize', 12, 'linewidth', 2, 'XColor', color_o, 'YColor', color_o);

fg8 = figure('OuterPosition', [x_pos_B 264 314 207]); box off;
bar(p_rep_open{i_B}(T1,:) / N, 0.7, 'FaceColor', color_o, 'EdgeColor', color_o);
set(gca, 'TickLabelInterpreter', 'latex', 'fontsize', 12, 'linewidth', 2, 'XColor', color_o, 'YColor', color_o, 'XTickLabelRotation', 45);
val_max_B_op = max(p_rep_open{i_B}(T1,:) / N);
val_tick_B_op = [0, round(val_max_B_op / 2, 2), round(val_max_B_op, 2)];
ylim([0, round(val_max_B_op, 2) + 0.01]); yticks(val_tick_B_op);
yticklabels(arrayfun(@num2str, val_tick_B_op, 'UniformOutput', false));
xlabel('$\mathcal{P}_j$', 'Interpreter', 'latex'); ylabel('$\mathrm{P}(\mathcal{P}_j)$', 'Interpreter', 'latex');

%% Fig. 5d (bottom) - Participant B: snapshot, eyes closed
fg9 = figure('OuterPosition', [x_pos_B+315 472 314 207]); box off;
scatter(1:N, theta_rep_closed{i_B}(T1,:), 25, 'filled', 'o', 'MarkerEdgeColor', color_c, 'MarkerFaceColor', color_c);
xlim([0 N+1]); ylim([-3.5 3.5]);
xlabel('Node position', 'Interpreter', 'latex'); ylabel('Phase (rad)', 'Interpreter', 'latex');
xticks([1 N]); yticks([-pi 0 pi]); yticklabels({'-$\pi$', '$0$', '$\pi$'});
set(gca, 'TickLabelInterpreter', 'latex', 'fontsize', 12, 'linewidth', 2, 'XColor', color_c, 'YColor', color_c);

fg10 = figure('OuterPosition', [x_pos_B+315 264 314 207]); box off;
bar(p_rep_closed{i_B}(T1,:) / N, 0.7, 'FaceColor', color_c, 'EdgeColor', color_c);
set(gca, 'TickLabelInterpreter', 'latex', 'fontsize', 12, 'linewidth', 2, 'XColor', color_c, 'YColor', color_c, 'XTickLabelRotation', 45);
val_max_B_cl = max(p_rep_closed{i_B}(T1,:) / N);
val_tick_B_cl = [0, round(val_max_B_cl / 2, 2), round(val_max_B_cl, 2)];
ylim([0, round(val_max_B_cl, 2) + 0.01]); yticks(val_tick_B_cl);
yticklabels(arrayfun(@num2str, val_tick_B_cl, 'UniformOutput', false));
xlabel('$\mathcal{P}_j$', 'Interpreter', 'latex'); ylabel('$\mathrm{P}(\mathcal{P}_j)$', 'Interpreter', 'latex');

%% All participants
%% Fig. 5b - Mean entropy over time
mean_entropy_open   = mean(H_open, 2, 'omitnan');
mean_entropy_closed = mean(H_closed, 2, 'omitnan');
diffvals = mean_entropy_open - mean_entropy_closed;

fg11 = figure('OuterPosition', [413    31   741   232]); hold on; box off;
plot(t/fs, mean(H_open, 1), 'LineWidth', 2, 'Color', color_o);
plot(t/fs, mean(H_closed, 1), 'LineWidth', 2, 'Color', color_c);
xlim([1 length(t)]/fs); ylim([0.73 0.95]);
xlabel('Time (s)', 'Interpreter', 'latex'); ylabel('Normalized entropy', 'Interpreter', 'latex');
legend('Open','Closed', 'Interpreter', 'latex', 'TextColor', 'k', 'box', 'off', 'Location', 'best');
set(gca, 'TickLabelInterpreter', 'latex', 'fontsize', 12, 'linewidth', 2, 'XColor', 'k', 'YColor', 'k');

%% Density of the entropy of every participant
all_pdf_open   = zeros(nPart, length(x_pdf));
all_pdf_closed = zeros(nPart, length(x_pdf));

for s = 1:nPart
    all_pdf_open(s, :)   = ksdensity(H_open(s, :), x_pdf);
    all_pdf_closed(s, :) = ksdensity(H_closed(s, :), x_pdf);
end

%% Fig. 5e - Densities of all participants
fg12 = figure('Color', 'w', 'OuterPosition', [12   731   400   349], 'InvertHardcopy', 'off'); 
hold on; box off;

plot(x_pdf, all_pdf_open', 'Color', [color_o 0.15], 'LineWidth', 0.5);
plot(x_pdf, all_pdf_closed', 'Color', [color_c 0.15], 'LineWidth', 0.5);

xlim([0.35 inf]); ylim([-inf 15]);
set(gca, 'TickLabelInterpreter', 'latex', 'fontsize', 12, 'linewidth', 2, 'XColor', 'k', 'YColor', 'k');
set(gca, 'XTick', [], 'YTick', [], 'XTickLabel', [], 'YTickLabel', []);

%% Fig. 5e - Mean density
fg13 = figure('OuterPosition', [12   381   400   349]); hold on; box off;
h_open  = plot(x_pdf, mean(all_pdf_open, 1), 'Color', color_o, 'LineWidth', 4);
h_closed = plot(x_pdf, mean(all_pdf_closed, 1), '-.', 'Color', color_c, 'LineWidth', 4);
xlim([0.35 inf]); ylim([-inf 15]);
title('Mean PDF for all participants', 'Interpreter', 'latex', 'FontSize', 12);
xlabel('Normalized entropy', 'Interpreter', 'latex'); ylabel('Density', 'Interpreter', 'latex');
legend([h_open, h_closed], {'Open', 'Closed'}, 'Interpreter', 'latex', 'TextColor', 'k', 'box', 'off', 'Location', 'best');
set(gca, 'TickLabelInterpreter', 'latex', 'fontsize', 12, 'linewidth', 2, 'XColor', 'k', 'YColor', 'k');

%% Fig. 5f - Distribution of the entropy difference (open - closed)
fg14 = figure('OuterPosition', [12    31   400   349]); hold on; box off;
x_diff = linspace(min(diffvals), max(diffvals), 300);
pdf_diff = ksdensity(diffvals, x_diff);
plot(x_diff, pdf_diff, 'Color', 'black', 'LineWidth', 3);
xline(0, '--', 'Color', [0.7 0.7 0.7], 'LineWidth', 2);
ylim([-inf 15]);
xlabel('Entropy', 'Interpreter', 'latex'); ylabel('Density', 'Interpreter', 'latex');
title('Entropy difference (Open - Closed)', 'Interpreter', 'latex', 'FontSize', 12);
set(gca, 'TickLabelInterpreter', 'latex', 'fontsize', 12, 'linewidth', 2, 'XColor', 'k', 'YColor', 'k');

%% Spatial surrogate: the 64 channels are randomly permuted (one permutation per participant,
%% applied to both conditions), which destroys the scalp neighborhoods
rng(1000);
H_surr_open   = zeros(nPart, Tmax);
H_surr_closed = zeros(nPart, Tmax);

for s = 1:nPart
    theta_open_s   = readmatrix(fullfile(folder_open, files_open(s).name));
    theta_closed_s = readmatrix(fullfile(folder_closed, files_closed(s).name));
    
    perm_chan = randperm(N);
    theta_open_surr   = theta_open_s(30:end, perm_chan);
    theta_closed_surr = theta_closed_s(30:end, perm_chan);
    
    for tt = 1:length(t)
        aux_so = ordinal_patterns_circular_m3(theta_open_surr(tt,:), tau, sigma);
        p_so   = aux_so(aux_so > 0);
        H_surr_open(s, tt) = -sum(p_so .* log(p_so)) / log(nPatterns);
        
        aux_sc = ordinal_patterns_circular_m3(theta_closed_surr(tt,:), tau, sigma);
        p_sc   = aux_sc(aux_sc > 0);
        H_surr_closed(s, tt) = -sum(p_sc .* log(p_sc)) / log(nPatterns);
    end
end

mean_surr_open   = mean(H_surr_open, 2, 'omitnan');
mean_surr_closed = mean(H_surr_closed, 2, 'omitnan');
diffvals_surr    = mean_surr_open - mean_surr_closed;

%% Paired statistical tests across participants
[~, p_ttest, ci, stats_t] = ttest(mean_entropy_open, mean_entropy_closed);
[p_wilcox, ~, stats_w]    = signrank(mean_entropy_open, mean_entropy_closed);
cohen_dz                  = mean(diffvals) / std(diffvals);

diff_real_vs_surr                = diffvals - diffvals_surr;
[~, p_ctrl, ci_ctrl, stats_ctrl] = ttest(diffvals, diffvals_surr);
[p_ctrl_w, ~, stats_ctrl_w]      = signrank(diffvals, diffvals_surr);
cohen_dz_ctrl                    = mean(diff_real_vs_surr) / std(diff_real_vs_surr);

fprintf('\n=== SUBJECT-LEVEL STATISTICS (n = %d) ===\n', nPart);
fprintf('Anatomical Montage (Open vs. Closed):\n');
fprintf('  Open:               %.4f +/- %.4f\n', mean(mean_entropy_open), std(mean_entropy_open));
fprintf('  Closed:             %.4f +/- %.4f\n', mean(mean_entropy_closed), std(mean_entropy_closed));
fprintf('  Diff (O - C):       %.4f +/- %.4f [95%% CI: %.4f, %.4f]\n', mean(diffvals), std(diffvals), ci(1), ci(2));
fprintf('  Paired t-test:      t(%d) = %.2f, p = %.2e, Cohen''s d_z = %.2f\n', stats_t.df, stats_t.tstat, p_ttest, cohen_dz);
fprintf('  Wilcoxon test:      Z = %.2f, p = %.2e\n', stats_w.zval, p_wilcox);

fprintf('\nShuffled Montage (Spatial Surrogate):\n');
fprintf('  Surr Open:          %.4f +/- %.4f\n', mean(mean_surr_open), std(mean_surr_open));
fprintf('  Surr Closed:        %.4f +/- %.4f\n', mean(mean_surr_closed), std(mean_surr_closed));
fprintf('  Surr Diff (O - C):  %.4f +/- %.4f\n', mean(diffvals_surr), std(diffvals_surr));
fprintf('  Real vs. Surr Diff: %.4f +/- %.4f [95%% CI: %.4f, %.4f]\n', ...
    mean(diff_real_vs_surr), std(diff_real_vs_surr), ci_ctrl(1), ci_ctrl(2));
fprintf('  Paired t-test:      t(%d) = %.2f, p = %.2e, Cohen''s d_z = %.2f\n', ...
    stats_ctrl.df, stats_ctrl.tstat, p_ctrl, cohen_dz_ctrl);
fprintf('  Wilcoxon test:      Z = %.2f, p = %.2e\n', stats_ctrl_w.zval, p_ctrl_w);