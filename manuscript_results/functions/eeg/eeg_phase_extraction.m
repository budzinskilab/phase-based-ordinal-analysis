function eeg_phase_extraction(edf_folder, out_folder, pattern)
% Alpha-band instantaneous phase of every EDF recording in a folder.
%
% Each channel is band-pass filtered (8-12 Hz Butterworth, 4th order, applied forward and
% backward for zero phase), and the phase is the argument of the analytic signal (Hilbert
% transform). The channels keep the order of the recording and the last second of each
% recording is discarded. Requires MATLAB R2020b or later (edfread) and the Signal
% Processing Toolbox.
%
% Inputs:
%   edf_folder : folder with the .edf recordings (searched recursively)
%   out_folder : folder for the phase files <recording>_phase_hilbert.txt (T x 64, tab-delimited)
%   pattern    : file-name pattern (default '*.edf'), e.g. '*R01.edf' for the eyes-open recordings

if nargin < 3, pattern = '*.edf'; end

Fs = 160;
filter_order = 4;
band = [8 12];

[b, a] = butter(filter_order, band / (Fs/2), 'bandpass');

if ~exist(out_folder, 'dir'), mkdir(out_folder); end
files = dir(fullfile(edf_folder, '**', pattern));

for k = 1:length(files)
    fprintf('Processing: %s\n', files(k).name);

    T = edfread(fullfile(files(k).folder, files(k).name));
    n_seconds = height(T);
    n_channels = width(T);

    % The EDF stores one second per row; concatenate into a continuous signal
    data = zeros(n_seconds * Fs, n_channels);
    for ch = 1:n_channels
        for s = 1:n_seconds
            data((s-1)*Fs + (1:Fs), ch) = T{s, ch}{1};
        end
    end
    data = data(1:end-Fs, :);

    phase = angle(hilbert(filtfilt(b, a, data)));

    [~, name] = fileparts(files(k).name);
    writematrix(phase, fullfile(out_folder, [name '_phase_hilbert.txt']), 'Delimiter', 'tab');
end
end
