% Alpha-band phase of the resting-state EEG recordings used in Fig. 5.
%
% Input : EEG Motor Movement/Imagery Dataset (PhysioNet), 109 participants. Download it into
%         eeg_raw/ (any sub-folder layout, e.g. eeg_raw/S001/S001R01.edf). The recordings
%         S###R01.edf are the eyes-open baseline and S###R02.edf the eyes-closed baseline.
% Output: eeg_phase_data/open/*.txt and eeg_phase_data/closed/*.txt
clearvars; clc;
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'functions')));

raw_root = fullfile(fileparts(mfilename('fullpath')), 'eeg_raw');
out_root = fullfile(fileparts(mfilename('fullpath')), 'eeg_phase_data');

eeg_phase_extraction(raw_root, fullfile(out_root, 'open'),   '*R01.edf');
eeg_phase_extraction(raw_root, fullfile(out_root, 'closed'), '*R02.edf');
