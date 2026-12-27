function [P, valid] = load_record(cfg, name)
%LOAD_RECORD  Read one aligned NetRAD record.
%   P     : 1x3 cell, P{n} = intensity of node n [pulses x range cells] (double)
%   valid : logical column, true for pulses free of WiFi interference at both N1 and N2
%   Returns P = [] when the file does not exist.
file = fullfile(cfg.data_dir, ['ALIGNED_' name '.mat']);
if ~exist(file, 'file')
    fprintf('Record %s skipped: %s not found\n', name, file); P = []; valid = []; return
end
S = load(file, 'P_N1', 'P_N2', 'P_N3', 'bad_N1', 'bad_N2');
P = {double(S.P_N1), double(S.P_N2), double(S.P_N3)};
valid = ~(S.bad_N1(:) | S.bad_N2(:));
% The published cell-selection table gives 71 cells for N3 of record 1254 but 61 for N1 and N2.
% The first cell is right (constant N3-N1 offset of 231 bins), so the extra cells at the end are dropped.
nc = size(P{1}, 2);
if size(P{3}, 2) > nc
    fprintf('Record %s: N3 cut from %d to %d cells\n', name, size(P{3}, 2), nc); P{3} = P{3}(:, 1:nc);
end
end
