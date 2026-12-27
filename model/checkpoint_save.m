function checkpoint_save(cfg, tag, key, R, row)
%CHECKPOINT_SAVE  Store row 'row' of the arrays in R, with its key and the state of the random generator.
folder = fullfile(cfg.results_dir, 'checkpoints'); if ~exist(folder, 'dir'), mkdir(folder); end
names = fieldnames(R); result = struct();
for k = 1:numel(names), result.(names{k}) = R.(names{k})(row,:); end
S = struct('key', key, 'result', result, 'rng_end', []); if ~isempty(key.rng), S.rng_end = rng; end
part = fullfile(folder, 'incomplete.mat');         % renamed when complete: an interruption leaves no damaged file
save(part, '-struct', 'S', '-v7'); movefile(part, fullfile(folder, [tag '.mat']), 'f');
end
