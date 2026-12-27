function save_results(cfg, name, S)
%SAVE_RESULTS  Save the fields of S as variables in cfg.results_dir/name.
if ~exist(cfg.results_dir, 'dir'), mkdir(cfg.results_dir); end
file = fullfile(cfg.results_dir, name);
save(file, '-struct', 'S', '-v7');
fprintf('Saved %s\n', file);
end
