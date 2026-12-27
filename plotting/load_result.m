function S = load_result(cfg, name, source)
%LOAD_RESULT  Result file from results/paper, or from results/rerun when source = 'rerun' and it exists there.
file = fullfile(cfg.paper_dir, name);
if strcmp(source, 'rerun')
    new = fullfile(cfg.results_dir, name);
    if exist(new, 'file'), file = new; else, fprintf('  %s: not recomputed, using results/paper\n', name); end
end
S = load(file);
end
