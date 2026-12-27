function [R, found] = checkpoint_load(cfg, tag, key, R, row)
%CHECKPOINT_LOAD  Reuse the stored result of one record (or one case), if there is one with the same key.
%   tag   : name of the file in cfg.results_dir/checkpoints
%   R     : structure of result arrays whose first dimension is the record; row 'row' is filled in
%   found : false when nothing usable is stored; the caller then computes the record
%   The random generator is set to its state at the end of the stored record, so that the following
%   records give the same results as in a run without interruption.
found = false; file = fullfile(cfg.results_dir, 'checkpoints', [tag '.mat']);
if ~cfg.resume_existing_results || ~exist(file, 'file'), return; end
try S = load(file); catch, return; end             % unreadable file: compute again
if ~all(isfield(S, {'key', 'result', 'rng_end'})) || ~isequal(S.key, key), return; end
names = fieldnames(R);
if ~isequal(sort(names), sort(fieldnames(S.result))), return; end
for k = 1:numel(names), R.(names{k})(row,:) = S.result.(names{k}); end
if ~isempty(key.rng), rng(S.rng_end); end
found = true; fprintf('%s: stored result reused\n', tag);
end
