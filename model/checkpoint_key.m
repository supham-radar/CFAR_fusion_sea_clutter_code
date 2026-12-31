function key = checkpoint_key(cfg, sections, P, valid, use_rng)
%CHECKPOINT_KEY  Everything that determines the result of one record (or one case) of a stage.
%   A stored result is reused only if its key is identical, see CHECKPOINT_LOAD.
%   sections : names of the groups of cfg used by the stage, e.g. {'node','compare'}
%   P, valid : data of the record from LOAD_RECORD ([] when the stage uses no data)
%   use_rng  : true when the random stream continues from one record to the next. The key then holds the
%              state of the generator before the record, so the seed and all earlier records are covered.
groups = {'node', 'compare', 'fusion', 'curve', 'low', 'time', 'sim'};
other  = {'root_dir', 'data_dir', 'results_dir', 'paper_dir', 'raw_dir', 'raw_rti_dir', 'records', 'run_list', ...
          'resume_existing_results'};
drop = [setdiff(groups, sections), other];
key.settings = rmfield(cfg, drop(isfield(cfg, drop)));
key.software = 'MATLAB'; if exist('OCTAVE_VERSION', 'builtin'), key.software = 'Octave'; end
key.data = [];
if ~isempty(P)                                     % size, number of valid pulses, sums over one pulse out of 97
    part = cellfun(@(X) sum(sum(X(1:97:end,:), 1)), P);
    key.data = [size(P{1}), nnz(valid), part];
end
key.rng = []; if use_rng, key.rng = rng; end
end
