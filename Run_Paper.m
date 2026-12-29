function Run_Paper(stage, options)
%RUN_PAPER  Entry point: reproduces the figures and tables of the paper. See README.md.
%
%   Run_Paper                       Figures 1-7 and Tables 3-6 from the stored results of the paper
%                                   (results/paper). No NetRAD data are needed; about a minute.
%   Run_Paper('test')               self-test of the main functions (no data needed)
%   Run_Paper('full')               stages speckle, node, models, fusion, bound, temporal, simulation, then
%                                   figures and tables
%   Run_Paper(stage)                one stage, then figures and tables
%   Run_Paper(stage, options)       with options, a structure with the optional fields
%       .records     indices into cfg.records (default 1:21), e.g. struct('records', 14)
%       .data_dir    folder with the ALIGNED_*.mat files
%       .resume      false: compute again the records that are already stored (default true)
%
%   After an interruption, type the same command again: the records already computed are skipped.
%
%   Stage        Function                    Produces
%   'figures'    draw_figures, print_tables  Figures 1-7, Tables 3-6 (default)
%   'preprocess' step0_preprocess            raw NetRAD files -> ALIGNED_*.mat     (run once, before the others)
%   'speckle'    step1_speckle_correlation   rho_sp(1), rho_sp(2)                  (Table 3)
%   'node'       step2_node_prediction       parameters, local P_FA, 1+kappa       (Tables 3, 4; Figure 6)
%   'models'     step3_model_comparison      benchmark models at node level        (Table 5), needs 'node'
%   'fusion'     step4_fusion_design         NP fusion rule, global P_FA and P_D   (Table 6; Figure 7), then 'bound'
%   'bound'      step7_np_bound              NP upper bound of P_D, uses the output of 'fusion' (Figure 7b)
%   'temporal'   step5_temporal_analysis     lag and stationarity diagnostics      (Sections 4.2, 4.4)
%   'simulation' step6_correlation_length    effect of the correlation length      (Figure 5), no data needed
%
%   Recomputed results, figures and tables go to results/rerun; the results of the paper are not changed.
%   The figures and tables of a stage that has not been recomputed are made from results/paper.

if nargin < 1 || isempty(stage), stage = 'figures'; end
if nargin < 2, options = struct(); end
root = fileparts(mfilename('fullpath'));
addpath(root, fullfile(root, 'model'), fullfile(root, 'experiments'), fullfile(root, 'plotting'), ...
        fullfile(root, 'verification', 'tests'));

cfg = Config_Paper();
names = fieldnames(options);
for k = 1:numel(names)
    switch names{k}
        case 'records',  cfg.run_list = options.records;
        case 'data_dir', cfg.data_dir = options.data_dir;
        case 'resume',   cfg.resume_existing_results = options.resume;
        otherwise, error('Unknown option: %s', names{k});
    end
end

source = 'rerun';
switch lower(stage)
    case 'figures',    source = 'paper';
    case 'test',       run_tests(cfg); return
    case 'preprocess', step0_preprocess(cfg, cfg.run_list); return
    case 'speckle',    check_data(cfg); step1_speckle_correlation(cfg);
    case 'node',       check_data(cfg); run_node(cfg);
    case 'models',     check_data(cfg); step3_model_comparison(cfg);
    case 'fusion',     check_data(cfg); step4_fusion_design(cfg); step7_np_bound(cfg);
    case 'bound',      check_data(cfg); step7_np_bound(cfg);
    case 'temporal',   check_data(cfg); step5_temporal_analysis(cfg);
    case 'simulation', step6_correlation_length(cfg);
    case 'full'
        check_data(cfg);
        step1_speckle_correlation(cfg);
        run_node(cfg);
        step3_model_comparison(cfg);
        step4_fusion_design(cfg);
        step7_np_bound(cfg);
        step5_temporal_analysis(cfg);
        step6_correlation_length(cfg);
    otherwise
        error('Unknown stage: %s. Type "help Run_Paper" for the list.', stage);
end
draw_figures(cfg, source);
print_tables(cfg, source);
end

function run_node(cfg)
step2_node_prediction(cfg, 'CA');
step2_node_prediction(cfg, 'OS');
end

function check_data(cfg)
% Stop before a long run when a record is missing.
for name = cfg.records(cfg.run_list)
    file = fullfile(cfg.data_dir, ['ALIGNED_' name{1} '.mat']);
    if ~exist(file, 'file')
        error('File not found: %s. See README.md, Section 3 (NetRAD data).', file);
    end
end
end
