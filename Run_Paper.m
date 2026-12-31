function Run_Paper(stage, options)
%RUN_PAPER  Entry point: reproduces the figures and tables of the paper. See README.md.
%
%   Run_Paper                       Figures 1-8 and Tables 3-7 from the stored results of the paper
%                                   (results/paper). No NetRAD data are needed; about a minute.
%   Run_Paper('test')               self-test of the main functions (no data needed)
%   Run_Paper('full')               all the stages below except preprocess, then figures and tables
%   Run_Paper(stage)                one stage, then figures and tables
%   Run_Paper(stage, options)       with options, a structure with the optional fields
%       .records     indices into cfg.records (default 1:21; for lowlevel the four records
%                    of the paper), e.g. struct('records', 14)
%       .data_dir    folder with the ALIGNED_*.mat files
%       .resume      false: compute again the records that are already stored (default true)
%
%   After an interruption, type the same command again: the records already computed are skipped. The two short
%   steps 7 and 8 ('detection', 'lowlevel') store their results only at the end and start again from the beginning.
%
%   Stage        Function                    Produces
%   'figures'    draw_figures, print_tables  Figures 1-8, Tables 3-7 (default)
%   'preprocess' step0_preprocess            raw NetRAD files -> ALIGNED_*.mat     (run once, before the others)
%   'speckle'    step1_speckle_correlation   rho_sp(1), rho_sp(2)                  (Table 3)
%   'node'       step2_node_prediction       parameters, local P_FA, 1+kappa       (Tables 3, 4; Figure 6)
%   'models'     step3_model_comparison      benchmark models at node level        (Table 5), needs 'node'
%   'fusion'     step4_fusion_design         NP fusion rule, global P_FA and P_D   (Tables 6, 7; Figures 7, 8)
%   'detection'  step7_detection_curves      P_D against SCNR and actual P_FA      (Figure 8), no data needed; also run by 'fusion'
%   'lowlevel'   step8_low_level_check       local P_FA at an actual P_FA of 1e-5  (Section 4.4)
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
        case 'records',  cfg.run_list = options.records; cfg.low.run_list = options.records;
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
    case 'fusion',     check_data(cfg); step4_fusion_design(cfg); step7_detection_curves(cfg, source);
    case 'detection',  step7_detection_curves(cfg, source);
    case 'lowlevel',   low = cfg; low.run_list = cfg.low.run_list; check_data(low); step8_low_level_check(cfg);
    case 'temporal',   check_data(cfg); step5_temporal_analysis(cfg);
    case 'simulation', step6_correlation_length(cfg);
    case 'full'
        check_data(cfg);
        step1_speckle_correlation(cfg);
        run_node(cfg);
        step3_model_comparison(cfg);
        step4_fusion_design(cfg);
        step7_detection_curves(cfg, source);
        step5_temporal_analysis(cfg);
        step8_low_level_check(cfg);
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
