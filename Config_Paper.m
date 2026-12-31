function cfg = Config_Paper()
%CONFIG_PAPER  All user settings and processing parameters of the paper, in one place.
%
%   cfg = CONFIG_PAPER() returns the structure used by Run_Paper.m and by every experiments/step*.m function.
%   Section A must be adapted to your computer only to recompute the results from the NetRAD data.
%   Section B holds the values used in the paper (Table 2); change them only to run a different experiment.

% =========================== A. PATHS (edit here) ============================
cfg.root_dir    = fileparts(mfilename('fullpath'));       % folder of this package
cfg.data_dir    = fullfile(cfg.root_dir, 'data');         % folder with the 21 files ALIGNED_<hhmm>.mat
cfg.results_dir = fullfile(cfg.root_dir, 'results', 'rerun');  % output of steps 1-8 (results/paper is never overwritten)
cfg.paper_dir   = fullfile(cfg.root_dir, 'results', 'paper');  % stored results of the paper

% Continue an interrupted run: records already computed with the same settings and data are read from
% results/rerun/checkpoints instead of being computed again; the results are the same as without interruption.
% This applies to steps 1-6; steps 7 and 8 are short and store their results only when the whole step is finished.
cfg.resume_existing_results = true;    % false: compute everything again

% Only for step0_preprocess (raw NetRAD files -> ALIGNED_*.mat, written to cfg.data_dir):
cfg.raw_dir     = fullfile(cfg.data_dir, 'raw');         % folder with the sub-folders N1, N2 and N3
cfg.raw_rti_dir = fullfile(cfg.raw_dir, 'N3');   % N3 files RTI_Node3_<hhmm>.mat (from the folder "RTI patches AbsValueOnly")

% ===================== B. PARAMETERS USED IN THE PAPER =======================
% --- records ---
cfg.records = {'1113','1118','1123','1128','1132','1139','1146', ...   % HH, bistatic angle 60 75 85 90 95 105 120 deg
               '1239','1243','1247','1251','1254','1258','1302', ...   % VH (transmit V, N3 receives H)
               '1446','1450','1457','1501','1508','1512','1518'};      % VV
cfg.run_list = 1:21;          % records to process (indices into cfg.records). Keep 1:21 to reproduce the paper:
                              % the random-number stream runs through the records in this order.
cfg.pairs = [1 2; 1 3; 2 3];  % node pairs (N1-N2, N1-N3, N2-N3)

% --- local CFAR detector ---
cfg.M  = 16;                  % number of reference cells (M/2 on each side)
cfg.G  = 1;                   % guard cells on each side of the test cell
cfg.q  = 14;                  % order of OS-CFAR (used when the detector is 'OS')
cfg.W  = cfg.M/2 + cfg.G;     % half width of the CFAR window (cells)
cfg.Dw = 2*cfg.W + 1;         % full window length (cells), test cell at position W+1

% --- texture estimate (moving average in time) ---
cfg.n_avg = 200;              % pulses averaged on each side of the current pulse (0.2 s at PRF 1 kHz)
cfg.n_gap = 30;               % pulses excluded on each side of the current pulse (speckle still correlated)
cfg.n_quantiles = 2e4;        % points of the empirical texture distribution

% --- speckle range correlation rho_sp(d) = exp(-(d/l)^xi), common to all nodes ---
cfg.rho_sp = [0.72 0.30];     % rho_sp(1), rho_sp(2); estimated by step1_speckle_correlation

% --- Monte Carlo size of the Gaussian-to-texture correlation map ---
cfg.n_map = 1e5;              % steps 2 and 3 (step 4 uses cfg.fusion.n_map)

% --- node-level prediction (steps 2 and 3) ---
cfg.node.p_list  = [1e-2 1e-3];     % nominal local false alarm probabilities
cfg.node.n_mc    = 1e5;             % window samples for the predicted probabilities
cfg.node.n_os    = 2;               % speckle draws per window sample (OS-CFAR only)
cfg.node.r_grid  = -1:0.05:1;       % grid used to invert the correlation map for c_ij
cfg.node.n_block = 5000;            % bootstrap block length (pulses, 5 s)
cfg.node.n_boot  = 300;             % bootstrap resamples for the 95% confidence intervals
cfg.node.seed    = 1;               % random seed of step 2
cfg.compare.seed = 2;               % random seed of step 3
cfg.copula_thin  = 25;              % the t copula is fitted on one valid pulse out of 25 (nominally 25 ms), at most 3e4 points

% --- fusion design (step 4) ---
cfg.fusion.alpha0  = logspace(-4, -2, 5);        % design levels of the global false alarm probability
cfg.fusion.p_grid  = logspace(-3.5, -0.5, 13);   % grid of nominal local false alarm probabilities
cfg.fusion.SCNR_dB = [10 10 10];                 % signal-to-clutter-plus-noise ratio at N1, N2, N3 (Swerling I)
cfg.fusion.n_mc    = 8e5;                        % window samples of the model
cfg.fusion.n_map   = 2e6;                        % samples of the correlation map; the independent rule is sensitive to it
cfg.fusion.n_batch = 4e4;                        % samples computed at a time (limits the memory only)
cfg.fusion.r_grid  = -0.98:0.02:1;               % grid used to invert the correlation map for c_ij
cfg.fusion.sweep_dB = 0:2.5:30;                  % SCNRs at which the rules designed at SCNR_dB are tested (Figure 8a)
cfg.fusion.n_sweep = 8e4;                        % window samples of the model at each of these SCNRs, except SCNR_dB (n_mc samples)
cfg.fusion.seed    = 7;                          % random seed of step 4

% --- detection curves (step 7, Figure 8b) ---
cfg.curve.alpha    = 10.^(-7:0.125:-0.5);        % design levels at which each scheme is redesigned (53 values)
cfg.curve.P_FA     = 10.^(-4:0.125:-2);          % actual global P_FA at which the schemes are compared
cfg.curve.n_bisect = 40;                         % bisections of the design level

% --- local P_FA of 1e-5 (step 8, Section 4.4) ---
cfg.low.run_list = [3 5 8 15];                   % records 1123, 1132, 1239 and 1446
cfg.low.p        = 1e-5;                         % actual local P_FA set by the threshold of each node
cfg.low.n_run    = 8;                            % independent runs
cfg.low.n_mc     = 4e4;                          % window samples per run
cfg.low.shift    = 2.5;                          % importance sampling: shift of the latent input of the test cell
cfg.low.seed     = 11;                           % random seed of step 8

% --- temporal analysis (step 5) ---
cfg.time.lags = [-5000 -2000 -1000 -500 -200 -100 -50 -20 -10 -5 -2 -1 0 ...
                 1 2 5 10 20 50 100 200 500 1000 2000 5000];   % lag of node j relative to node i (pulses = ms)
cfg.time.n_block = 5000;            % bootstrap block (pulses)
cfg.time.n_boot  = 300;             % bootstrap resamples
cfg.time.n_rate  = 500;             % block length of the false alarm rate series (pulses, 0.5 s)
cfg.time.seed    = 3;               % random seed of step 5

% --- effect of the texture correlation length (step 6, Figure 5; no NetRAD data) ---
cfg.sim.L          = [1 2 4 8 16 Inf];                    % texture correlation length L (cells)
cfg.sim.p          = [1e-2 3e-3 1e-3 3e-4 1e-4 3e-5 1e-5];   % local false alarm probabilities
cfg.sim.nu         = 0.3;                                 % shape parameter of the K (gamma) texture
cfg.sim.CNR        = 10;                                  % clutter-to-noise ratio (linear, i.e. 10 dB)
cfg.sim.c12        = 0.9;                                 % coupling between the two nodes
cfg.sim.n_mc       = 1e5;                                 % windows per run
cfg.sim.seeds      = [101 102 103 104];                   % one independent run per seed
cfg.sim.shift      = [0 2 3 4];                           % importance-sampling shifts of the latent input
cfg.sim.shift_prob = [0.2 0.3 0.3 0.2];                   % and their probabilities
end
