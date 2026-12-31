function draw_figures(cfg, source)
%DRAW_FIGURES  Figures 1-8 of the paper as PDF and PNG.
%   source = 'paper' : stored results of the paper, figures in figures/
%   source = 'rerun' : recomputed results, figures in results/rerun/figures/
if strcmp(source, 'paper'), folder = fullfile(cfg.root_dir, 'figures');
else, folder = fullfile(cfg.results_dir, 'figures'); end
fprintf('Figures (results/%s), written to %s\n', source, folder);
figure1_system(folder);
figure2_dependence_model(folder);
figure3_netrad_geometry(folder);
figure4_processing_chain(folder);
figure5_correlation_length(load_result(cfg, 'figure5_curves.mat', source), folder);
figure6_node_level(load_result(cfg, 'node_prediction_CA.mat', source), folder);
figure7_pfa_control(load_result(cfg, 'fusion_design.mat', source), folder);
figure8_detection(load_result(cfg, 'detection_curves.mat', source), folder);
end
