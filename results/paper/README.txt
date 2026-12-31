Results reported in the paper.

speckle_correlation, node_prediction_CA, node_prediction_OS, model_comparison, temporal_analysis, figure5_curves and
fusion_design were written by one run of Run_Paper('full') in MATLAB on 22-23 December 2026, with the 21 NetRAD records
and the parameters of Config_Paper.m.
The contents of fusion_tables were computed in MATLAB on 30 December 2026: the random stream of step 4 was replayed from its stored states,
and the measured P_FA and P_D of the five schemes agreed with fusion_design to within 1e-15. The current step 4 writes
both files.
PDbound and PDbound0 of fusion_design (NP upper bound) and detection_curves were computed on 31 December 2026 from
fusion_tables with the functions of this package (np_upper_bound, step 7), in GNU Octave. They involve no random numbers.
low_level_check was computed on 31 December 2026 with step 8 in GNU Octave. Its values depend on the random samples: a
run in MATLAB gives slightly different values, within a few standard errors (variable SE).
After the runs in MATLAB, a division by the smoothed range profile was removed from fit_node_model and step 1. It
cancels in the next line, so the results are unchanged up to rounding.
tables.txt is the text output for these files (Tables 3-7 and the numbers of Sections 3.2 and 4.2 to 4.4).

The meaning of the variables is given in the header of the script that writes each file.
