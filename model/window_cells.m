function idx = window_cells(cfg)
%WINDOW_CELLS  Positions, inside the window of 2W+1 cells, of the M reference cells and the test cell.
idx = [1:cfg.M/2, cfg.W+1, cfg.W+cfg.G+2:cfg.Dw];
end
