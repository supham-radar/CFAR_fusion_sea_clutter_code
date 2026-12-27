function [T, offsets] = cfar_statistic(Pg, detector, cfg, h)
%CFAR_STATISTIC  Ratio of the test cell to the background estimate for every pulse and test cell.
%   Pg : intensity [pulses x cells];  h : test cells kept on each side of the centre (default: all possible)
%   T  : statistic [pulses x (2h+1)];  offsets : -h:h, position relative to the centre cell
Nb = size(Pg, 2); centre = round(Nb/2); W = cfg.W; G = cfg.G;
if nargin < 4, h = floor((Nb-1)/2) - W; end
offsets = -h:h; T = zeros(size(Pg,1), numel(offsets));
for k = 1:numel(offsets)
    b = centre + offsets(k); ref = [b-W:b-G-1, b+G+1:b+W];
    if strcmp(detector, 'OS')
        X = sort(Pg(:,ref), 2); T(:,k) = Pg(:,b) ./ X(:,cfg.q);
    else
        T(:,k) = Pg(:,b) ./ mean(Pg(:,ref), 2);
    end
end
end
