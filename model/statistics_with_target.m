function [T0, T1] = statistics_with_target(P, ii, h, snr, cfg)
%STATISTICS_WITH_TARGET  CA-CFAR statistics on pulses ii: T0 = clutter only; T1 = Swerling I target added to the test cell,
% with mean power snr(n) x smoothed mean power of the background at that range
T0 = cell(1,3); T1 = cell(1,3); W = cfg.W; G = cfg.G;
for n = 1:3
    X = P{n}(ii,:); nt = size(X, 1); centre = round(size(X,2)/2);
    profile = range_profile(X); profile = profile * mean(mean(X, 1) ./ profile);
    T0{n} = cfar_statistic(X, 'CA', cfg, h); T1{n} = zeros(size(T0{n}));
    for c = 1:2*h+1
        b = centre + c - h - 1; ref = [b-W:b-G-1, b+G+1:b+W];
        target = (randn(nt,1) + 1i*randn(nt,1)) / sqrt(2);
        clutter = sqrt(X(:,b)) .* exp(2i*pi*rand(nt,1));       % measured amplitude, uniform phase
        T1{n}(:,c) = abs(clutter + sqrt(snr(n)*profile(b)) * target).^2 ./ mean(X(:,ref), 2);
    end
end
end
