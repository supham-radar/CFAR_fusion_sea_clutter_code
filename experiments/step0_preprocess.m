function step0_preprocess(cfg, run_list)
%STEP0_PREPROCESS  Raw NetRAD files -> synchronised three-node records ALIGNED_<hhmm>.mat.
%   step0_preprocess(Config_Paper())        processes the 21 records
%   step0_preprocess(Config_Paper(), 12)    processes one record (index in cfg.records)
%   Run once. Needs the NetRAD data set (doi:10.5522/04/32676582.v1) and about 8 GB of memory; see README.md,
%   Section 3, for the files and folders.
%
%   Origin of the tables below: the range cells B1, B2, B3 come from NR_Range_Selection_June9.m and the WiFi
%   thresholds from NR_PreProcessDataForAmpl_June9.m, both distributed with the data set (M. Ritchie, UCL,
%   CC BY-NC 4.0). Two differences: (1) interfered pulses are flagged, not deleted, so that the pulse index
%   stays common to the three nodes; (2) the N3 cells of record 1254 are 381-441 instead of 381-451.
%   Output file: P_N1, P_N2, P_N3  intensity |x|^2/50 [pulses x cells], single
%                bad_N1, bad_N2    logical, interfered pulses
%                bins_N1..bins_N3  range bins;  info  description of the record
if nargin < 2, run_list = 1:numel(cfg.records); end
if ~exist(cfg.data_dir, 'dir'), mkdir(cfg.data_dir); end

% start time (hhmm_ss) used in the raw file names
stamp = {'1113_58','1118_34','1123_49','1128_12','1132_56','1139_49','1146_48', ...
         '1239_13','1243_26','1247_17','1251_05','1254_40','1258_56','1302_53', ...
         '1446_21','1450_16','1457_22','1501_53','1508_24','1512_14','1518_58'};
% first and last range bin of the sea region, one row per record
B3 = [530 630; 430 530; 430 530; 400 470; 370 440; 360 420; 330 380; ...
      531 631; 431 531; 391 471; 381 451; 381 441; 351 411; 331 361; ...   % 1254: the UCL table gives 381 451 (as 1251);
      541 641; 441 541; 401 481; 391 461; 381 441; 361 401; 321 361];      %       381 441 matches the 61 cells of N1, N2
B2 = [300 400; 200 300; 200 300; 170 240; 140 210; 130 190; 100 150; ...
      300 400; 200 300; 160 240; 150 220; 150 210; 120 180; 100 130; ...
      300 400; 200 300; 160 240; 150 220; 140 200; 120 160;  80 120];
B1 = [299 399; 199 299; 199 299; 169 239; 139 209; 129 189;  99 149; ...
      300 400; 200 300; 160 240; 150 220; 150 210; 120 180; 100 130; ...
      310 410; 210 310; 170 250; 160 230; 150 210; 130 170;  90 130];
% WiFi rule: a pulse is flagged when its mean power is within 'thr' dB of the strongest pulse;
% 'extra' is added to the threshold at N1
thr   = 23*ones(1,21); thr([2 6 7 9:21]) = [10 13 2 12 13 10 12 15 6 15 10 12 9 10 7 1];
extra = zeros(1,21); extra([7 10 12 13 15 18 19 20 21]) = [10 10 6 3 5 11 5 8 5];
angle_deg = repmat([60 75 85 90 95 105 120], 1, 3);
polN3 = [repmat({'HH'},1,7), repmat({'VH'},1,7), repmat({'VV'},1,7)];

mf_file  = @(ds, n) fullfile(cfg.raw_dir, sprintf('N%d', n), sprintf('e11_06_09_%s_P1_1_130000_S0_1_2047_node%d_MF_refsig.mat', stamp{ds}, n));
rti_file = @(ds) fullfile(cfg.raw_rti_dir, sprintf('RTI_Node3_%s.mat', stamp{ds}(1:4)));
missing = {};                                         % report every missing file before the long run
for ds = run_list
    for file = {mf_file(ds, 1), mf_file(ds, 2), rti_file(ds)}
        if ~exist(file{1}, 'file'), missing{end+1} = file{1}; end %#ok<AGROW>
    end
end
if ~isempty(missing), error('Files of the NetRAD data set not found:\n%s', sprintf('  %s\n', missing{:})); end

for ds = run_list
    name = stamp{ds}(1:4); bins = {B1(ds,1):B1(ds,2), B2(ds,1):B2(ds,2), B3(ds,1):B3(ds,2)};
    assert(numel(bins{1}) == numel(bins{2}) && numel(bins{1}) == numel(bins{3}), 'Different number of cells at the nodes');
    target = fullfile(cfg.data_dir, ['ALIGNED_' name '.mat']);
    if cfg.resume_existing_results && exist(target, 'file')      % skip a record that is already prepared
        S = load(target, 'bins_N1', 'bins_N2', 'bins_N3');
        if isfield(S, 'bins_N3') && isequal({S.bins_N1(:).', S.bins_N2(:).', S.bins_N3(:).'}, bins)
            fprintf('ALIGNED_%s.mat already exists: skipped\n', name); continue
        end
    end
    fprintf('\n=== Record %s, bistatic angle %d deg, N3 %s ===\n', name, angle_deg(ds), polN3{ds});
    P = cell(1,3);
    for n = 1:2                                       % N1, N2: matched-filter output
        file = mf_file(ds, n);
        is73 = true; try, h5info(file); catch, is73 = false; end
        if is73                                       % v7.3 files: read only the needed cells
            S = matfile(file); P{n} = single(abs(S.Data_matched(:, bins{n})).^2/50);
        else
            S = load(file, 'Data_matched'); P{n} = single(abs(S.Data_matched(:, bins{n})).^2/50); clear S
        end
    end
    S = load(rti_file(ds), 'Data_matched_N3', 'Range_Bins_N3');   % N3
    [found, col] = ismember(bins{3}, S.Range_Bins_N3(:).');
    if ~all(found), error('The RTI patch of N3 does not contain all the selected range bins.'); end
    P{3} = single(S.Data_matched_N3(:, col)); clear S
    np = cellfun(@(x) size(x,1), P); Nt = min(np);
    if any(np ~= Nt), fprintf('Different numbers of pulses (%s): the first %d are kept.\n', mat2str(np), Nt); end
    bad = false(Nt, 2);
    for n = 1:2
        level = mean(double(P{n}(1:Nt,:)), 2); limit = thr(ds) + (n == 1)*extra(ds);
        bad(:,n) = 10*log10(level/max(level)) > -limit;
        fprintf('N%d: %.2f%% of the pulses flagged (threshold %d dB)\n', n, 100*mean(bad(:,n)), limit);
    end
    out = struct('P_N1', P{1}(1:Nt,:), 'P_N2', P{2}(1:Nt,:), 'P_N3', P{3}(1:Nt,:), 'bad_N1', bad(:,1), 'bad_N2', bad(:,2), ...
                 'bins_N1', bins{1}, 'bins_N2', bins{2}, 'bins_N3', bins{3});
    out.info = struct('record', name, 'bistatic_angle_deg', angle_deg(ds), 'pol_N3', polN3{ds}, 'pulses', Nt);
    part = fullfile(cfg.data_dir, 'incomplete.mat');  % renamed when complete: an interruption leaves no damaged file
    save(part, '-struct', 'out', '-v7.3'); movefile(part, target, 'f');
    fprintf('Saved ALIGNED_%s.mat, %d valid pulses\n', name, sum(~any(bad, 2)));
end
end
