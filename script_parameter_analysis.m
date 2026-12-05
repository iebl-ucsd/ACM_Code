clear; clc;
addpath(pwd)

%% Organize Spinal Data
data_folder = '/Users/rvatsyayan/Documents/Beam Steering/Paper/Figures/Figures v02/Figure 3/Spinal Latency/MAT Data d';
impedance = readtable("Impedance Spinal.csv");
parameters = readtable("d_parameters.csv");
plot_path = '/Users/rvatsyayan/Documents/Beam Steering/Paper/Figures/Figures v02/Figure 3/Spinal Latency/Detection Plots d';
mkdir(plot_path)

mat_files = dir(fullfile(data_folder, '*.mat'));

%% File by File
P1_ascending = nan(6, numel(mat_files));
P1_descending = nan(6, numel(mat_files));
N1_ascending = nan(6, numel(mat_files));
N1_descending = nan(6, numel(mat_files));
active_channels = zeros(size(parameters, 1), 1);

for ind2 = 1:numel(mat_files)
    fprintf("Current: %d\n", ind2)
    load(fullfile(data_folder, mat_files(ind2).name))
    active_channels(ind1) = 1;
    %% Channel Pairs: Descending
    % Larger y is closer to stimulation site
    % B-016 and B-017, Y = 1750, 1 and 2
    % B-018 and B-019, Y = 1500, 3 and 4
    % B-020 and B-021, Y = 1250, 5 and 6
    % B-022 and B-023, Y = 1000, 7 and 8
    % B-024 and B-025, Y = 750, 9 and 10
    % B-026 and B-027, Y = 500, 11 and 12
    % 0, 9 and 10
    % B-026 and B-025, Y = 1250, 11 and 12
    distance_from_stim_descending = [1000, 1250, 1500, 1750, 2000, 2250];
    channel1 = [1, 3, 5, 7, 9, 11];
    channel2 = [2, 4, 6, 8, 10, 12];

    spinal_descending = zeros(6, size(spinal_descending_data, 2));
    
    for ind3 = 1:6
        spinal_descending(ind3, :) = spinal_descending_data(channel1(ind3), :) - spinal_descending_data(channel2(ind3), :);
    end
    
    %% Channel Pairs: Ascending
    % Larger y is further from stimulation site
    % B-002 and B-003, Y = 1500, 2 and 3
    % B-004 and B-005, Y = 1250, 4 and 5
    % B-006 and B-007, Y = 1000, 6 and 7
    % B-010 and B-011, Y = 500, 9 and 10
    % B-012 and B-013, Y = 250, 11 and 12
    % B-014 and B-015, Y = 0, 13 and 14
    channel1 = [2, 4, 6, 9, 11, 13];
    channel2 = [3, 5, 7, 10, 12, 14];
    distance_from_stim_ascending = [3000, 2700, 2500, 2000, 1750, 1500];

    spinal_ascending = zeros(6, size(spinal_ascending_data, 2));
    
    for ind3 = 1:6
        spinal_ascending(ind3, :) = spinal_ascending_data(channel1(ind3), :) - spinal_ascending_data(channel2(ind3), :);
    end

    %% Filter Settings
    lp_cutoff_hz = 8;
    hp_cutoff_hz = 190;
    
    [b,a] = butter(2, [lp_cutoff_hz/(fs/2) hp_cutoff_hz/(fs/2)], 'bandpass');
    
    ascending_filtered = filtfilt(b, a, spinal_ascending')';
    descending_filtered = filtfilt(b, a, spinal_descending')';
    t = time;

    %% Parameterization
    start_index = size(ascending_filtered, 2) - fs;
    end_index = size(ascending_filtered, 2) - 0.9 * fs;
    ascending_snippet = ascending_filtered(:, start_index:end_index);
    descending_snippet = descending_filtered(:, start_index:end_index);

    %% Maxima / Minima (N1-P1-N2 or flipped), Ascending
    t_snippet = time(start_index:end_index);
    N1_all = nan(size(ascending_filtered, 1), 1);
    P1_all = nan(size(ascending_filtered, 1), 1);
    % Plot
    for ch = 1:size(ascending_snippet,1)    
        x = ascending_snippet(ch,:);    
        % Remove DC
        baseline = ascending_filtered(ch, 1:0.05 * fs);
      
        x = x - median(x);    
        % Robust threshold
        noise = mad(baseline,1);
        minProm = max(4*noise,20);      % adjust if needed

        % Detect positive peaks
        [pks,pos_pk] = findpeaks(x, 'MinPeakProminence',minProm, 'MinPeakDistance',round(0.001*fs));
    
        % Detect negative peaks
        [trs,pos_tr] = findpeaks(-x, 'MinPeakProminence',minProm, 'MinPeakDistance',round(0.001*fs));
        trs = -trs;

        % Earliest peak/trough
        locs  = [pos_pk pos_tr];
        vals  = [pks trs];
        signs = [ones(size(pos_pk)) -ones(size(pos_tr))];
    
        [locs,idx] = sort(locs);
        vals = vals(idx);
        signs = signs(idx);
    
        if isempty(locs)
            continue
        end
    
        % First significant extremum
        firstSign = signs(1);
    
        % Flip if first deflection is positive
        if firstSign > 0
            x = -x;
    
            % Recompute extrema after flipping
            [pks,pos_pk] = findpeaks(x, 'MinPeakProminence',minProm, 'MinPeakDistance',round(0.0005*fs));
    
            [trs,pos_tr] = findpeaks(-x, 'MinPeakProminence',minProm, 'MinPeakDistance',round(0.0005*fs));
            trs = -trs;
        end

        if numel(pos_tr) > 0
            N1_idx = pos_tr(1);
            N1_amp = trs(1);
            N1_all(ch) = N1_idx;
        end
        if numel(pos_pk) > 0
            P1_idx = pos_pk(1);
            P1_amp = pks(1);
            P1_all(ch) = P1_idx;
        end
    end
    close all

    P1_ascending(:, ind2) = P1_all;
    N1_ascending(:, ind2) = N1_all;

    %% Descending Analysis
    N1_all = nan(size(ascending_filtered, 1), 1);
    P1_all = nan(size(ascending_filtered, 1), 1);
    % Plot
    for ch = 1:size(descending_snippet,1)    
        x = descending_snippet(ch,:);    
        % Remove DC
        baseline = descending_filtered(ch, 1:0.05 * fs);
      
        x = x - median(x);    
        % Robust threshold
        noise = mad(baseline,1);
        minProm = max(4*noise,20);      % adjust if needed

        % Detect positive peaks
        [pks,pos_pk] = findpeaks(x, 'MinPeakProminence',minProm, 'MinPeakDistance',round(0.001*fs));
    
        % Detect negative peaks
        [trs,pos_tr] = findpeaks(-x, 'MinPeakProminence',minProm, 'MinPeakDistance',round(0.001*fs));
        trs = -trs;

        % Earliest peak/trough
        locs  = [pos_pk pos_tr];
        vals  = [pks trs];
        signs = [ones(size(pos_pk)) -ones(size(pos_tr))];
    
        [locs,idx] = sort(locs);
        vals = vals(idx);
        signs = signs(idx);
    
        if isempty(locs)
            continue
        end
    
        % First significant extremum
        firstSign = signs(1);
    
        % Flip if first deflection is positive
        if firstSign > 0
            x = -x;
    
            % Recompute extrema after flipping
            [pks,pos_pk] = findpeaks(x, 'MinPeakProminence',minProm, 'MinPeakDistance',round(0.0005*fs));
    
            [trs,pos_tr] = findpeaks(-x, 'MinPeakProminence',minProm, 'MinPeakDistance',round(0.0005*fs));
            trs = -trs;
        end

        if numel(pos_tr) > 0
            N1_idx = pos_tr(1);
            N1_amp = trs(1);
            N1_all(ch) = N1_idx;
        end
        if numel(pos_pk) > 0
            P1_idx = pos_pk(1);
            P1_amp = pks(1);
            P1_all(ch) = P1_idx;
        end
    end
    P1_descending(:, ind2) = P1_all;
    N1_descending(:, ind2) = N1_all;
end
working_parameters = parameters(logical(active_channels), :);

%% Ascending Plots: ACM
mask = ~(working_parameters.Var3 == working_parameters.Var4);

ACM_N1_asc = (N1_ascending(:, mask))./fs;
ACM_P1_asc = P1_ascending(:, mask)./fs;
ACM_N1_desc = N1_descending(:, mask)./fs;
ACM_P1_desc = P1_descending(:, mask)./fs;

control_N1_asc = N1_ascending(:, ~mask)./fs;
control_P1_asc = P1_ascending(:, ~mask)./fs;
control_N1_desc = N1_descending(:, ~mask)./fs;
control_P1_desc = P1_descending(:, ~mask)./fs;

%% Plotting Sequence
figure('Color','w','Units','centimeters', 'Position',[2 2 18 14]);
tiledlayout(2,2,'TileSpacing','compact');

nexttile
plot_latency(ACM_N1_asc, distance_from_stim_ascending,'ACM Ascending: N1');

nexttile
plot_latency(ACM_P1_asc, distance_from_stim_ascending,'ACM Ascending: P1');

nexttile
plot_latency(ACM_N1_desc, distance_from_stim_descending,'ACM Descending: N1');

nexttile
plot_latency(ACM_P1_desc, distance_from_stim_descending,'ACM Descending: P1');

sgtitle('Ascending - Descending Latency (ms)');
exportgraphics(gcf, 'Ascending Descending Latency ACM.jpg', 'Resolution',1200)
close all

%% Paired Ascending vs Descending (N1)
distances = [1750, 2000];
paired_ascending_ACM(1, :) = ACM_N1_asc(5,:);
paired_ascending_ACM(2, :) = ACM_N1_asc(4,:);

paired_descending_ACM(1,:) = ACM_N1_desc(4,:);
paired_descending_ACM(2,:) = ACM_N1_desc(5,:);

paired_ascending_control(1, :) = control_N1_asc(5,:);
paired_ascending_control(2, :) = control_N1_asc(4,:);

paired_descending_control(1,:) = control_N1_desc(4,:);
paired_descending_control(2,:) = control_N1_desc(5,:);

%% Plot all
figure('Color','w','Units','centimeters','Position',[2 2 28 10]);
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');

stats = {};
for ch = 1:2
    nexttile
    stats = [stats;paired_channel_plot(paired_ascending_ACM(ch,:), paired_descending_ACM(ch,:), sprintf('ACM\n%d mm',distances(ch)))];
end

for ch = 1:2
    nexttile
    stats = [stats; paired_channel_plot(paired_ascending_control(ch,:), paired_descending_control(ch,:), sprintf('Control\n%d mm',distances(ch)))];
end
sgtitle('N1 Latency: Ascending vs Descending');
exportgraphics(gcf, fullfile(plot_path, 'Paired Latency All.jpg'), 'Resolution', 1200)
close all

%% High Amp
acm_params = working_parameters(mask, :);
mask_high = (acm_params.Var1 > 100 & acm_params.Var2 > 100);
high_params = acm_params(mask_high, :);

desc_high = paired_descending_ACM(:, mask_high);
asc_high = paired_ascending_ACM(:, mask_high);

figure('Color','w','Units','centimeters','Position',[2 2 28 10]);
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');

stats = {};
for ch = 1:2
    nexttile
    stats = [stats;paired_channel_plot(asc_high(ch,:), desc_high(ch,:), sprintf('ACM\n%d mm',distances(ch)))];
end

for ch = 1:2
    nexttile
    stats = [stats; paired_channel_plot(asc_high(ch,:), desc_high(ch,:), sprintf('Control\n%d mm',distances(ch)))];
end
sgtitle('N1 Latency: Ascending vs Descending');
exportgraphics(gcf, fullfile(plot_path, 'Paired Latency High.jpg'), 'Resolution', 1200)
close all


%% Consider Reasonable Latencies only
reasonable_delay = 0.015;
flag = zeros(size(paired_descending_ACM, 2), 1);
for ind1 = 1:size(paired_ascending_ACM, 2)
    if ~isnan(paired_descending_ACM(1, ind1)) && ~isnan(paired_descending_ACM(2, ind1)) ...
        && ~isnan(paired_ascending_ACM(1, ind1)) && ~isnan(paired_ascending_ACM(2, ind1))
        if paired_descending_ACM(1, ind1) < reasonable_delay && paired_descending_ACM(2, ind1) < reasonable_delay ...
            && paired_ascending_ACM(1, ind1) < reasonable_delay && paired_ascending_ACM(2, ind1) <reasonable_delay
            flag(ind1) = 1;
        end
    end
end

%% Consider Reasonable Latencies: Control
flag_control = zeros(size(paired_descending_control, 2), 1);
for ind1 = 1:size(paired_ascending_control, 2)
    if ~isnan(paired_descending_control(1, ind1)) && ~isnan(paired_descending_control(2, ind1)) ...
        && ~isnan(paired_ascending_control(1, ind1)) && ~isnan(paired_ascending_control(2, ind1))
        if paired_descending_control(1, ind1) < reasonable_delay && paired_descending_control(2, ind1) < reasonable_delay ...
            && paired_ascending_control(1, ind1) < reasonable_delay && paired_ascending_control(2, ind1) < reasonable_delay
            flag_control(ind1) = 1;
        end
    end
end

%% Reasonable Only
flag = logical(flag);
flag_control = logical(flag_control);

acm_params = working_parameters(flag, :);
desc_reas = paired_descending_ACM(:, flag);
asc_reas = paired_ascending_ACM(:, flag);

figure('Color','w', 'Units','centimeters', 'Position',[2 2 32 24]);
tiledlayout(2,3, 'TileSpacing','compact', 'Padding','compact');
stats = {};

% ACM
for ch = 1:2
    nexttile
    stats = [stats; paired_channel_plot(asc_reas(ch,:), desc_reas(ch,:), sprintf('ACM\n%d \\mum',distances(ch)))];
end

nexttile
paired_delta_plot(asc_reas,desc_reas,'ACM');
desc_reas_con = paired_descending_control(:, flag_control);
asc_reas_con = paired_ascending_control(:, flag_control);

% Controls
for ch = 1:2
    nexttile
    stats = [stats; paired_channel_plot(asc_reas_con(ch,:), desc_reas_con(ch,:),...
                sprintf('Control\n%d \\mum',distances(ch)))];
end

nexttile
paired_delta_plot(asc_reas_con,desc_reas_con,'Control');
sgtitle('N1 eCAP Latency','FontWeight','bold')

exportgraphics(gcf, fullfile(plot_path, 'Paired Latency Reasonable.jpg'), 'Resolution',1200);
%% Critera 2: Latency Same Trend on Both Contacts

flag_criteria2 = zeros(size(paired_descending_ACM, 2), 1);
for ind1 = 1:size(paired_ascending_ACM, 2)
    if ~isnan(paired_descending_ACM(1, ind1)) && ~isnan(paired_descending_ACM(2, ind1)) ...
        && ~isnan(paired_ascending_ACM(1, ind1)) && ~isnan(paired_ascending_ACM(2, ind1))
        if paired_descending_ACM(1, ind1) < reasonable_delay && paired_descending_ACM(2, ind1) < reasonable_delay ...
            && paired_ascending_ACM(1, ind1) < reasonable_delay && paired_ascending_ACM(2, ind1) <reasonable_delay
            if paired_descending_ACM(1, ind1) < paired_descending_ACM(2, ind1) && ...
                paired_ascending_ACM(1, ind1) < paired_ascending_ACM(2, ind1)
                flag_criteria2(ind1) = 1;
            end
        end
    end
end

%% Reasonable Only v02
flag = logical(flag_criteria2);

acm_params = working_parameters(flag, :);
desc_reas = paired_descending_ACM(:, flag);
asc_reas = paired_ascending_ACM(:, flag);

figure('Color','w', 'Units','centimeters', 'Position',[2 2 32 10]);
tiledlayout(1,3, 'TileSpacing','compact', 'Padding','compact');
stats = {};

% ACM
for ch = 1:2
    nexttile
    stats = [stats; paired_channel_plot(asc_reas(ch,:), desc_reas(ch,:), sprintf('ACM\n%d \\mum',distances(ch)))];
end

nexttile
paired_delta_plot(asc_reas,desc_reas,'ACM');

sgtitle('N1 eCAP Latency','FontWeight','bold')

exportgraphics(gcf, fullfile(plot_path, 'Paired Latency Reasonable v02.jpg'), 'Resolution',1200);
close all
save('a_metrics.mat', 'working_parameters', 'paired_ascending_control', 'paired_descending_control', 'asc_reas', 'desc_reas','acm_params');


%% Helper Functions
function plot_latency(data,distance,titleStr)

hold on
red=[192 62 61]/255;

for ch=1:6
    y=data(ch,:);
    y=y(~isnan(y));
    x=distance(ch)+20*randn(size(y));

    scatter(x,y,35,'filled','MarkerFaceColor',red,'MarkerFaceAlpha',0.6,'MarkerEdgeColor','w');
    errorbar(distance(ch),mean(y),std(y)/sqrt(numel(y)),'k','LineWidth',2,'CapSize',8);
end

set(gca,'FontSize',11,'TickDir','out','Box','off','LineWidth',1.2);
set(gca, 'YScale', 'log')
xlabel('Distance from stimulation (mm)')
ylabel('Latency (ms)')
title(titleStr)
end

function out = paired_channel_plot(asc,desc,titleStr)

red = [192 62 61]/255;
blue = [54 110 184]/255;

asc = asc(:);
desc = desc(:);

keep = ~(isnan(asc) | isnan(desc));

asc = asc(keep);
desc = desc(keep);

hold on

%% paired lines
for i = 1:length(asc)
    plot([1 2],[asc(i) desc(i)],...
        '-','Color',[0.8 0.8 0.8],...
        'LineWidth',0.8);
end

%% dots
scatter(ones(size(asc)),...
        asc,...
        45,...
        'filled',...
        'MarkerFaceColor',red,...
        'MarkerEdgeColor','w');

scatter(2*ones(size(desc)),...
        desc,...
        45,...
        'filled',...
        'MarkerFaceColor',blue,...
        'MarkerEdgeColor','w');

%% mean ± SEM

m1 = mean(asc);
m2 = mean(desc);

sem1 = std(asc)/sqrt(length(asc));
sem2 = std(desc)/sqrt(length(desc));

errorbar(1,m1,sem1,...
    'k','LineWidth',2,...
    'CapSize',8);

errorbar(2,m2,sem2,...
    'k','LineWidth',2,...
    'CapSize',8);

% paired t-test
[~,p,ci,stats] = ttest(asc,desc);

% Cohen's dz
d = mean(asc-desc)/std(asc-desc);

% p-value

yl = ylim;

if p<1e-3
    txt='p<0.001';
else
    txt=sprintf('p=%.3f',p);
end
text(1.5, yl(2)-0.05*range(yl), txt, 'HorizontalAlignment','center',...
     'FontWeight','bold', 'FontSize',9);

xticks([1 2])
xlim([0.75 2.25])
ylim([0.0 0.015])

xticklabels({'Asc','Desc'})

title(titleStr,...
    'FontWeight','bold',...
    'FontSize',10)

box off

set(gca,...
    'TickDir','out',...
    'LineWidth',1,...
    'FontSize',9)

ylabel('Latency (ms)')

out = {titleStr, m1, m2, m1-m2, ci(1), ci(2), p, d, length(asc)};
end

function paired_delta_plot(asc,desc,titleStr)

hold on

red  = [192 62 61]/255;
blue = [54 110 184]/255;

delta = desc - asc;

colors = {red, blue};

for k = 1:2

    y = delta(k,:);
    y = y(~isnan(y));

    m = mean(y);
    ci = 1.96*std(y)/sqrt(numel(y));

    errorbar(k,m,ci,...
        'o',...
        'Color',colors{k},...
        'MarkerFaceColor',colors{k},...
        'MarkerSize',8,...
        'LineWidth',2.5,...
        'CapSize',12);

    [~,p] = ttest(y);

    if p<1e-3
        ptxt='p<0.001';
    else
        ptxt=sprintf('p=%.3f',p);
    end

    text(k,m+1.3*ci,...
        ptxt,...
        'HorizontalAlignment','center',...
        'FontSize',10);

end

yline(0,'--','Color',[0.5 0.5 0.5],'LineWidth',1.5)

xticks([1 2])
xticklabels({'1750','2000'})
xlabel('Recording location (\mum)')
ylabel('\Delta latency (Desc-Asc) (ms)')
xlim([0.75 2.25])
title(titleStr)

box off
set(gca,...
    'LineWidth',1.5,...
    'TickDir','out',...
    'FontSize',11)

end