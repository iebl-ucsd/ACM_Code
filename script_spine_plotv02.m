clear; clc;
addpath(pwd)

%% Organize Spinal Data: 56 & 84
data_file = '/Users/rvatsyayan/Documents/Beam Steering/Paper/Figures/Figures v02/Figure 3/Spinal Latency/MAT Data/84_spinal.mat';
load(data_file)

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

%% Publication Figure: Ascending
t = (0:size(ascending_filtered,2)-1)/fs;
artifact_start = 0.1;
artifact_end   = t(end) - 0.5;

red_deep   = [192  62  61] / 255;
figure('Color','w','Units','centimeters','Position',[2 2 16 8]);

offset = 5000;          % adjust for your signal amplitude
hold on

% Determine patch limits
ylow  = -1*offset;
yhigh = offset*5 + 1*offset;

% subplot(2,1,1)

for k = 1:6
    y1 = spinal_ascending(k,:) + offset*(k-1);
    plot(t,y1, 'Color', red_deep, 'LineWidth',1.5)
end

yticks(offset*(0:5))
yticklabels({'Pair 1','Pair 2','Pair 3','Pair 4','Pair 5','Pair 6'})

xlabel('Time (s)')
ylabel('Ascending')
% title('Ascending Bipolar Recordings')

set(gca,'FontSize',11,'TickDir','out','Box','off','LineWidth',1)
xlim([t(end)-1 t(end) - 0.99])
% xlim([t(end) - 0.5 t(end)])
axis off
%exportgraphics(gcf, 'Ascending eCAPs Figure a56.jpg', 'Resolution', 1200)
%close all

%% Publication Figure
t = (0:size(descending_filtered,2)-1)/fs;
artifact_start = 0.1;
artifact_end   = t(end) - 0.5;

blue_deep = [ 44  82 130]/255;
figure('Color','w','Units','centimeters','Position',[2 2 16 8]);

offset = 15000;          % adjust for your signal amplitude
hold on

% Determine patch limits
ylow  = -1*offset;
yhigh = offset*5 + 1*offset;

% Shade stimulation artifact
patch([artifact_start artifact_end artifact_end artifact_start],[ylow ylow yhigh yhigh], ...
    [0.85 0.85 0.85],'EdgeColor','none','FaceAlpha',0.9);

% subplot(2,1,1)

for k = 1:6
    y1 = spinal_descending(k,:) + offset*(k-1);
    plot(t,y1, 'Color', blue_deep, 'LineWidth',1.5)
end



yticks(offset*(0:5))
yticklabels({'Pair 1','Pair 2','Pair 3','Pair 4','Pair 5','Pair 6'})

xlabel('Time (s)')
ylabel('Dscending')
% title('Ascending Bipolar Recordings')

set(gca,'FontSize',11,'TickDir','out','Box','off','LineWidth',1)
xlim([0 t(end) - 0.4])
% xlim([t(end) - 0.5 t(end)])
axis off
exportgraphics(gcf, 'Descending eCAPs Figure.jpg', 'Resolution', 1200)
close all