%% Plot EMG Responses: one muscle highly active, with offset
% c5 from July 11
clear; close all; addpath(pwd);

% Stim Parameters:  
% C1: 150uA, 968Hz, 300us
% C2: 150uA, 1kHz, 300us
load("5.mat")

%% Plot Muscles
% Muscle Info
%{
1: Left Tibialis
2: Left Bicep
3: Left Vastus
4: Left Semi
5: Left Glutes
6: Left External Oblique
7: Right Gastro
8: Right Tibialis
9: Left Gastro
10: Right Bicep
11: Right Vastus
12: Right Semitendinosus
13: Right Glutes
14: Right External Oblique
%}

% Number of variables (edges)
indices = [1, 2, 3, 4, 5, 6, 9, 8, 10, 11, 12, 13, 14, 7];
% Labels for each axis
labels = {'LTA', 'LBF', 'LVL', 'LS', 'LGM', 'LEO', 'LG', 'RTA', 'RBF', 'RVL', 'RS', 'RGM', 'REO', 'RG'};
num_vars = 14;

stim_points = find(diff(dig(1,:)) == 1);
t_start = t_chunk(stim_points(1));

fs = sampling_rate;          % Sampling frequency
fc = [10 500];      % Passband

[b, a] = butter(4, fc/(fs/2), 'bandpass');
y = filtfilt(b, a, raw')';

%% Plot all responses
fig = figure('Units', 'inches', 'Position', [1 1 12 8],  'Color', 'w');
hold on;
offset_flag = 0;
for ind1 = 1:14
    plot_data = y(indices(ind1),:) - y(indices(ind1),stim_points(1));
    if indices(ind1) == 1
        offset = 0;
        offset_flag = 1;
        plot(t_chunk - t_start, plot_data + offset, 'LineWidth', 2, 'Color', 'k')
    else
        if offset_flag == 1
            offset = (ind1) * 50;
            plot(t_chunk - t_start, plot_data + offset, 'LineWidth', 2, 'Color', 'k')
        else
            offset = (ind1 - 1) * 50;
            plot(t_chunk - t_start, plot_data + offset, 'LineWidth', 2, 'Color', 'k')
        end
    end
    
end
xlim([0 0.25])
ylim([-100 750])
% axis off
ax = gca;
ax.XTick = [];
ax.YTick = [];

exportgraphics(gcf, "EMG Responses All.jpg", "Resolution", 1200)
close all

%% Plot EMG Responses: one muscle highly active, no offset
% c135 from July 11
clear; close all; addpath(pwd);

% Stim Parameters: 
% C1: 150uA, 1kHz, 300us
% C2: 150uA, 1kHz, 300us
load("135.mat")

%% Plot Muscles

% Number of variables (edges)
indices = [1, 2, 3, 4, 5, 6, 9, 8, 10, 11, 12, 13, 14, 7];
% Labels for each axis
labels = {'LTA', 'LBF', 'LVL', 'LS', 'LGM', 'LEO', 'LG', 'RTA', 'RBF', 'RVL', 'RS', 'RGM', 'REO', 'RG'};
num_vars = 14;

stim_points = find(diff(dig(1,:)) == 1);
t_start = t_chunk(stim_points(1));

fs = sampling_rate;          % Sampling frequency
fc = [10 500];      % Passband

[b, a] = butter(4, fc/(fs/2), 'bandpass');
y = filtfilt(b, a, raw')';

%% Plot all responses
fig = figure('Units', 'inches', 'Position', [1 1 12 8],  'Color', 'w');
hold on;
offset_flag = 0;
for ind1 = 1:14
    plot_data = y(indices(ind1),:) - y(indices(ind1),stim_points(1));
    if indices(ind1) == 1
        offset = 0;
        offset_flag = 1;
        plot(t_chunk - t_start, plot_data + offset, 'LineWidth', 2, 'Color', 'k')
    else
        if offset_flag == 1
            offset = (ind1) * 50;
            plot(t_chunk - t_start, plot_data + offset, 'LineWidth', 2, 'Color', 'k')
        else
            offset = (ind1 - 1) * 50;
            plot(t_chunk - t_start, plot_data + offset, 'LineWidth', 2, 'Color', 'k')
        end
    end
    
end
xlim([0 0.25])
ylim([-100 750])
% axis off
ax = gca;

ax.XTick = [];
ax.YTick = [];

exportgraphics(gcf, "EMG Responses No Offset All.jpg", "Resolution", 1200)
close all

