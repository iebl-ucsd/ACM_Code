%% Selectivity Index Plots: Low Frequency
% A: Best condition per muscle
% For each monitored muscle, select the single condition that maximises SI
% from the A2 landscape table, then display the SI vector for that condition.
%
%
% The current recording set contains 14 muscles:
% LTA LBF LVL LS LGM LEO LG RTA RBF RVL RS RGM REO RG

clear; close all; clc;

%% Load
condition_label = ["a2", "b", "b2", "c", "c2"];

for ind1 = 1:numel(condition_label)
    a1 = load(sprintf("%s_emg_data.mat", condition_label(ind1)));

    if ind1 == 1
        amp_all = a1.emg_vals;
        parameter_matrix = a1.parameters;
    else
        amp_all = [amp_all; a1.emg_vals];
        parameter_matrix = [parameter_matrix; a1.parameters];
    end
end

%% Muscle definitions
muscle_names = {'LTA','LBF','LVL','LS','LGM','LEO','RG','RTA','LG','RBF','RVL','RS','RGM','REO'};
num_muscles = numel(muscle_names);

% Desired display order
indices = [1 2 3 4 5 9 8 10 11 12 13 7];
labels = {'LTA','LBF','LVL','LS','LGM','LG','RTA','RBF','RVL','RS','RGM','RG'};

%% Colours
base_colors = [
    230, 159,   0;    % Biceps
    200,   0, 100;    % External Oblique
    217,  83,  25;    % Gastro
      0, 114, 189;    % Gluteus Maximus
     51,  51, 153;    % Semitendinosus
    119, 172,  14;    % Tibialis
     77, 190, 238     % Vastus
] ./ 255;

%% Limit to 5 Hz
freq_mask = abs(parameter_matrix.Frequency - 0.2) < 0.05;
amp_5Hz = amp_all(freq_mask, :, :);
parameters_5Hz = parameter_matrix(freq_mask, :);

%% Calculate Response Matrices
num_conditions = size(amp_5Hz, 1);
all_si = nan(num_conditions,num_muscles);

for c = 1:num_conditions
    response_sum = zeros(1,num_muscles);
    for m = 1:num_muscles
        amp = squeeze(amp_5Hz(c, m, :));
        amp = amp(amp >= 25);
        if numel(amp) == 8
            mean_response = mean(amp);
        else
            mean_response = 0;
        end
        all_resp(c, m) = mean_response;
    end
end

%% Re-order channels
final_resp = zeros(num_conditions, numel(indices));

for ind1 = 1:numel(indices)
    final_resp(:, ind1) = all_resp(:, indices(ind1));
end

%% Z-Score Responses
zscore_resp = zscore(final_resp);
high_mask = max(zscore_resp, [], 2) > 2;

high_resp_channels = zscore_resp(high_mask, :);

%% All frequency-offset conditions: raw mean amplitude heatmap
figure('Units','inches','Position',[1 1 14 5],'Color','w');
imagesc(high_resp_channels');
yticks(1:numel(indices));
yticklabels(labels);
xticks([]);
axis tight;

n = 256;
cmap = [ones(n,1),linspace(1,0,n)',linspace(1,0,n)'];
colormap(cmap);

% clim([0 max(offset_mean_amp(:))]);
clim([0 5]);

% xlabel('Frequency-offset condition');
% ylabel('Muscle');
% title('Mean evoked EMG amplitude across frequency-offset conditions');

cb = colorbar;
% cb.Label.String = 'Z-scoredResponse';

set(gca,'FontSize',14,'FontWeight','bold','LineWidth',1.5);
exportgraphics(gcf,'Figure LFS Responses.jpg','Resolution',1200);