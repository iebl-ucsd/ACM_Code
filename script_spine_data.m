%% Organize Spinal Data
clear; clc;
addpath(pwd)

%% Spinal Parameters
impedance = readtable("Impedance Spinal.csv");

ascending = readtable("Ascending_Contacts.xlsx");
descending = readtable("Descending_Contacts.xlsx");
parameters = readtable("d_parameters.csv");

%% List Folders
data_folder = '/Users/rvatsyayan/Documents/Beam Steering/Paper/Figures/Figures v02/Figure 3/Spinal Latency/Data d';
save_folder = '/Users/rvatsyayan/Documents/Beam Steering/Paper/Figures/Figures v02/Figure 3/Spinal Latency/MAT Data d';
mkdir(save_folder)
folder_names = dir(data_folder);

% Keep only directories and remove "." and ".."
folder_names = folder_names([folder_names.isdir]);
folder_names = folder_names(~ismember({folder_names.name}, {'.', '..'}));

%% Read each folder and save data
fprintf("Currently Evaluating:\n")
for ind1 = 1:numel(folder_names)
    working_folder = fullfile(data_folder, folder_names(ind1).name);
    rhs_file = dir(fullfile(working_folder, '*.rhs'));
    rhs_read(fullfile(working_folder, rhs_file(1).name), pwd)

    ampNames = {amplifier_channels.native_channel_name};   % 1×128 cell array
    % Organize Data
    dig_data = board_dig_out_data(1,:)';
    stim_idx_ch1 = find(diff([0; dig_data]) == 1);
    
    dig_data = board_dig_out_data(2,:)';
    stim_idx_ch2 = find(diff([0; dig_data]) == 1);

    fs = frequency_parameters.amplifier_sample_rate;

    if numel(stim_idx_ch1) > 1 && numel(stim_idx_ch2) > 1
        start_point = min(stim_idx_ch1(1), stim_idx_ch2(1)) - 0.1 * fs;
        end_point = max(stim_idx_ch1(end), stim_idx_ch2(end)) + 1 * fs;
        fprintf("File %d\n", ind1)
    else
        fprintf("File %d Skipped\n", ind1)
        continue
    end

    %% Ascending Contacts
    intanNames = ascending.Intan;
    intanNames = string(intanNames);
    mask = ismember(string(ampNames), string(intanNames))';
     
    ascending_data = amplifier_data(mask, :);
    
    ascending_imp_mask = ismember(string(impedance.ChannelName), string(intanNames))';
    working_ascending_impedance = impedance(ascending_imp_mask, :);
    
    % Capture Ascending Data
    working_ascending_data = ascending_data(working_ascending_impedance.ImpedanceMagnitudeAt1000Hz_ohms_ < 5e4, :);
    working_ascending_mapping = ascending(working_ascending_impedance.ImpedanceMagnitudeAt1000Hz_ohms_ < 5e4, :);

    %% Descending Contacts
    intanNames = descending.Intan;
    intanNames = string(intanNames);
    mask = ismember(string(ampNames), string(intanNames))';
     
    descending_data = amplifier_data(mask, :);
    
    descending_imp_mask = ismember(string(impedance.ChannelName), string(intanNames));
    working_descending_impedance = impedance(descending_imp_mask, :);
    
    % Capture Ascending Data
    working_descending_data = descending_data(working_descending_impedance.ImpedanceMagnitudeAt1000Hz_ohms_ < 5e4, :);
    working_descending_mapping = descending(working_descending_impedance.ImpedanceMagnitudeAt1000Hz_ohms_ < 5e4, :);

    spinal_ascending_data = working_ascending_data(:, start_point:end_point);
    spinal_descending_data = working_descending_data(:, start_point:end_point);
    time = t(1, start_point:end_point);
    dig_data = board_dig_out_data(:, start_point:end_point);
    current_parameters = parameters(ind1, :);

    save(fullfile(save_folder, append(num2str(ind1), '_spinal.mat')), "spinal_ascending_data", ...
        "working_ascending_mapping", "spinal_descending_data", "working_descending_mapping", "time", ...
        "dig_data", "fs", "ind1", "current_parameters");
    clearvars -except data_folder folder_names save_folder ind1 ascending descending impedance parameters
end
fprintf("Done!")