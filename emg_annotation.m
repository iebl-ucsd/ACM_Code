% Code Description: Chunks RHD Data Segments Based on DIG IN Data

% Author: Ritwik Vatsyayan
% Generated: February 25th, 2025

% Step 1: Mark each muscle as activated or not activated, looking at 25 ms
% chunks at the end of each stimulation point

clear
close all
dataPath =  ['G:\Beam Steering\2024\July 11\EMG\Processed Data\Dig1 Only Chunks\Corrected'];
addpath(pwd)
basePath=pwd;

cd('EMG Analysis')
mkdir('Activation Files')
cd('Activation Files')
mkdir('Boolean')
mkdir('Mean')
mkdir('All Values')
cd('Boolean')
boolean_savepath = pwd;
cd ..
cd('Mean')
mean_savepath = pwd;
cd ..
cd('All Values')
all_paths = pwd;

cd(basePath)
cd('Parameters')
parameter_filepath = pwd;
param_files = dir('*.csv');
cd(dataPath)


% Finding all folders in current directory
allItems = dir(pwd);
isFolder = [allItems.isdir];
% Remove . and ..
folderNames = {allItems(isFolder).name};
folderNames = string(folderNames(~ismember(folderNames, {'.', '..'})));

seg_after = 0.002;
seg_end = 0.033;

for j=1:size(folderNames,2)
    fprintf('%d : ', j);
    folder = lower(char(folderNames(j)));
    parameter_file = append(folder,'_parameters.csv');
    cd(parameter_filepath)
    parameters= read_params(parameter_file);
    working_parameters = parameters(parameters.VarName7 == 1,:);

    cd(dataPath)
    cd(folderNames(j))
    mat_files = dir('*.mat');
    for i = 1:size(mat_files,  1)

        if mod(i, size(mat_files)/10) < 1
            fprintf('%d ', i);
        end

        load(append(num2str(working_parameters.VarName8(i)),'.mat'));
        transition_indices = find(diff(dig(1,:)) == 1) + 1;
        Fs = sampling_rate;

        window_emg = 0.01 *Fs;
        analysis_windows = transition_indices(1): round(0.033 * Fs) : round(transition_indices(1) + 7 * 0.033 * Fs);

        % Filter the data
        [b,a] = butter(2,[10 1000]./(Fs/2));
        emg_filt_data = filtfilt(b,a, raw')';

        for m =1:size(analysis_windows, 2)
            data_chunk = emg_filt_data(:,analysis_windows(m) + seg_after * Fs: analysis_windows(m) + seg_end * Fs);
            for k = 1:size(data_chunk, 2) - window_emg
                sliding_window = data_chunk(:,k:k+window_emg);
                max_amp(:,k) = max(sliding_window, [], 2) - min(sliding_window, [], 2);
            end
            max_emg(:,m) = max(max_amp, [], 2);
        end
        mean_emg = mean(max_emg, 2);
        if analysis_windows(1) - window_emg * 50 - 0.02*Fs > 1
            baseline_data = emg_filt_data(:,analysis_windows(1) - ...
            window_emg * 50 - 0.02*Fs: analysis_windows(1) -  0.02*Fs - 1);
        else
            baseline_data = emg_filt_data(:, 1:analysis_windows(1) -  0.02*Fs - 1 );
        end
        % Calculate the mean and std of the base line data
        mean_baseline = mean(baseline_data, 2);
        std_baseline = std(baseline_data, 0, 2);
        
        for k = 1:size(max_amp, 1)
            zscore(k,:) = (max_emg(k,:) - mean_baseline(k))/std_baseline(k);
        end
        activation = min(zscore, [], 2);
        % Classify activation as 10 std above baseline
        for k = 1:size(max_amp, 1)
            if activation(k) > 10
                activation_matrix(k,i) = 1;
                amp_matrix(k,i) = mean_emg(k);
            else
                activation_matrix(k,i) = 0;
                amp_matrix(k,i) = 0;
            end
        end
        emg_vals(i,:,:) = max_emg;
        stim_parameters(i,:) = parameters(i,:);
    end
    %activation_param = [parameters, array2table(activation_matrix)];
    %amp_matrix = [parameters, array2table(amp_matrix)];
    cd(boolean_savepath)
    writematrix(activation_matrix, append(folder,'_boolean.csv'));
    cd(mean_savepath)
    writematrix(amp_matrix, append(folder,'_amp.csv'));
    cd(all_paths)
    save(append(folder,'_emg_data.mat'), "emg_vals", "parameters", "amp_matrix", "activation_matrix");
    cd(dataPath)
    fprintf('\n')
end
