% Code Description: Chunks RHD Data Segments Based on DIG IN Data

% Author: Ritwik Vatsyayan
% Generated: January 29th, 2025

% Step 1: For a given RHD file, look at DIG IN data to recognize the start
% of a stimulation sequence. Figure out 1s beforwe and after end of the
% stim sequence, and save these points. Run through all the RHD files, do
% not segment the data.

% Step 2: Based on the stimulation points information, segment the data

 %{
Right Side: 1-4
Left Side: 5-8
Biceps, Vastus, Tibialis, Gastro
1: Right Bicep
2: Right Vastus
3: Right Tibialis
4: Right Gastro
5: Left Bicep
6: Left Vastus
7: Left Tibialis
8: Left Gastro
%}  


clear
close all
script_path = pwd;

addpath(pwd)
cd ..
addpath(pwd)
basePath=pwd;
cd('Parameters')
parameter_filepath = pwd;
cd ..

mkdir('Processed Data')
cd('Processed Data')
cd ..
cd('Raw Data')
% Finding all folders in current directory
allItems = dir(pwd);
isFolder = [allItems.isdir];
% Remove . and ..
folderNames = {allItems(isFolder).name};
folderNames = string(folderNames(~ismember(folderNames, {'.', '..'})));


%% Data Chunking Step 1

%for j=1:size(folderNames,2)

    % RHD Files
    j = 7;
    fprintf("Analysis Folder: %d / %d \n", j, size(folderNames,2));
    fprintf("Folder ID: %s \n", folderNames(j));
    cd(folderNames(j))
    working_folder=pwd;
    rhd_files = dir('*.rhd');
    
    %{
    cd(parameter_filepath)
    parameters = read_parameters('Part 2_activation.csv');
    active_parameters = parameters(parameters.Activation == 1, :);
    %}

    % Output Location
    cd(append(basePath,'/Processed Data/'));
    mkdir('Part 3_4')
    cd('Part 3_4')
    emg_save_folder=pwd;

    % There was some weird stuff with the first case, so I will rely on the
    % dig parameters for analysis    
    % Parameter File
    %parameter_matrix = zeros(size(subfolderNames,2),5);

    overflow_flag = 0;
    count_stim=0;

    for i=1:length(rhd_files)
        cd(working_folder)
        %if mod(i, length(rhd_files)/10) < 1
        fprintf("Progress: %d %% \n", round(floor(i*100/length(rhd_files))));
        %end
        if overflow_flag == 0
            read_Intan_RHD2000_file_automated(rhd_files(i).name,pwd);
            clear t_dig t_aux_input spike_triggers reference_channel notes board_dig_in_channels ...
            aux_input_data aux_input_channels
            Fs=frequency_parameters.amplifier_sample_rate;         
            emg_data=amplifier_data;
            dig_data = board_dig_in_data;
            time_vec=t_amplifier;
            clear amplifier_data board_dig_in_data t_amplifier
        end  

        transition_indices_temp = find(diff(dig_data(1,:)) == 1) + 1;        
        if isempty(transition_indices_temp) 
            continue
        end

        % Set the overflow flag conditions
        
        time_offset(1) = transition_indices_temp(1)/Fs;
        count = 0;
        for g = 2:size(transition_indices_temp, 2)
             time_offset(g) = (transition_indices_temp(g) - transition_indices_temp(g-1))/Fs;
             if time_offset(g) > 1.5
                 count = count + 1;
                 start_index(count) = g;
            end
        end
        
        % The way the code is designed, I save all the stims in one
        % condition together. So here, either the 1st condition is normal
        % that starts 1s after the start of the file. The 2nd condition is
        % the 1st stim is less than 1s. The third condition is when there
        % was an overflow. In this case, the start_index is the actual
        % start index of the first stimulation. 

        if overflow_flag == 0
            if time_offset(1) > 1.5
                count_stim = count_stim + 1;
    
                ind1 = transition_indices_temp(1)- 1.5* Fs;
                ind2 = transition_indices_temp(start_index(1) - 1) + 1.5 * Fs;
    
                emg = emg_data(:,ind1:ind2);
                dig = dig_data(:,ind1:ind2);
                time = time_vec(:,ind1:ind2);
                %stim_parameters = active_parameters(count_stim, :);
                
                cd(emg_save_folder)
                save(append(num2str(count_stim),'_ecog.mat'), 'emg','dig','time', 'Fs', '-v7.3');
                cd (working_folder)
            elseif overflow_flag == 0 && time_offset(1) < 1.5
                read_Intan_RHD2000_file_automated(rhd_files(i-1).name,pwd);
                clear t_dig t_aux_input spike_triggers reference_channel notes board_dig_in_channels ...
                    aux_input_data aux_input_channels
                emg_data1=amplifier_data;
                dig_data1 = board_dig_in_data;
                time_vec1=t_amplifier;
                clear amplifier_data board_dig_in_data t_amplifier
    
                count_stim = count_stim + 1;
    
                prev_ind = size(dig_data1, 2) - (1.5 * Fs- time_offset(1) + 1);
                end_ind = transition_indices_temp(start_index(1) - 1) + 1.5 * Fs;
    
                emg = [emg_data1(:,prev_ind:end), emg_data(:,1:end_ind)];
                dig = [dig_data1(:,prev_ind:end), dig_data(:,1:end_ind)];
                time = [time_vec1(:,prev_ind:end), time_vec(:,1:end_ind)];
                % stim_parameters = active_parameters(count_stim, :);
                cd(emg_save_folder)
                save(append(num2str(count_stim),'_ecog.mat'), 'emg', 'dig','time', 'Fs', '-v7.3');
                cd (working_folder)
                clear emg_data1 dig_data1 time_vec1
            end
        else
            overflow_flag = 0;
        end
        % Select the middle few indices where there is no risk of overflow
        % on either side
        
        for g = 1:numel(start_index) - 1
            count_stim = count_stim + 1;

            ind1 = transition_indices_temp(start_index(g))- 1.5 * Fs;
            ind2 = transition_indices_temp(start_index(g+1) - 1) + 1.5 * Fs;

            emg = emg_data(:,ind1:ind2);
            dig = dig_data(:,ind1:ind2);
            time = time_vec(:,ind1:ind2);
            % stim_parameters = active_parameters(count_stim, :);
            cd(emg_save_folder)
            save(append(num2str(count_stim),'_ecog.mat'), 'emg', 'dig','time', 'Fs', '-v7.3');
            cd (working_folder)
        end

        last_offset = (size(dig_data, 2) - transition_indices_temp(end))/Fs;

        if last_offset < 1.5
            overflow_flag = 1;

            emg_data1 = emg_data;
            dig_data1 = dig_data;
            time_vec1 = time_vec;
            
            % Read the next file
            read_Intan_RHD2000_file_automated(rhd_files(i+1).name,pwd);
            clear t_dig t_aux_input spike_triggers reference_channel notes board_dig_in_channels ...
                aux_input_data aux_input_channels emg_data dig_data time_vec

            emg_data=amplifier_data; 
            dig_data = board_dig_in_data;
            time_vec=t_amplifier;
            clear amplifier_data board_dig_in_data t_amplifier

            transition_indices_temp1 = find(diff(dig_data(1,:)) == 1) + 1;
            time_offset1(1) = transition_indices_temp1(1)/Fs;
            count1 = 0;
            for q = 2:size(transition_indices_temp1, 2)
                 time_offset1(q) = (transition_indices_temp1(q) - transition_indices_temp1(q-1))/Fs;
                 if time_offset1(q) > 1.5
                     count1 = count1 + 1;
                     start_index1(count1) = q;
                end
            end

            if time_offset1(1) > 1.5
                count_stim = count_stim + 1;
                last_index = 1.5 * Fs - last_offset + 1;
                ind1 = transition_indices_temp(start_index(end))- 1.5 * Fs;
    
                emg = [emg_data1(:,ind1:end), emg_data(:,1:last_index)];
                dig = [dig_data1(:,ind1:end), dig_data(:,1:last_index)];
                time = [time_vec1(:,ind1:end), time_vec(:,1:last_index)];
                % stim_parameters = active_parameters(count_stim, :);

                cd(emg_save_folder)
                save(append(num2str(count_stim),'_ecog.mat'), 'emg', 'dig','time', 'Fs', '-v7.3');
                cd (working_folder) 
                clear emg_data1 dig_data1 time_vec1 start_index transition_indices_temp count
            else
                count_stim = count_stim + 1;
                ind2 = transition_indices_temp1(start_index1(1) - 1) + 1.5 * Fs;
                ind1 = transition_indices_temp(start_index(end))- 1.5 * Fs;
    
                emg = [emg_data1(:,ind1:end), emg_data(:,1:ind2)];
                dig = [dig_data1(:,ind1:end), dig_data(:,1:ind2)];
                time = [time_vec1(:,ind1:end), time_vec(:,1:ind2)];
                % stim_parameters = active_parameters(count_stim, :);

                cd(emg_save_folder)
                save(append(num2str(count_stim),'_ecog.mat'), 'emg', 'dig','time', 'Fs', '-v7.3');
                cd (working_folder)
                clear emg_data1 dig_data1 time_vec1 start_index transition_indices_temp count
            end
        else
            count_stim = count_stim + 1;
            ind1 = transition_indices_temp(start_index(end))- 1.5 * Fs;
            ind2 = transition_indices_temp(end) + 1.5 * Fs;
            emg = emg_data(:,ind1:ind2);
            dig = dig_data(:,ind1:ind2);
            time = time_vec(:,ind1:ind2);
            % stim_parameters = active_parameters(count_stim, :);
            cd(emg_save_folder)
            save(append(num2str(count_stim),'_ecog.mat'), 'emg', 'dig','time', 'Fs', '-v7.3');
            cd (working_folder)
            clear emg_data dig_data time_vec start_index transition_indices_temp count
        end
    end
    cd ..
    cd(script_path)
%end

