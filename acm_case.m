function C = acm_case(case_number, variant)
%
% VARIANT (optional). Re-analyses written by recompute_onset_beats.m land in
% files such as Jul11_responses_onset2_min4.mat. Pass the suffix here and
% every downstream script reads that file instead of the base run, with no
% other edit:
%
%   C = acm_case(2, '_onset2_min4');
%
% Passing a string that ends in '.mat' uses it as the full filename.
%ACM_CASE  Single source of truth for per-animal paths, folders and layout.
%
% Every script in the ACM pipeline calls this instead of carrying its own
% copy of the case block. The duplication this replaces has already caused
% one silent bug: the parameter FILE NAME groups cases 1 and 3 together
% (both '<folder>_activation.csv'; only case 2 uses '<folder>_parameters.csv')
% while the parameter COLUMN MAPPING treats all three differently. Reasoning
% "case 3 behaves like case 1" is right for the filename and wrong for the
% columns, so the two rules must live side by side where both are visible.
%
%   C = acm_case(2);                 % July 11
%   par = acm_case_params(C, raw);   % apply this case's column mapping
%
% Case numbering follows emg_params_calc_v07. NOTE it is NOT the Case01/02/03
% numbering used in the exported landscape CSVs: there, Case01 = April 30,
% Case02 = July 11, Case03 = December 10. Here 1 = Dec10, 2 = Jul11,
% 3 = Apr30. C.export_name carries the other label so the two can be joined.

switch case_number
    case 1   % December 10
        C.case_name      = 'Dec10';
        C.export_name    = 'Case03';
        C.working_path   = ['/Volumes/BeamSteeringData/2024/20241210_Brain_Spine_Data/' ...
                            'LH_LGA_StimRecCortical_20241210/Step 3/Processed Data/EMG'];
        C.parameter_path = ['/Volumes/BeamSteeringData/2024/20241210_Brain_Spine_Data/' ...
                            'LH_LGA_StimRecCortical_20241210/Step 3/Processed Data/Parameters'];
        C.condition_folders = {'Step 3_a2','Step 3_a','Step 3_b2','Step 3_b','Step 3_c','Step 3_d'};
        C.data_folders      = {'A2','A','B2','B','C','D'};
        C.param_suffix   = '_activation.csv';
        C.emg_pattern    = '%s_emg.mat';
        % VERIFIED against 'Step 3_a_activation.csv' (144 rows + header, 9
        % columns): [Channel 1, Channel 2, Amplitude 1, Amplitude 2, PW1,
        % PW2, Frequency1, Frequency2, Activation]. The original mapping
        % [3 4 7 8 5] is correct.
        %
        % NOTE the Step 1 file in the same study is a DIFFERENT layout -
        % single contact, and its 'Frequency' column holds a PERIOD IN
        % SECONDS. Step 3 holds hertz. Frequency units are therefore a
        % property of the FILE, not of the animal; this entry describes the
        % Step 3 files, which are the ones the pipeline reads.
        C.param_cols     = [3 4 7 8 5];   % -> [I1 I2 f1 f2 PW]
        C.param_verified = true;
        C.pw_scale       = 1e6;           % PW1/PW2 in seconds
        C.param_header   = true;          % header row present
        C.freq_unit      = 'Hz';          % Step 3 is in hertz (Step 1 was not)
        C.stim_fs        = 30000;         % RECORDS at 20 kHz, STIMULATES at 30 kHz.
                                          % Measured TTL intervals of 20.667 and
                                          % 21.333 recording samples are exactly 31
                                          % and 32 samples at 30 kHz - the same
                                          % delivered carriers (967.74, 937.50 Hz)
                                          % as every other animal. Without this the
                                          % intervals look dithered and the beat
                                          % resolves to one carrier period.
        C.col_contact_num = [1 2];        % Channel 1 / Channel 2, numeric
        C.col_delivered  = [];   % 'Activation' is all 1: a SURVIVOR list, not a flag
        C.col_index      = [];
        C.col_contact    = [];
        C.vars           = {'time_save','emg_raw_data','dig_data_save','Fs'};

    case 2   % July 11
        C.case_name      = 'Jul11';
        C.export_name    = 'Case02';
        C.working_path   = '/userdata/rvatsyayan/EncoderDecoder/July11';
        C.parameter_path = C.working_path;
        C.condition_folders = {'a','b','c','d','f','h','i','k'};
        C.data_folders      = {'a','b','c','d','f','h','i','k'};
        C.param_suffix   = '_parameters.csv';
        C.emg_pattern    = '%s.mat';
        C.param_cols     = [1 2 3 4 5];   % verified against a_parameters.csv (144 x 8)
        C.param_verified = true;
        C.param_header   = false;  % verified: first row is data
        C.stim_fs        = [];     % stim clock == recording clock
        C.freq_unit      = 'Hz';
        C.pw_scale       = 1;
        C.col_delivered  = 7;   % 0 = the stimulation software skipped this condition.
                                % In folder 'a' the six zeros are rows 11, 37, 40, 52,
                                % 89 and 108 - exactly the six missing .mat files.
        C.col_index      = 8;   % original condition index; column 6 is a random sort
                                % key, so the file is in randomised presentation order
                                % and this is the number the .mat is named by
        C.col_contact    = [];
        C.vars           = {'t_chunk','raw','dig','sampling_rate'};

    case 3   % April 30
        C.case_name      = 'Apr30';
        C.export_name    = 'Case01';
        C.working_path   = '/userdata/rvatsyayan/EncoderDecoder/April30';
        C.parameter_path = C.working_path;
        C.condition_folders = {'L1R1','L1R3','L3R3'};
        C.data_folders      = {'L1R1','L1R3','L3R3'};
        C.param_suffix   = '_parameters.csv';   % CORRECTED: the files are
                                % L1R1_parameters.csv etc, not _activation.csv
        C.emg_pattern    = '%s.mat';
        C.param_cols     = [3 4 5 6 7];   % verified against L1R1_parameters.csv
        C.param_verified = true;
        C.param_header   = false;  % verified: first row is data
        C.stim_fs        = [];     % stim clock == recording clock
        C.freq_unit      = 'Hz';
                                % (1500 x 7). Columns 1-2 are TEXT contact labels
                                % ('a-016','d-013'), so the file is not purely
                                % numeric and must not be read with a plain
                                % readmatrix - see acm_read_params.
        C.pw_scale       = 1;
        C.col_delivered  = [];
        C.col_index      = [];
        C.col_contact    = [1 2];  % stimulating contact pair, an extra factor:
                                % L1R1 is 5 contact pairs x 300 parameter combos.
                                % It must enter the CMH strata, or conditions that
                                % differ only by electrode get pooled.
        C.vars           = {'t_emg','emg_data','dig_data','IntanFS'};

    otherwise
        error('acm_case: unknown case_number %d (expected 1, 2 or 3)', case_number);
end

C.case_number = case_number;
% Machine override. The paths above are where each animal's data lived when
% it was extracted; a later session may be on a different machine or a drive
% that mounts elsewhere. Setting the ACM_DATA_ROOT environment variable
% rebases every path onto <root>/<same leaf folder>, so no script and no case
% block has to be edited:
%
%   setenv('ACM_DATA_ROOT', '/Volumes/BeamSteeringData/ACM')
%
% A leaf folder of the same name must exist under the root.
% (a) PREFIX SUBSTITUTION, the general form. Works for any case, including
%     case 1 whose paths are several levels deep and whose parameter_path
%     differs from working_path:
%
%       setenv('ACM_PATH_FROM', '/Volumes/BeamSteeringData')
%       setenv('ACM_PATH_TO',   '/userdata/rvatsyayan/BeamSteeringData')
%
pfrom = getenv('ACM_PATH_FROM'); pto = getenv('ACM_PATH_TO');
if ~isempty(pfrom) && ~isempty(pto)
    C.working_path   = strrep(C.working_path,   pfrom, pto);
    C.parameter_path = strrep(C.parameter_path, pfrom, pto);
end

% (b) LEAF REBASE, the shorthand. Only valid when the animal folder is the
%     LAST component of the path, which is true for cases 2 and 3 but not
%     for case 1, where the leaf is a sub-directory of a deeper tree.
root = getenv('ACM_DATA_ROOT');
if ~isempty(root)
    [~, leaf, ext] = fileparts(strip(C.working_path, 'right', filesep));
    sameParam  = strcmp(C.parameter_path, C.working_path);
    candidate  = fullfile(root, [leaf ext]);
    % Validated by EXISTENCE, not by guessing whether the leaf is the animal
    % folder: case 1's path ends in a sub-directory several levels down, and
    % cases 2 and 3 end in 'July11'/'April30' which do not equal their
    % case_name ('Jul11'/'Apr30'). Only the filesystem can settle it.
    if ~isfolder(candidate)
        error(['acm_case: ACM_DATA_ROOT gives %s for case %d, which does not ' ...
               'exist. This shorthand only works when the animal folder is the ' ...
               'LAST component of the data path. Case 1''s path ends several ' ...
               'levels deeper, so use the prefix form there:\n' ...
               '  setenv(''ACM_PATH_FROM'', ''%s'')\n' ...
               '  setenv(''ACM_PATH_TO'',   ''<the same tree on this machine>'')'], ...
              candidate, case_number, C.working_path);
    end
    C.working_path = candidate;
    if sameParam, C.parameter_path = C.working_path; end
end

C.responses_file = sprintf('%s_responses.mat', C.case_name);
if nargin >= 2 && ~isempty(variant)
    if endsWith(variant, '.mat')
        C.responses_file = variant;
    else
        C.responses_file = sprintf('%s_responses%s.mat', C.case_name, variant);
    end
end
C.variant = '';
if nargin >= 2 && ~isempty(variant), C.variant = variant; end

% ---- montage, identical across cases ------------------------------------
C.channel_names = {'LTA','LBF','LVL','LS','LGM','LEO','RG','RTA','LG','RBF','RVL','RS','RGM','REO'};
C.obliques      = [6 14];                        % LEO, REO
C.analyse       = setdiff(1:14, C.obliques);     % 12 hindlimb muscles
C.display_idx   = [1 2 3 4 5 9 8 10 11 12 13 7]; % figure row order
C.display_lab   = C.channel_names(C.display_idx);
C.col_f1        = 3;    % within the REDUCED parameter row [I1 I2 f1 f2 PW]
C.col_f2        = 4;
C.col_pw        = 5;

% Does this animal have matched no-offset controls? Apr30 does not: no row of
% L1R1_parameters.csv has f1 == f2, so the offset-vs-no-offset statistics
% cannot be run on it at all. Jul11 does: 48 of 144 rows in folder 'a'.
C.has_controls  = ismember(case_number, [1 2]);
end
