%% Per-pulse EMG response extraction for the frequency sweep.
%   emg_response_extraction(dataFolder, paramFile, outFile)
%
%   dataFolder : folder of condition files. Accepts either
%                  (i)  *_ecog.mat written by initial_data_chunks.m
%                       (variables: emg [8 x N], dig [>=1 x N], time, Fs), or
%                  (ii) a single 11 x N matrix  [time; 8 EMG; TTL; unused]
%                       (the HF_Example / LF_Example format).
%   paramFile  : (optional, '' to skip) stimulation-parameter spreadsheet read by
%                read_par. Joined to condition files on Sequence == file number.
%   outFile    : (optional) output .mat. Default 'all_emg_responses.mat'.
%
%   Saves ONE variable, a struct array `all_results`, with one entry per condition
%   file (plus the parameter struct `P`):
%     .filename .sequence .Fs
%     .stimulation - measured n_pulses, frequency_measured_Hz, pulse_width_measured_us,
%                    n_valid_windows, window_ms
%     .parameters  - nominal frequency / pulse width / amplitude / pulses from the
%                    spreadsheet, for cross-checking against the measured values
%     .baseline    - per-channel pre-stimulus mean and SD
%     .threshold   - mode, alpha, and the per-channel threshold actually applied
%     .responses   - table, ONE ROW PER (muscle, stimulation pulse). Every pulse is
%                    recorded, with a `detected` flag, so means can be taken over all
%                    pulses or over detected responses only without re-running.
%     .summary     - table, one row per muscle: n_responses, response_ratio, the three
%                    mean-amplitude variants, inter_response_freq_Hz, train_rms_over_baseline
%
%   There is NO top-level `responses` or `conditions` variable. Call
%   flatten_results(all_results) to get the one-row-per-(condition, muscle) table that
%   plot_frequency_response.m indexes into.
%
%   Author: written for the ACM frequency-sweep analysis.
%   Channel map (from the recording montage):
%     1 R Bicep  2 R Vastus  3 R Tibialis  4 R Gastro
%     5 L Bicep  6 L Vastus  7 L Tibialis  8 L Gastro

%% Script parameters
clear; close all; clc;

P.BAND        = [10 500];   % Hz, band-pass                (Methods)
P.BAND_ORDER  = 2;          %                              (Methods)
P.NOTCH_F     = 60;         % Hz, mains notch
P.NOTCH_BW    = 2;          % Hz, notch width
P.LAT_MIN     = 0.001;      % s, start of response window after each pulse (artifact blank)
P.LAT_MAX     = 0.015;      % s, latest response latency considered
P.GUARD       = 0.0002;     % s, kept clear of the NEXT pulse
P.THRESH_ABS  = 25;         % uV, hardware noise-floor criterion   (Methods)
P.THRESH_MODE = 'empirical';% 'empirical' = (1-ALPHA) percentile of the SAME statistic measured
                            %               on response-free pre-stimulus windows of the SAME
                            %               length. Recommended - see note below.
                            % 'sd'        = P.THRESH_SD x SD of the raw baseline samples
                            %               (the v0.6 Methods wording; statistically
                            %               inconsistent with a peak-to-peak test statistic)
P.ALPHA       = 0.01;       % false-positive rate per window, for THRESH_MODE 'empirical'
P.THRESH_SD   = 5;          % SD multiple, for THRESH_MODE 'sd'
P.THRESH_COMB = 'max';      % 'max' = require BOTH the absolute and the noise criterion
                            % 'min' = the literal v0.6 Methods wording (do not use: on this
                            %         data it makes noisy channels the most sensitive)

% NOTE ON THE THRESHOLD STATISTIC
% The test statistic here is peak-to-peak over a ~14 ms window. The peak-to-peak of a
% response-free window of band-limited noise has a median near 3 x the raw sample SD and a
% 95th percentile near 6.4 x (measured on LF_Example and HF_Example, 105 windows x 8
% channels each). A threshold written as "5 SD of the baseline" therefore sits INSIDE the
% noise distribution of the statistic it is applied to: 11.4 % of response-free windows
% exceed it. 'empirical' removes the mismatch by calibrating on the statistic actually
% tested, and is equivalent to median + ~3.2 x SD of the peak-to-peak distribution.

P.BASE_END    = 0.020;      % s, baseline ends this long before the first pulse
P.RMS_BAND    = [20 450];   % Hz, band for the window-free sustained-activity metric

MUSCLES = {'R Bicep','R Vastus','R Tibialis','R Gastro', ...
           'L Bicep','L Vastus','L Tibialis','L Gastro'};

%% Main Calculation
par = table();
all_parameters = struct;

data_path = '/Volumes/BeamSteeringData/2024/Jan 12/EMG/Step 2/Processed Data';
param_files = dir((fullfile(data_path, '*.xlsx')));

conditions = ["Part 1", "Part 2", "Part 2 Missed", "Part 3", "Part 3_3", "Part 3_4", "Part 4"];

%%
all_results = struct();
for ind1 = 1:numel(conditions)
    dataFolder = fullfile(data_path, conditions(ind1));
    files = dir(fullfile(dataFolder, '*.mat'));

    parameters = readtable(fullfile(data_path, sprintf("%s EMG Paramaters.xlsx", conditions(ind1))));

    par = [par; parameters];
    n_parameters = size(parameters, 1);

    % Initialize Response Variables
    results = struct();

    for ii = 1:n_parameters
        % Files based on parameter list
        parameter_sequence = parameters.Sequence(ii);
        fname = fullfile(dataFolder, sprintf("%d_ecog.mat", parameter_sequence));

        % Pre-declare every field in a fixed order. Struct-array concatenation across
        % folders fails if any entry is missing a field, so a skipped file must still
        % carry the full field set (with empty values).
        results(ii).parameter_row = parameters(ii,:);
        results(ii).filename      = fname;
        results(ii).sequence      = parameter_sequence;
        results(ii).Fs            = NaN;
        results(ii).stimulation   = [];
        results(ii).parameters    = [];
        results(ii).baseline      = [];
        results(ii).threshold     = [];
        results(ii).responses     = [];
        results(ii).summary       = [];

        %% Load data file
        if ~isfile(fname)
            warning('missing file, skipped: %s', fname); continue
        end
        fprintf('Reading file: %s\n', fname);
        [emg, dig, Fs] = local_load(fname);
        if isempty(emg)
            warning('unrecognised contents, skipped: %s', fname); continue
        end
        results(ii).Fs = Fs;

        %% Filter the data
        nCh = size(emg,1);
    
        %  Filter: Band Pass and Notch
        [b,a] = butter(P.BAND_ORDER, P.BAND./(Fs/2), 'bandpass');
        d = designfilt('bandstopiir','FilterOrder',2, ...
            'HalfPowerFrequency1', P.NOTCH_F-P.NOTCH_BW/2, ...
            'HalfPowerFrequency2', P.NOTCH_F+P.NOTCH_BW/2, ...
            'DesignMethod','butter','SampleRate',Fs);
        x = filtfilt(b, a, emg')';
        x = filtfilt(d, x')';

        %% Detect Stimulation Events
        ttl   = double(dig(1,:) > 0.5);
        rise  = find(diff(ttl) ==  1) + 1;
        fall  = find(diff(ttl) == -1) + 1;
        if numel(rise) < 2
            warning('%s: fewer than 2 TTL pulses, skipped', fname); continue
        end

        %% Condition Responses
        nP = numel(rise);
        % pulse width measured from the TTL itself (cross-check on the spreadsheet)
        nPair   = min(numel(rise), numel(fall));
        pw_meas = median(fall(1:nPair) - rise(1:nPair)) / Fs;
        isi     = diff(rise);
        f_meas  = Fs / median(isi);
        isi(end+1) = median(isi); 

        %% Baseline Stats
        % pre-stimulus baseline
        bEnd = rise(1) - round(P.BASE_END*Fs);
        if bEnd <= 1
            warning('%s: no pre-stimulus baseline available, skipped', fname); continue
        end
        base   = x(:, 1:bEnd);
        baseMu = mean(base, 2);
        baseSd = std(base, 0, 2);

        %% Response Windows
        % per-pulse response windows
        % The window is capped by the inter-pulse interval, so windows can never
        % overlap and can never contain the following stimulus pulse. When the ISI is
        % shorter than the artifact blank there is NO valid window and the condition
        % is flagged rather than silently returning zero responses.
        w0 = rise + round(P.LAT_MIN*Fs);
        w1 = min([rise + round(P.LAT_MAX*Fs); rise + isi - round(P.GUARD*Fs); ...
                  repmat(size(x,2), 1, nP)], [], 1);
        valid = w1 > w0;
        nValid = sum(valid);
        winMax = (median(w1(valid)-w0(valid))+1)/Fs;

        %% Threshold Methodology
        % detection threshold
        % Calibrated on the SAME statistic (peak-to-peak) over response-free pre-stimulus
        % windows of the SAME length as the response windows, so the threshold and the test
        % are the same quantity.
        switch P.THRESH_MODE
            case 'empirical'
                if any(valid), nWin = max(round(median(w1(valid)-w0(valid)))+1, 2);
                else,          nWin = max(round((P.LAT_MAX-P.LAT_MIN)*Fs), 2);
                end
                nNull = floor(bEnd / nWin);
                if nNull < 20
                    warning(['%s: only %d response-free windows available for threshold ' ...
                        'calibration (need >=20); skipped. Lengthen the pre-stimulus pad ' ...
                        'or set P.THRESH_MODE = ''sd''.'], fname, nNull);
                    continue
                end
                B = reshape(base(:, 1:nNull*nWin), nCh, nWin, nNull);   % ch x samples x window
                nullStat = squeeze(max(B, [], 2) - min(B, [], 2));      % ch x nNull, peak-to-peak
                noiseThr = local_pctile(nullStat, 1-P.ALPHA);   % no toolbox dependency
            case 'sd'
                noiseThr = baseMu + P.THRESH_SD*baseSd;
            otherwise
                error('P.THRESH_MODE must be ''empirical'' or ''sd''');
        end
        switch P.THRESH_COMB
            case 'max', thr = max(P.THRESH_ABS, noiseThr);
            case 'min', thr = min(P.THRESH_ABS, noiseThr);
            otherwise,  error('P.THRESH_COMB must be ''max'' or ''min''');
        end

        %% Response Parameters
        % Measure every pulse
        nRow  = nCh*nP;
        
        cond  = repmat(string(fname), nRow, 1);
        chCol = zeros(nRow,1);
        muCol = strings(nRow,1);
        
        pulse = zeros(nRow,1);
        ampC  = nan(nRow,1);
        pkIdx = nan(nRow,1);
        pkVal = nan(nRow,1);
        trIdx = nan(nRow,1);
        latMs = nan(nRow,1);
        
        detC  = false(nRow,1);
        thrC  = zeros(nRow,1);
        okW   = false(nRow,1);
        
        r = 0;

        for k = 1:nP
            if valid(k)
                seg = x(:, w0(k):w1(k));
            end
            for c = 1:nCh
                r = r + 1;
        
                chCol(r) = c;
                muCol(r) = MUSCLES{min(c,numel(MUSCLES))};
                pulse(r) = k;
                thrC(r)  = thr(c);
                okW(r)   = valid(k);
        
                if ~valid(k)
                    continue
                end
        
                [mx, imx] = max(seg(c,:));
                [mn, imn] = min(seg(c,:));
        
                ampC(r)  = mx - mn;
                pkVal(r) = mx;
        
                pkIdx(r) = w0(k) + imx - 1;
                trIdx(r) = w0(k) + imn - 1;
                latMs(r) = (pkIdx(r) - rise(k)) / Fs * 1000;
        
                detC(r) = ampC(r) > thr(c);
            end
        end

        %% Store per-pulse responses
        responses = table( ...
            cond, chCol, muCol, pulse, ampC, pkVal, pkIdx, trIdx, latMs, ...
            detC, thrC, okW, ...
            'VariableNames', { ...
                'condition','channel','muscle','pulse_number','amplitude_uV', ...
                'peak_uV','peak_index','trough_index','latency_ms', ...
                'detected','threshold_uV','window_valid'});

        %% per-condition summary
        nDet   = zeros(nCh,1); respRatio = nan(nCh,1);
        meanDet = nan(nCh,1); meanAll = nan(nCh,1); meanDetNo1 = nan(nCh,1);
        interF  = nan(nCh,1); rmsRatio = nan(nCh,1);
    
        % window-free sustained-activity metric, defined at every frequency
        [br,ar] = butter(2, P.RMS_BAND./(Fs/2), 'bandpass');
        xr    = filtfilt(br, ar, emg')';
        trSeg = xr(:, rise(1):min(rise(end)+round(0.02*Fs), size(xr,2)));
        bSeg  = xr(:, 1:bEnd);
    
        for c = 1:nCh
            m = chCol == c;
            dd = detC(m); aa2 = ampC(m); pp = pkIdx(m);
            nDet(c)      = sum(dd);
            respRatio(c) = sum(dd) / nP;                       % responses per delivered pulse
            if any(dd)
                meanDet(c) = mean(aa2(dd));
                dpk = diff(sort(pp(dd)));
                if ~isempty(dpk), interF(c) = Fs / median(dpk); end   % inter-response frequency
                dd2 = dd; dd2(find(dd,1)) = false;             % drop the onset response
                if any(dd2), meanDetNo1(c) = mean(aa2(dd2)); end
            end
            if any(~isnan(aa2)), meanAll(c) = mean(aa2(~isnan(aa2))); end
            rmsRatio(c) = std(trSeg(c,:)) / std(bSeg(c,:));
        end

        summary = table((1:nCh)', string(MUSCLES(1:nCh))', thr, baseSd, nDet, respRatio, ...
            meanDet, meanDetNo1, meanAll, interF, rmsRatio, ...
            'VariableNames', { ...
                'channel','muscle','threshold_uV','baseline_sd_uV', ...
                'n_responses','response_ratio', ...
                'mean_amp_detected_uV', ...
                'mean_amp_detected_no_onset_uV', ...
                'mean_amp_all_pulses_uV', ...
                'inter_response_freq_Hz', ...
                'train_rms_over_baseline'});

        %% Store all results for this file
        results(ii).filename = fname;
        results(ii).sequence = parameter_sequence;
        results(ii).Fs = Fs;
        
        results(ii).stimulation = struct( ...
            'n_pulses', nP, ...
            'frequency_measured_Hz', f_meas, ...
            'pulse_width_measured_us', pw_meas*1e6, ...
            'n_valid_windows', nValid, ...
            'window_ms', winMax*1000);
        
        results(ii).parameters = struct( ...
            'frequency_nominal_Hz', parameters.SetupFreq(ii), ...
            'pulse_width_nominal_us', parameters.PulseWidth(ii), ...
            'amplitude_nominal_uA', parameters.SetupAmp(ii), ...
            'pulses_nominal', parameters.Pulses(ii));
        
        results(ii).baseline = struct( ...
            'mean_uV', baseMu, ...
            'sd_uV', baseSd);
        
        results(ii).threshold = struct( ...
            'mode', P.THRESH_MODE, ...
            'alpha', P.ALPHA, ...
            'values_uV', thr);
        
        results(ii).responses = responses;
        results(ii).summary = summary;

        %% Final Stats
        fprintf(['  -> %.1f Hz | %d pulses | valid: %d | ' ...
             'response ratio: %.2f-%.2f | threshold: %.1f-%.1f uV\n'], ...
             f_meas, nP, nValid, ...
             min(respRatio), max(respRatio), ...
             min(thr), max(thr));
    end

    if ind1 == 1
        all_results = results;
    else
        all_results = [all_results, results];
    end
       
end

%% Final Storage
outFile = fullfile(data_path, "all_emg_responses.mat");
save(outFile, 'all_results', 'P', '-v7.3');

fprintf('\nWrote %s: %d conditions\n', outFile, numel(all_results));

%% Helpers
function [emg, dig, Fs] = local_load(f)
S = load(f);
emg = []; dig = []; Fs = NaN;
if isfield(S,'emg') && isfield(S,'dig')
    emg = S.emg; dig = S.dig;
    if isfield(S,'Fs'), Fs = S.Fs;
    elseif isfield(S,'time'), Fs = 1/median(diff(S.time));
    end
    if size(emg,1) > 8, emg = emg(1:8,:); end
else
    fn = fieldnames(S);
    for q = 1:numel(fn)
        v = S.(fn{q});
        if isnumeric(v) && size(v,1) == 11
            Fs  = 1/median(diff(v(1,:)));
            emg = v(2:9,:);
            dig = v(10,:);
            return
        end
    end
end
end

function q = local_pctile(M, p)
% Row-wise p-quantile (0<p<1) by linear interpolation. No toolbox required.
S = sort(M, 2);
n = size(S, 2);
pos = max(1, min(n, p*n + 0.5));
lo = floor(pos); hi = ceil(pos); w = pos - lo;
q = (1-w).*S(:,lo) + w.*S(:,hi);
end

