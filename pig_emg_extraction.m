function pig_emg_extraction(datapath, savepath)
% PIG_EMG_EXTRACTION  Per-pulse EMG response extraction for the large-animal (porcine) case.
%
%   pig_emg_extraction(datapath, savepath)
%
%   Replaces the detection half of emg_params_calc_v02.m. The detection rule is the one
%   used for the rodent data, so the two datasets report the same quantity and the
%   Methods sentence covers both:
%
%     band-pass 10-500 Hz (2nd-order Butterworth, zero-phase) on the RAW signal
%       -> optional 60 Hz notch
%       -> for each delivered pulse, a window from the artifact blank to the earlier of
%          LAT_MAX and the next pulse
%       -> test statistic = peak-to-peak within that window, in uV
%       -> threshold = max(THRESH_ABS, (1-ALPHA) percentile of the SAME statistic measured
%          on response-free baseline windows of the SAME length, per channel)
%
%   Input .mat files (from the segmentation step) must contain:
%     emg_data    nConditions x nChannels x nTime, in uV
%     parameters  nConditions x >=3 table (Var1, Var2 = the two currents; Var3 = pulse width)
%     fs          sampling rate, Hz
%     baseline    nChannels x nTime response-free recording for threshold calibration
%   Optional:
%     stim_ttl    1 x nTime or nConditions x nTime logical/numeric trigger. If absent,
%                 pulse times are reconstructed from P.STIM_ONSET_S / P.STIM_FREQ_HZ /
%                 P.N_PULSES below - CHECK THOSE AGAINST YOUR PROTOCOL.
%
%   Output: <savepath>/<k>_calculated.mat holding a struct array `all_responses`, one entry
%   per condition, each with .responses (one row per muscle per pulse, every pulse present
%   with a `detected` flag) and .summary (one row per muscle).

if nargin < 1 || isempty(datapath)
    datapath = fullfile(pwd, 'Segmented Data');
end
if nargin < 2 || isempty(savepath)
    savepath = fullfile(pwd, 'Processed Data v02');
end
if ~isfolder(savepath), mkdir(savepath); end

%% ------------------------------------------------------------------ parameters
P.BAND        = [10 500];   % Hz  - on the RAW signal, as in the rodent pipeline
P.BAND_ORDER  = 2;
P.NOTCH_F     = 60;         % Hz  - set [] to disable
P.NOTCH_BW    = 2;          % Hz
P.LAT_MIN     = 0.001;      % s   - stimulus-artifact blank after each pulse
P.LAT_MAX     = 0.015;      % s   - latest response latency considered
P.GUARD       = 0.0002;     % s   - kept clear of the NEXT pulse
P.THRESH_ABS  = 25;         % uV  - absolute floor. The rodent value is 10x a 2.4 uV RMS
                            %       input-referred noise floor. RE-DERIVE THIS for the
                            %       porcine amplifier: 10 * median(std(baseline,0,2)) is
                            %       printed below so you can compare.
P.ALPHA       = 0.01;       % per-window false-positive rate for the empirical threshold
P.MIN_RESPONSES = 4;        % a muscle contributes to SI only if it has MORE than this many
                            %   detected responses. Matches the rodent code. NOTE: with only
                            %   P.N_PULSES pulses per condition this gate is far more binding
                            %   here than it is in the rodent data - see the printout.
P.STIM_ONSET_S = 0.500;     % s   - first pulse, used only when no TTL channel is present
P.STIM_FREQ_HZ = 30;        % Hz  - (0.500, 0.533, 0.566 ... matches the xlines in
P.N_PULSES     = 9;         %       script_analysis.m: 9 marks at ~33.3 ms spacing)

% Channel map, from the header block of script_analysis.m.
% NOTE the asymmetry in that header: channel 1 is Right Gluteus MEDIUS while channel 7 is
% Left Gluteus MAXIMUS. Both are labelled *GM below, which is how the original scripts had
% it. If the header is right, the labels are wrong; if the labels are right, the header is.
CH_ORDER  = [7, 9, 12, 6, 10, 11, 1, 2, 5, 8, 3, 4];
CH_LABELS = {'LGM','LVL','LRF','LTF','LBF','LS','RGM','RVL','RRF','RTF','RBF','RS'};
nMus = numel(CH_ORDER);

mat_files = dir(fullfile(datapath, '*.mat'));
assert(~isempty(mat_files), 'No .mat files in %s', datapath);

%% ------------------------------------------------------------------ per file
for ii = 1:numel(mat_files)
    S = load(fullfile(datapath, mat_files(ii).name));
    assert(all(isfield(S, {'emg_data','parameters','fs','baseline'})), ...
        '%s is missing one of emg_data / parameters / fs / baseline', mat_files(ii).name);

    fs   = S.fs;
    nCond = size(S.emg_data, 1);

    [b,a]  = butter(P.BAND_ORDER, P.BAND./(fs/2), 'bandpass');
    useNotch = ~isempty(P.NOTCH_F);
    if useNotch
        dNotch = designfilt('bandstopiir','FilterOrder',2, ...
            'HalfPowerFrequency1', P.NOTCH_F-P.NOTCH_BW/2, ...
            'HalfPowerFrequency2', P.NOTCH_F+P.NOTCH_BW/2, ...
            'DesignMethod','butter','SampleRate',fs);
    end

    % ---- threshold calibration on the response-free baseline, same statistic, same length
    base = filtfilt(b, a, S.baseline(CH_ORDER,:)')';
    if useNotch, base = filtfilt(dNotch, base')'; end
    winLen  = max(round((P.LAT_MAX - P.LAT_MIN)*fs), 2);
    nNull   = floor(size(base,2) / winLen);
    assert(nNull >= 20, ['%s: baseline gives only %d response-free windows for threshold ' ...
        'calibration (need >= 20). Supply a longer baseline.'], mat_files(ii).name, nNull);
    B        = reshape(base(:, 1:nNull*winLen), nMus, winLen, nNull);
    nullStat = squeeze(max(B, [], 2) - min(B, [], 2));         % nMus x nNull, peak-to-peak
    noiseThr = local_pctile(nullStat, 1 - P.ALPHA);
    thr      = max(P.THRESH_ABS, noiseThr);

    fprintf('\n%s\n', mat_files(ii).name);
    fprintf('  baseline sample SD (uV), per muscle: %s\n', ...
            strjoin(compose('%.1f', std(base,0,2)'), ' '));
    fprintf('  10 x median baseline RMS = %.1f uV  (compare with P.THRESH_ABS = %.0f)\n', ...
            10*median(std(base,0,2)), P.THRESH_ABS);
    fprintf('  threshold applied (uV):  %s\n', strjoin(compose('%.1f', thr'), ' '));

    % ---- stimulus times
    if isfield(S, 'stim_ttl') && ~isempty(S.stim_ttl)
        ttl  = double(S.stim_ttl(1,:) > (max(S.stim_ttl(:))/2));
        stim = find(diff(ttl) == 1) + 1;
        fprintf('  pulse times from TTL: %d pulses at %.2f Hz\n', ...
                numel(stim), fs/median(diff(stim)));
    else
        stim = round((P.STIM_ONSET_S + (0:P.N_PULSES-1)/P.STIM_FREQ_HZ) * fs);
        warning(['%s: no stim_ttl found - pulse times RECONSTRUCTED as %d pulses at %g Hz ' ...
                 'from %g s. Verify against the protocol before using these numbers.'], ...
                 mat_files(ii).name, P.N_PULSES, P.STIM_FREQ_HZ, P.STIM_ONSET_S);
    end
    stim = stim(stim > 0 & stim < size(S.emg_data,3));
    nP   = numel(stim);
    isi  = [diff(stim), round(median(diff(stim)))];

    all_responses = struct([]);            % cleared per file - do not let entries carry over
    for c = 1:nCond
        x = squeeze(S.emg_data(c, CH_ORDER, :));
        x = filtfilt(b, a, x')';
        if useNotch, x = filtfilt(dNotch, x')'; end

        amp = nan(nMus, nP); pk = nan(nMus, nP); tr = nan(nMus, nP); ok = false(1, nP);
        for k = 1:nP
            w0 = stim(k) + round(P.LAT_MIN*fs);
            w1 = min([stim(k) + round(P.LAT_MAX*fs), ...
                      stim(k) + isi(k) - round(P.GUARD*fs), size(x,2)]);
            if w1 <= w0, continue; end
            ok(k) = true;
            seg = x(:, w0:w1);
            [mx, imx] = max(seg, [], 2);
            [mn, imn] = min(seg, [], 2);
            amp(:,k) = mx - mn;
            pk(:,k)  = w0 + imx - 1;       % GLOBAL sample index, not within-window
            tr(:,k)  = w0 + imn - 1;
        end

        det = amp > thr;
        det(:, ~ok) = false;

        % ---- one row per (muscle, pulse); every pulse kept
        [mIdx, pIdx] = ndgrid(1:nMus, 1:nP);
        responses = table( ...
            reshape(string(CH_LABELS(mIdx)), [], 1), mIdx(:), pIdx(:), ...
            amp(:), pk(:), tr(:), (pk(:) - reshape(repmat(stim,nMus,1),[],1))/fs*1000, ...
            det(:), reshape(repmat(thr,1,nP),[],1), reshape(repmat(ok,nMus,1),[],1), ...
            'VariableNames', {'muscle','channel','pulse_number','amplitude_uV', ...
                              'peak_index','trough_index','latency_ms','detected', ...
                              'threshold_uV','window_valid'});

        % ---- per-muscle summary, and the SI used by the figure script
        nDet  = sum(det, 2);
        contrib = zeros(nMus,1);
        for m = 1:nMus
            if nDet(m) > P.MIN_RESPONSES
                a_m = amp(m, det(m,:));
                contrib(m) = sum(a_m(2:end));       % drop the onset response, as in the rodent SI
            end
        end
        si = contrib ./ sum(contrib);
        if ~isfinite(sum(si)), si = nan(nMus,1); end

        summary = table(string(CH_LABELS(:)), (1:nMus)', thr, nDet, nDet/nP, ...
            arrayfun(@(m) mean(amp(m, det(m,:)), 'omitnan'), (1:nMus)'), ...
            arrayfun(@(m) mean(amp(m, ok),       'omitnan'), (1:nMus)'), ...
            contrib, si, ...
            'VariableNames', {'muscle','channel','threshold_uV','n_responses', ...
                              'response_ratio','mean_amp_detected_uV', ...
                              'mean_amp_all_pulses_uV','si_numerator','selectivity_index'});

        all_responses(c).condition        = c; %#ok<AGROW>
        all_responses(c).parameters       = S.parameters(c,:);
        all_responses(c).n_pulses         = nP;
        all_responses(c).n_valid_windows  = sum(ok);
        all_responses(c).fs               = fs;
        all_responses(c).responses        = responses;
        all_responses(c).summary          = summary;
    end

    save(fullfile(savepath, sprintf('%d_calculated.mat', ii)), 'all_responses', 'P', ...
         'CH_ORDER', 'CH_LABELS', '-v7.3');
    nScored = sum(arrayfun(@(r) any(isfinite(r.summary.selectivity_index)), all_responses));
    fprintf('  %d conditions, %d score an SI (MIN_RESPONSES > %d of %d pulses)\n', ...
            nCond, nScored, P.MIN_RESPONSES, nP);
end
end

% ---------------------------------------------------------------------------
function q = local_pctile(M, p)
% Row-wise p-quantile (0<p<1) by linear interpolation. No Statistics Toolbox.
Ssort = sort(M, 2); n = size(Ssort, 2);
pos = max(1, min(n, p*n + 0.5));
lo = floor(pos); hi = ceil(pos); w = pos - lo;
q = (1-w).*Ssort(:,lo) + w.*Ssort(:,hi);
end
