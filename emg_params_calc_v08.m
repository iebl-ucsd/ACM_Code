%% EMG response parameter calculation -- v08
% Beat-locked analysis with carrier suppression and empirical response testing
%
% PURPOSE
%   Calculate stimulation-evoked EMG response metrics for each recorded
%   muscle/channel under ACM stimulation. The analysis is designed for
%   beat-locked responses produced by two offset high-frequency carriers.
%
% DATA ORGANIZATION
%   All EMG arrays are stored as [channels x time]:
%       row    = muscle/channel
%       column = time sample
%
%   Single-channel filtering therefore uses:
%       filtfilt(b,a,x')'
%   so that filtering is performed along the time dimension.
%
% ANALYSIS OVERVIEW
%   1. Resolve the stimulation beat period directly from the sampled
%      digital pulse trains.
%   2. Exclude the initial stimulation beat(s) as an onset period.
%   3. Suppress residual carrier-frequency activity with a low-pass filter.
%   4. Extract a fixed-duration snippet after each steady-state beat.
%   5. Linearly detrend each snippet.
%   6. Average the beat-locked snippets within each channel.
%   7. Quantify response amplitude as peak-to-peak amplitude of the
%      beat-averaged waveform.
%   8. Estimate an empirical null distribution using randomly positioned
%      pre-stimulation snippets.
%   9. Assess waveform reproducibility with an odd/even beat
%      split-half correlation.
%  10. Flag channels with substantial carrier-frequency contamination.
%
% RESPONSE DEFINITION
%   A channel is classified as responding only when BOTH criteria are met:
%
%       beat-averaged P2P >= P.min_ratio * empirical-null P99
%       split-half correlation p < P.alpha_r
%
%   Sub-threshold individual snippets are retained as zero in the
%   Greiner-style per-beat amplitude vector. This vector is saved separately
%   from the primary beat-averaged P2P statistic.
%
% METHOD BASIS
%   Greiner et al., Nature Communications 2021;12:435.
%   "Muscle recruitment and recruitment curves."
%   doi:10.1038/s41467-020-20703-1
%
% ACM-SPECIFIC CONSIDERATIONS
%   - Responses are aligned to constructive-interference beat epochs,
%     rather than to individual carrier pulses.
%   - The beat period is determined from the realized integer-sample
%     pulse intervals:
%         beatPeriod = lcm(i1,i2) = i1*i2/gcd(i1,i2)
%   - Carrier residue is explicitly suppressed before response measurement.
%   - The onset epoch is excluded by beat count rather than by removing
%     only the first detected response.
%
% OUTPUT
%   all_responses(count).emg_stats(ch) contains channel-level response
%   metrics, including:
%       p2p_mean        beat-averaged P2P amplitude
%       amplitude       per-beat P2P vector (sub-threshold = 0)
%       p2p_sd          SD of per-beat amplitudes
%       n_beats         number of steady-state beats analyzed
%       onset_p2p_mean  onset-period P2P
%       splithalf_r     odd/even waveform correlation
%       p_amp           empirical amplitude p-value
%       p_splithalf     empirical reproducibility p-value
%       null_p2p_pct    empirical null percentile
%       amp_ratio       observed P2P / null P99
%       baseline_sd     pre-stimulation baseline SD
%       threshold_used  Greiner-style per-snippet threshold
%       carrier_ratio   stimulation/pre-stimulation carrier RMS ratio
%       peak_latency_ms latency of the beat-averaged response
%       mean_snippet    beat-averaged waveform
%       onset_snippet   onset-period averaged waveform
%       responded       final binary response classification
%
% THE STIMULATOR DELIVERS round(fs/f) + 1 SAMPLES PER PERIOD  (new in v07)
%   The requested frequency in the parameter table is not the frequency
%   delivered: the period carries a fixed one-sample excess, the signature
%   of an off-by-one in a countdown timer. Requested 1000 Hz is delivered as
%   31 samples = 967.74 Hz; requested 967.74 Hz as 32 samples = 937.50 Hz.
%   Confirmed on four Step 3_a2 conditions and on the two-row July11 file,
%   where the model reproduces the measured beat period of 992 samples.
%
%   This is why matching must compare DELIVERED INTERVALS rather than
%   requested hertz, and it makes the beat period exact arithmetic even with
%   one train recorded - the carrier envelope is no longer needed to find
%   it, only to set the phase.
%
%   It also means a table row listing the SAME frequency twice is a matched
%   no-offset CONTROL: both trains deliver the same interval and there is no
%   beat. Those conditions are counted in control_log and skipped, not
%   reported as analysis failures.
%
% BEAT TIMING WHEN THE TTL IS INCOMPLETE
%   Beat resolution moved out to resolve_beat.m, which must be on the path.
%   Not every animal has both stimulation trains on the digital record:
%
%     April30  ONE row, uniform 32-sample interval   -> 937.50 Hz at 30 kHz
%     Dec10    ONE row, DITHERED 20/21-sample interval -> 967.74 Hz at 20 kHz
%     July11   TWO rows, 31 and 32 samples           -> both carriers present
%
%   Three things follow. (i) The realised rate must come from a least-squares
%   fit to the pulse times, not from median(diff): only the fit recovers the
%   sub-sample period of a dithered train. (ii) The sample rate is NOT the
%   same across animals - Dec10 is 20 kHz, and read as 30 kHz its train
%   becomes 1451.6 Hz, which is no carrier in this study. resolve_beat
%   cross-checks the measured rate against the parameter table and warns when
%   another sample rate would reconcile them. (iii) With one train recorded
%   the period is recoverable by arithmetic but the PHASE is not, because the
%   unrecorded train's phase is free. It is estimated from the carrier-band
%   envelope, which is amplitude-modulated at the beat frequency by
%   construction.
%
%   Cost of the missing train, measured on the two-row July11 file by
%   discarding its second row and re-deriving the phase: amplitude and
%   reproducibility survive (LTA 25.9 -> 26.8 uV, RVL 15.6 -> 15.8 uV,
%   split-half r within 0.04) but LATENCY shifts by about 1.8 ms. Every
%   condition therefore carries period_source, phase_source and
%   phase_unc_ms; treat latency from a single-TTL condition as +/-2 ms and
%   do not compare it with a two-TTL condition without saying so.
%
% NOTE
%   The script should be run on one condition set at a time and compared
%   against the previous analysis version before replacing existing results.

clear; close all; addpath(pwd);clc;
base_path = pwd;
case_number = 1;

% Paths, folders, parameter-file suffix and column mapping all come from
% acm_case.m, so this script no longer carries its own copy. The suffix rule
% in particular was wrong for Apr30 until the files were inspected.
C = acm_case(case_number);
working_path      = C.working_path;
parameter_path    = C.parameter_path;
case_name         = C.case_name;
condition_folders = C.condition_folders;
data_folders      = C.data_folders;

%% parameters
P.channel_names = {'LTA','LBF','LVL','LS','LGM','LEO','RG','RTA','LG','RBF','RVL','RS','RGM','REO'};
P.analyse       = setdiff(1:14, [6 14]);   % exclude LEO/REO: artifact-dominated
P.bp            = [10 500];   % Hz. Data may already be filtered; see P.PREFILTERED
P.bp_order      = 2;
P.notch_line    = 60;
P.notch_q       = 30;
P.prefiltered   = false;      % true if the .mat already holds filtered traces
P.carrier_lp    = 400;        % Hz. Carrier suppression, applied ALWAYS        (B)
P.carrier_lp_order = 8;       % order-2 at 500 Hz does NOT reject a 968 Hz carrier
P.carrier_pad   = 60;         % Hz either side of the carriers for the QC ratio
P.onset_beats   = 1;          % exclude this many beats as onset               (C)
P.blank_ms      = 2;          % blank after each beat alignment
P.snip_ms       = 28;         % snippet length; must be < beat period
P.detrend       = true;       % linear-detrend each snippet                    (D)
P.noise_k       = 3;          % Greiner: max|snippet| < K * baseline SD -> P2P = 0
P.nboot         = 2000;       % bootstrap draws for the per-channel null       (E)
P.min_ratio     = 2;          % responded: P2P of mean >= MIN_RATIO * null p99
P.alpha_r       = 0.05;       % responded: split-half correlation p < ALPHA_R
P.min_pre_ms    = 100;        % refuse to score a file with less pre-stim data
P.null_pct      = 99;         % percentile of the bootstrap null to gate on
P.snip_mode     = 'full_beat';% 'full_beat' uses the whole beat minus the blank
                              % and adapts to whatever period is resolved;
                              % 'fixed' uses P.snip_ms
P.col_f1        = 3;          % column of carrier 1 in the reduced parameter row
P.col_f2        = 4;          % column of carrier 2
P.quant         = 'auto';     % stimulator period model: 'plus_one' is the
                              % rule this hardware follows (delivered period
                              % = round(fs/f_requested) + 1 samples); 'auto'
                              % tries +1 first and reports any other offset
P.int_tol       = 0.15;       % delivered-interval match tolerance, samples
P.carrier_warn  = 5;          % carrier ratio counted as contaminated (summary only)
P.score_controls= true;       % score no-offset controls instead of skipping them
                              % (see SCORING THE CONTROLS below)
P.only_controls = false;      % true: score ONLY the controls, to add a control
                              % arm to an existing run without redoing the rest
P.seed          = 0;          % fixed so the bootstrap is reproducible



all_responses = [];
count = 0;
n_control = 0;
n_badperiod = 0;
n_undelivered = 0;
n_missing = 0;
control_log = struct('folder',{},'condition',{},'f_requested',{},'interval_samp',{},'note',{});

%% Go through the cases
for ind1 = 1:numel(condition_folders)

    % Load condition variables. acm_read_params handles the two awkward
    % layouts: Apr30 has TEXT contact labels in columns 1-2 (readmatrix can
    % mistake row 1 for a header and shift every row against its .mat file),
    % and Jul11 carries a random sort key, a delivered flag and the original
    % condition index in columns 6-8.
    PT = acm_read_params(C, ind1);
    parameters = PT.par;          % N x 5, [I1 I2 f1 f2 PW]

    carr_hits = zeros(1, numel(P.channel_names));
    carr_max  = zeros(1, numel(P.channel_names));
    n_scored_folder = 0;  n_onset_folder = 0;  n_ctrl_folder = 0;

    % Data path
    data_folder = (data_folders{ind1});
    fprintf("-------------- Condition Number: %s --------------\n", data_folder);

    for ind2 = 1:size(parameters,1)
        %% Load correct file
        if case_number == 1
            fname = sprintf('%s_emg.mat', num2str(ind2));
        else
            fname = sprintf('%s.mat', num2str(ind2));
        end

        filename = fullfile(working_path, data_folder, fname);

        %% Conditions the stimulation software never delivered
        % Jul11 records this explicitly in a flag column: in folder 'a' the
        % six zeros are rows 11, 37, 40, 52, 89 and 108, exactly the six
        % missing .mat files. Reading the flag turns six warnings into a
        % counted, expected outcome.
        if ~PT.delivered(ind2)
            n_undelivered = n_undelivered + 1;
            continue;
        end

        %% Check for existence of file
        if ~isfile(filename)
            warning('missing %s (not flagged undelivered - skip)', fname);
            n_missing = n_missing + 1;
            continue;
        end

        %% Load files
        if case_number == 1
            load(filename, 'time_save', 'emg_raw_data', 'dig_data_save', 'Fs');
            time_vector = time_save;
            raw_data = emg_raw_data;
            ttl = dig_data_save;
            fs = Fs;
            clear time_save emg_raw_data dig_data_save Fs
            
        elseif case_number == 2
            load(filename, 't_chunk', 'raw', 'dig', 'sampling_rate');
            time_vector = t_chunk;
            raw_data = raw;
            ttl = dig;
            fs = sampling_rate;
            clear t_chunk raw dig sampling_rate
            
        elseif case_number == 3
            load(filename, 't_emg', 'emg_data', 'dig_data', 'IntanFS');
            time_vector = t_emg;
            raw_data = emg_data;
            ttl = dig_data;
            fs = IntanFS;
            clear t_emg emg_data dig_data IntanFS
        end

        
        rng(P.seed);

        %% beat timing -- resolve_beat.m must be on the path
        % Not every animal has both stimulation trains on the TTL record:
        %   April30  one row, uniform  32-sample interval  -> 937.50 Hz @ 30 kHz
        %   Dec10    one row, DITHERED 20/21-sample interval -> 967.74 Hz @ 20 kHz
        %   July11   two rows, 31 and 32 samples           -> both carriers
        % resolve_beat handles all three, reports which it used, and warns
        % when the sample rate in the file disagrees with the parameter table.
        Rb = struct('COL_F1', P.col_f1, 'COL_F2', P.col_f2, ...
                    'QUANT', P.quant, 'INT_TOL', P.int_tol);
        Bt = resolve_beat(ttl, raw_data, fs, parameters(ind2,:), Rb);
        for wI = 1:numel(Bt.warnings)
            fprintf('  %s cond %d: %s\n', condition_folders{ind1}, ind2, Bt.warnings{wI});
        end

        %% No-offset control conditions have no beat and must not be scored
        % as failures. The table listing the same frequency twice means both
        % trains deliver the same interval; these are the matched controls.
        if Bt.is_control
            n_control = n_control + 1;  n_ctrl_folder = n_ctrl_folder + 1;
            control_log(n_control) = struct('folder', condition_folders{ind1}, ...
                'condition', ind2, 'f_requested', Bt.f_requested, ...
                'interval_samp', Bt.interval_samp, 'note', 'no-offset control');
            if ~P.score_controls
                fprintf('%s cond %d: NO-OFFSET CONTROL (%.2f, %.2f Hz) - not scored\n', ...
                        condition_folders{ind1}, ind2, Bt.f_requested(1), Bt.f_requested(2));
                continue;
            end
            % SCORING THE CONTROLS. A control has no beat, so there is no
            % "correct" period to fold it at. Fold it at the period its
            % MATCHED ACM conditions use, taken from the first offset row in
            % the same folder at this file's own sample rate. That makes the
            % control a proper null for the ACM test: the identical statistic
            % is computed on data where, by construction, nothing is locked at
            % the beat frequency. The fold phase is arbitrary and recorded as
            % such, which is exactly the expected state - a control's latency
            % should be uniform over the beat, an ACM response's should not.
            Pc = local_control_period(parameters, fs, P);
            if isnan(Pc)
                fprintf('%s cond %d: control, but no offset row in this folder to take a period from (skip)\n', ...
                        condition_folders{ind1}, ind2);
                continue;
            end
            Bt.period_samp   = Pc;
            Bt.period_ms     = Pc/fs*1e3;
            Bt.beat_hz       = fs/Pc;
            Bt.anchor        = Bt.stimStart;
            Bt.beat_idx      = round(Bt.stimStart : Pc : Bt.stimEnd);
            Bt.period_source = 'control_matched_to_folder_acm';
            Bt.phase_source  = 'control_arbitrary';
            Bt.phase_unc_ms  = NaN;
            Bt.ok            = numel(Bt.beat_idx) >= 3;
            if ~Bt.ok
                fprintf('%s cond %d: control too short to fold (skip)\n', ...
                        condition_folders{ind1}, ind2);
                continue;
            end
        elseif P.only_controls
            continue;   % cheap second pass: add a control arm to an existing run
        end

        %% Check for detection of beats
        if ~Bt.ok
            warning('%s: could not resolve beat timing (skip)', fname);
            continue; 
        end
        beat_idx = Bt.beat_idx;  beatPeriod = Bt.period_samp;
        stimStart = Bt.stimStart;  stimEnd = Bt.stimEnd;  fCar = Bt.f_delivered;   % DELIVERED carriers, not the requested pair
        if stimStart < round(P.min_pre_ms*1e-3*fs)
            warning('%s: only %.0f ms pre-stimulus (skip)', fname, stimStart/fs*1e3); continue;
        end

        % Snippet length adapts to the resolved period. A fixed 28 ms window
        % silently overruns the beat when the carriers are further apart, and
        % wastes data when they are closer.
        if strcmpi(P.snip_mode, 'full_beat')
            snip_eff_ms = (floor(beatPeriod) - 1)/fs*1e3;
        else
            snip_eff_ms = min(P.snip_ms, (floor(beatPeriod) - 1)/fs*1e3);
        end
        % SKIP, do not assert. An assert here aborts the whole run at whatever
        % condition is malformed and discards every result already computed,
        % which on this dataset is hours of work. resolve_beat now rejects an
        % implausible period itself, so reaching this point means something it
        % does not cover - record it and move on.
        if snip_eff_ms <= P.blank_ms + 2
            fprintf(['%s cond %d: beat period %.3f ms leaves no snippet after a %.1f ms ' ...
                     'blank (SKIP). measured %s Hz, table %s Hz, params %s\n'], ...
                    condition_folders{ind1}, ind2, beatPeriod/fs*1e3, P.blank_ms, ...
                    mat2str(round(Bt.f_measured,2)), mat2str(round(Bt.f_requested,2)), ...
                    mat2str(round(parameters(ind2,:),2)));
            n_badperiod = n_badperiod + 1;
            continue;
        end

        count = count + 1;
        nCh = size(raw_data,1);
        assert(nCh == numel(P.channel_names), 'v05: %s has %d channels, map lists %d', ...
               fname, nCh, numel(P.channel_names));

        %% Carrier Detection Filtering
        % The carrier low-pass is applied whether or not the trace arrived
        % pre-filtered, because the pre-filtering that exists in this project
        % is order-2 at 500 Hz and does not reject the carriers
        [bLp,aLp] = butter(P.carrier_lp_order, P.carrier_lp/(fs/2), 'low');
        % On the fallback path f_delivered can be NaN; fall back to the measured
        % train, widened to span both carriers (they differ by ~30 Hz).
        if ~all(isfinite(fCar)), fCar = Bt.f_measured(1) + [-50 50]; end
        carBand = [max(min(fCar)-P.carrier_pad, 1), min(max(fCar)+P.carrier_pad, fs/2-1)];
        [bCa,aCa] = butter(4, carBand./(fs/2), 'bandpass');

        wide = zeros(size(raw_data));
        if P.prefiltered
            for ch = 1:nCh, wide(ch,:) = double(raw_data(ch,:)); end
        else
            [bBp,aBp] = butter(P.bp_order, P.bp./(fs/2), 'bandpass');
            w0 = P.notch_line/(fs/2); [bNo,aNo] = iirnotch(w0, w0/P.notch_q);
            for ch = 1:nCh
                wide(ch,:) = filtfilt(bNo, aNo, filtfilt(bBp, aBp, double(raw_data(ch,:))'))';
            end
        end
        clean = zeros(size(wide));            % evoked band, carrier removed
        carrier = zeros(size(wide));          % carrier band, for the QC ratio
        for ch = 1:nCh
            clean(ch,:)   = filtfilt(bLp, aLp, wide(ch,:)')';
            carrier(ch,:) = filtfilt(bCa, aCa, wide(ch,:)')';
        end

        %% Detection of response parameters
        blank = round(P.blank_ms*1e-3*fs);
        snip  = round(snip_eff_ms*1e-3*fs);
        nOns  = min(P.onset_beats, numel(beat_idx));
        onsBeats = beat_idx(1:nOns);                                      % (C)
        ssBeats  = beat_idx(nOns+1:end);
        ssBeats  = ssBeats(ssBeats + snip <= stimEnd);
        preHi    = stimStart - snip - blank - 1;

        emg_struct = struct([]);
        for ch = 1:nCh
            x   = clean(ch,:);
            pre = x(1:stimStart-1);
            sd  = std(pre);
            thr = P.noise_k * sd;

            % carrier contamination: in-band RMS during the train over
            % in-band RMS before it. >~5 means the channel is dominated by
            % stimulus artifact, not EMG.                                 (B)
            cStim = carrier(ch, stimStart+round(0.04*fs) : stimEnd);
            cPre  = carrier(ch, 1:stimStart-1);
            carrier_ratio = rms(cStim) / max(rms(cPre), eps);

            % primary statistic: P2P of the detrended beat-average       (D)
            [obsP2P, obsR, meanSnip] = local_locked(x, ssBeats, blank, snip, P.detrend);
            [onsP2P, ~,     onsSnip] = local_locked(x, onsBeats, blank, snip, P.detrend);

            % Greiner-literal per-beat vector, zeros retained
            ampPerBeat = local_p2p(x, ssBeats, blank, snip, thr, P.detrend);

            % empirical null and reproducibility null                    (E)
            nullP2P = zeros(P.nboot,1); nullR = zeros(P.nboot,1);
            nSS = numel(ssBeats);
            if nSS >= 2 && preHi > 1
                for bI = 1:P.nboot
                    st = randi(preHi, 1, nSS);
                    [nullP2P(bI), nullR(bI)] = local_locked(x, st, blank, snip, P.detrend);
                end
            else
                nullP2P(:) = NaN; nullR(:) = NaN;
            end
            nullHi = local_prctile(nullP2P, P.null_pct);
            p_amp  = (sum(nullP2P >= obsP2P) + 1) / (P.nboot + 1);
            p_r    = (sum(nullR   >= obsR  ) + 1) / (P.nboot + 1);

            emg_struct(ch).channel_name    = P.channel_names{ch};
            emg_struct(ch).p2p_mean        = obsP2P;       % <-- the number SI uses
            emg_struct(ch).amplitude       = ampPerBeat(:);% per-beat P2P, zeros kept
            emg_struct(ch).p2p_sd          = std(ampPerBeat);
            emg_struct(ch).n_beats         = numel(ssBeats);
            emg_struct(ch).onset_p2p_mean  = onsP2P;
            emg_struct(ch).n_onset_beats   = numel(onsBeats);
            emg_struct(ch).splithalf_r     = obsR;
            emg_struct(ch).p_amp           = p_amp;
            emg_struct(ch).p_splithalf     = p_r;
            emg_struct(ch).null_p2p_pct    = nullHi;
            emg_struct(ch).null_p2p_mean   = mean(nullP2P);
            emg_struct(ch).amp_ratio       = obsP2P / max(nullHi, eps);
            emg_struct(ch).baseline_sd     = sd;
            emg_struct(ch).threshold_used  = thr;
            emg_struct(ch).carrier_ratio   = carrier_ratio;
            emg_struct(ch).peak_latency_ms = local_latency(meanSnip, blank, fs);
            emg_struct(ch).mean_snippet    = meanSnip;     % for plot_emg_best_responses
            emg_struct(ch).onset_snippet   = onsSnip;

            % responded: amplitude clears its own empirical null AND the
            % waveform is reproducible across beats. Both are required -
            % carrier residue passes the second alone, drift passes neither
            % once snippets are detrended.
            emg_struct(ch).responded = (obsP2P >= P.min_ratio*nullHi) && (p_r < P.alpha_r);
        end

        %% Save response values
        all_responses(count).emg_stats      = emg_struct;
        all_responses(count).folder         = condition_folders{ind1};
        all_responses(count).conditions     = ind2;
        % FIX: parameters is ALREADY reduced to [I1 I2 f1 f2 PW]. The old
        % (ind2, 3:end) was a leftover from the original script, where
        % `parameters` was the raw table and 3:end stripped two leading
        % columns - here it silently dropped BOTH CURRENTS and saved only
        % [f1 f2 PW]. Everything downstream that reads p(1) as current1 was
        % therefore reading f1, and p(4)/p(5) were out of range.
        all_responses(count).parameters     = parameters(ind2, :);
        all_responses(count).cond_index     = PT.index(ind2);
        if ~isempty(PT.contact)
            all_responses(count).contact    = PT.contact(ind2,:);
        else
            all_responses(count).contact    = strings(1,0);
        end
        all_responses(count).beat_period_ms = beatPeriod/fs*1e3;
        all_responses(count).is_control       = Bt.is_control;
        all_responses(count).carrier_hz       = fCar;
        all_responses(count).carrier_requested= Bt.f_requested;
        all_responses(count).interval_samp    = Bt.interval_samp;
        all_responses(count).quant_offset     = Bt.quant_offset;
        all_responses(count).dithered         = Bt.dithered;
        all_responses(count).carrier_measured = Bt.f_measured;
        all_responses(count).beat_hz          = Bt.beat_hz;
        all_responses(count).n_trains_recorded= Bt.n_trains_recorded;
        all_responses(count).period_source    = Bt.period_source;
        all_responses(count).phase_source     = Bt.phase_source;
        all_responses(count).phase_unc_ms     = Bt.phase_unc_ms;
        all_responses(count).beat_mi          = Bt.mi;
        all_responses(count).beat_warnings    = Bt.warnings;
        all_responses(count).snip_ms_used     = snip_eff_ms;
        all_responses(count).n_beats_total  = numel(beat_idx);
        all_responses(count).n_beats_scored = numel(ssBeats);
        all_responses(count).stim_start_idx = stimStart;
        all_responses(count).stim_end_idx   = stimEnd;
        all_responses(count).fs             = fs;
        all_responses(count).params         = P;

        % A condition whose only response is the onset must not score as
        % anyone's best selectivity.
        if ~any([emg_struct(P.analyse).responded])
            all_responses(count).onset_only = true;  n_onset_folder = n_onset_folder + 1;
            fprintf('%s cond %d: ONSET ONLY - no reproducible steady-state response\n', ...
                    condition_folders{ind1}, ind2);
        else
            all_responses(count).onset_only = false;
        end
        % Carrier contamination is accumulated, not warned per condition.
        % At a 5x threshold it fires on roughly 90% of conditions, so as a
        % per-condition message it buries the warnings that matter. The
        % DISTRIBUTION across muscles is what is diagnostic: a channel that
        % trips on nearly every condition has an electrode problem, not a
        % stimulation-dependent one, and an amplitude criterion it fails may
        % be failing for instrumental reasons.
        carr_hits(P.analyse) = carr_hits(P.analyse) + ...
                               ([emg_struct(P.analyse).carrier_ratio] > P.carrier_warn);
        carr_max(P.analyse)  = max(carr_max(P.analyse), [emg_struct(P.analyse).carrier_ratio]);
        n_scored_folder = n_scored_folder + 1;
        fprintf("Processed Condition: %d/%d\n", ind2, size(parameters,1));
    end

    % ---- per-folder summary: the numbers worth reading -------------------
    fprintf('\n--- %s: %d scored, %d onset-only (%.0f%%), %d no-offset controls\n', ...
            condition_folders{ind1}, n_scored_folder, n_onset_folder, ...
            100*n_onset_folder/max(n_scored_folder,1), n_ctrl_folder);
    fprintf('    carrier ratio above %gx, as %% of scored conditions:\n      ', P.carrier_warn);
    [~, ord] = sort(carr_hits(P.analyse), 'descend');
    an = P.analyse(ord);
    for k = 1:numel(an)
        fprintf('%s %.0f%% (max %.0fx)   ', P.channel_names{an(k)}, ...
                100*carr_hits(an(k))/max(n_scored_folder,1), carr_max(an(k)));
        if mod(k,4) == 0, fprintf('\n      '); end
    end
    fprintf('\n');

end
if P.only_controls
    savefile = sprintf("%s_controls.mat", case_name);
else
    savefile = sprintf("%s_responses.mat", case_name);
end
save(savefile, 'all_responses', '-v7.3');

%% Run Summary
% control_log lists every no-offset control encountered, so the matched
% controls can be located without re-walking the folders.
fprintf('\n%d no-offset control conditions encountered\n', n_control);
fprintf('%d conditions flagged undelivered by the stimulation software\n', n_undelivered);
if n_missing > 0
    fprintf('%d .mat files missing WITHOUT an undelivered flag - investigate\n', n_missing);
end
if n_badperiod > 0
    fprintf(['%d conditions SKIPPED for an unusable beat period. Each printed its\n' ...
             'measured and table frequencies above - if the table values are not\n' ...
             'carrier frequencies for those rows, P.col_f1/P.col_f2 are pointing at\n' ...
             'the wrong columns for this case.\n'], n_badperiod);
end

%% Local Helper Functions
function [p2p, r, meanSnip] = local_locked(x, starts, blank, snip, doDetrend)
% P2P and odd/even split-half correlation of the beat-AVERAGED snippet.  (D,E)
p2p = NaN; r = NaN; meanSnip = [];
L = snip - blank + 1;
ep = []; n = 0;
for k = 1:numel(starts)
    a = starts(k) + blank; b = a + L - 1;
    if b > numel(x) || a < 1, continue; end
    s = x(a:b);
    if doDetrend, s = detrend(s(:)', 'linear'); else, s = s(:)' - mean(s); end
    n = n + 1; ep(n,:) = s;                                             %#ok<AGROW>
end
if n == 0, return; end
meanSnip = mean(ep, 1);
p2p = max(meanSnip) - min(meanSnip);
if n >= 4
    a = mean(ep(1:2:end,:), 1); b = mean(ep(2:2:end,:), 1);
    c = corrcoef(a, b); r = c(1,2);
end
end

function v = local_p2p(x, starts, blank, snip, thr, doDetrend)
% Greiner-literal per-snippet P2P: sub-threshold snippets contribute ZERO.
L = snip - blank + 1;
v = []; n = 0;
for k = 1:numel(starts)
    a = starts(k) + blank; b = a + L - 1;
    if b > numel(x) || a < 1, continue; end
    s = x(a:b);
    if doDetrend, s = detrend(s(:)', 'linear'); end
    n = n + 1;
    if max(abs(s)) < thr, v(n) = 0; else, v(n) = max(s) - min(s); end   %#ok<AGROW>
end
end

function lat_ms = local_latency(meanSnip, blank, fs)
lat_ms = NaN;
if isempty(meanSnip), return; end
[~, k] = max(abs(meanSnip));
lat_ms = (k - 1 + blank)/fs*1e3;
end

function p = local_prctile(x, q)
x = sort(x(:)); x = x(~isnan(x)); n = numel(x);
if n == 0, p = NaN; return; end
if n == 1, p = x; return; end
pos = q/100*n + 0.5;
if pos <= 1, p = x(1); elseif pos >= n, p = x(n);
else, lo = floor(pos); p = x(lo) + (pos-lo)*(x(lo+1)-x(lo)); end
end



function Pc = local_control_period(parameters, fs, P)
% Beat period of this folder's OFFSET conditions, at this file's sample rate,
% under the round(fs/f)+1 stimulator rule. Used to fold the no-offset
% controls so the two arms get the identical statistic.
Pc = NaN;
for r = 1:size(parameters,1)
    f1 = parameters(r, P.col_f1); f2 = parameters(r, P.col_f2);
    if ~isfinite(f1) || ~isfinite(f2) || f1 == f2, continue; end
    i1 = round(fs/f1) + 1; i2 = round(fs/f2) + 1;
    if i1 == i2, continue; end
    Pc = double(lcm(int64(i1), int64(i2)));
    return
end
end
