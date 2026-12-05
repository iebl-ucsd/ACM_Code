function Bt = resolve_beat(dig, emg, Fs, paramRow, R)
%RESOLVE_BEAT  Beat period, phase and provenance for an ACM condition.
%
% ---------------------------------------------------------------------------
% THE STIMULATOR DELIVERS round(Fs/f) + 1 SAMPLES PER PERIOD
% ---------------------------------------------------------------------------
% The requested frequency in the parameter table is NOT the frequency that
% was delivered, and the discrepancy is not noise - it is a fixed one-sample
% offset in the period, the signature of an off-by-one in a countdown timer.
% Verified against the Step 3_a2 log and the two-row July11 file:
%
%   requested 1000.00 Hz -> 30 + 1 = 31 samples -> 967.74 Hz delivered
%   requested  967.74 Hz -> 31 + 1 = 32 samples -> 937.50 Hz delivered
%
%   cond 1 table (1000, 1000)    measured 967.67   predicted 967.74   OK
%   cond 2 table (967.74, 1000)  measured 937.50   predicted 937.50   OK
%   cond 4 table (1000, 1000)    measured 967.74   predicted 967.74   OK
%   cond 6 table (967.74, 1000)  measured 937.47   predicted 937.50   OK
%   July11 two rows, 31 and 32 samples: lcm = 992, matching the TTL anchor
%
% Three consequences, each of which was getting the previous version wrong:
%
%  1. Matching the recorded train to a table column must compare DELIVERED
%     intervals, not requested frequencies. Comparing raw hertz is what
%     produced "measured 937.50 Hz matches neither table value (967.74,
%     1000.00)" - the measurement was correct and so was the table; the
%     model in between was missing.
%
%  2. The unrecorded train's interval follows from the same rule, so the
%     beat period is exact arithmetic - lcm of two integers - and the
%     carrier envelope is NOT needed to find it. For cond 2 and 6 the true
%     period is lcm(32,31) = 992 samples = 33.07 ms. The envelope-arbitrated
%     values of 420 and 620 samples in the previous run were both wrong, and
%     a fold at the wrong period is why every condition came back
%     ONSET ONLY: nothing can be reproducible across beats that are not
%     beats.
%
%  3. When the table lists the SAME frequency twice, both trains deliver the
%     same interval and there is no beat at all. Those are the matched
%     no-offset CONTROL conditions, not failures. cond 1 and cond 4 above
%     are controls. They are reported as such and excluded from beat
%     scoring rather than being forced onto an invented beat period.
%
% The carrier-band envelope is still used, but only for what it is good for:
% the beat PHASE when just one train was recorded, and a confidence number.
% It is never used to choose the period when the quantisation model applies.
%
% ---------------------------------------------------------------------------
% TTL RECORDS PRESENT IN THIS DATASET
% ---------------------------------------------------------------------------
%   April30  ONE row, uniform 32-sample interval      -> 937.50 Hz at 30 kHz
%   Dec10    ONE row, DITHERED 20/21-sample interval  -> 967.74 Hz at 20 kHz
%   July11   TWO rows, 31 and 32 samples              -> both carriers
%
% A dithered train means the controller produced a non-integer mean period,
% which the +1 rule does not describe; those conditions fall back to the
% envelope path and are flagged. Note also that the sample rate is not
% constant across animals: read Fs from each file. At 30 kHz the Dec10 train
% reads as 1451.6 Hz, which is no carrier in this study, and resolve_beat
% warns when another sample rate would reconcile the measurement with the
% table.
%
% ---------------------------------------------------------------------------
% COST OF A MISSING TRAIN
% ---------------------------------------------------------------------------
% Measured by discarding July11's second row and re-deriving the phase from
% the envelope: amplitude and reproducibility survive (LTA 25.9 -> 26.8 uV,
% RVL 15.6 -> 15.8 uV, split-half r within 0.04) but LATENCY shifts by about
% 1.8 ms. Treat single-TTL latency as +/-2 ms and do not compare it with a
% two-TTL latency without saying so. phase_unc_ms carries this.
%
% INPUTS
%   dig       nRows x nSamples digital record (1 or 2 usable rows)
%   emg       nCh x nSamples, for the envelope. May be [] with two TTL rows.
%   Fs        sampling rate, Hz. READ IT FROM THE FILE.
%   paramRow  the condition's reduced parameter row
%   R         options (all optional):
%             R.COL_F1, R.COL_F2   frequency columns in paramRow     (3, 4)
%             R.QUANT              'plus_one' | 'round' | 'auto'  ('auto')
%             R.INT_TOL            delivered-interval match, samples  (0.15)
%             R.CARRIER_PAD        carrier band half-width, Hz        (200)
%             R.ENV_LP             envelope low-pass, Hz              (120)
%             R.MI_MIN             MI below which phase is untrusted  (0.20)
%
% OUTPUT  Bt. Check Bt.ok before scoring; Bt.is_control marks a no-offset
%         control, which is a valid condition that simply has no beat.

if nargin < 5, R = struct(); end
R = local_default(R,'COL_F1',3);      R = local_default(R,'COL_F2',4);
R = local_default(R,'QUANT','auto');  R = local_default(R,'INT_TOL',0.15);
R = local_default(R,'CARRIER_PAD',200); R = local_default(R,'ENV_LP',120);
R = local_default(R,'MI_MIN',0.20);
R = local_default(R,'BEAT_HZ_MIN',0.5);    % physical plausibility band for a beat
R = local_default(R,'BEAT_HZ_MAX',200);
R = local_default(R,'MIN_BEAT_RATIO',4);   % beat period / carrier interval
R = local_default(R,'STIM_FS',[]);         % stimulation clock, if it differs
R = local_default(R,'STIM_FS_TRY',[30000 20000 25000 40000]);  % candidates to probe
R = local_default(R,'SPEC_PARTNER',true);  % find the unrecorded carrier in the EMG

Bt = struct('ok',false,'is_control',false,'period_samp',NaN,'period_ms',NaN, ...
            'beat_hz',NaN,'anchor',NaN,'beat_idx',[],'stimStart',NaN,'stimEnd',NaN, ...
            'f_measured',[],'f_delivered',[NaN NaN],'f_requested',[NaN NaN], ...
            'interval_samp',[NaN NaN],'quant_offset',NaN,'period_source','none', ...
            'phase_source','none','phase_unc_ms',NaN,'mi',NaN, ...
            'n_trains_recorded',0,'dithered',false,'warnings',{{}});

%% ---- 1. realised rate of every recorded train -----------------------------
rise = {}; fRec = []; iRec = []; dith = false;
for r = 1:size(dig,1)
    t = find(diff(dig(r,:) == 1) == 1) + 1;
    if numel(t) < 3, continue; end
    rise{end+1} = t;                                                  %#ok<AGROW>
    % least-squares slope of pulse time against pulse index. Exact for a
    % dithered train, where median(diff) returns an integer and is wrong.
    c = polyfit((0:numel(t)-1)', t(:), 1);
    iRec(end+1) = c(1);                                               %#ok<AGROW>
    fRec(end+1) = Fs/c(1);                                            %#ok<AGROW>
    if abs(c(1) - round(c(1))) > R.INT_TOL, dith = true; end
end
if isempty(rise), Bt.warnings{end+1} = 'no usable digital train'; return; end

% ---- STIMULATION CLOCK vs RECORDING CLOCK --------------------------------
% A pulse train generated on one clock and recorded on another has
% non-integer intervals in the recording, which looks exactly like dithering
% and is not. Dec10 recorded at 20 kHz while the stimulator ran at 30 kHz:
% every measured interval there is 20.667 or 21.333 samples, which is 31.000
% and 32.000 samples at 30 kHz - the same integer periods, and the same
% delivered carriers (967.74 and 937.50 Hz), as every other animal.
% Calling that 'dithered' sends the resolver down the fallback path and the
% beat comes back as one carrier interval.
stimFs = R.STIM_FS;
if isempty(stimFs)
    stimFs = Fs;
    if dith
        for cand = R.STIM_FS_TRY
            k = iRec * cand / Fs;
            if all(abs(k - round(k)) < R.INT_TOL)
                stimFs = cand;
                Bt.warnings{end+1} = sprintf(['intervals are non-integer at the %g Hz ' ...
                    'recording clock but exactly integer at %g Hz - treating %g Hz as the ' ...
                    'STIMULATION clock, not as dither'], Fs, cand, cand);
                dith = false;
                break
            end
        end
    end
end
Bt.stim_fs = stimFs;
iStim = iRec * stimFs / Fs;        % intervals in STIMULATION-clock samples
Bt.interval_stim = iStim;
Bt.dithered = dith;
Bt.n_trains_recorded = numel(rise);
Bt.f_measured = fRec;  Bt.dithered = dith;
Bt.stimStart  = min(cellfun(@(t) t(1),   rise));
Bt.stimEnd    = max(cellfun(@(t) t(end), rise));

fTab = [NaN NaN];
if ~isempty(paramRow) && numel(paramRow) >= max(R.COL_F1,R.COL_F2)
    fTab = [paramRow(R.COL_F1), paramRow(R.COL_F2)];
end
fTab(~isfinite(fTab) | fTab <= 0) = NaN;   % a 0 in a frequency column is missing,
                                            % not a frequency - Dec10 Step 3 reads (0,0)
Bt.f_requested = fTab;

%% ---- 2. sample-rate sanity ----------------------------------------------
if all(isfinite(fTab)) && ~dith
    for altFs = [20000 30000 25000 40000]
        if altFs == Fs, continue; end
        okNow = any(arrayfun(@(ft) any(abs(local_predict(ft,Fs,0:1) - fRec(1)) < 1), fTab));
        okAlt = any(arrayfun(@(ft) any(abs(local_predict(ft,altFs,0:1) - fRec(1)*altFs/Fs) < 1), fTab));
        if okAlt && ~okNow
            Bt.warnings{end+1} = sprintf(['measured %.2f Hz is reconciled with the table at ' ...
                'Fs = %g, not the %g in the file - check the sample rate'], fRec(1), altFs, Fs);
        end
    end
end

%% ---- 3. delivered intervals ---------------------------------------------
if numel(rise) >= 2
    % ---------- both trains recorded: measurement only, no model ----------
    i1 = iStim(1); i2 = iStim(2);     % stimulation-clock samples
    Bt.interval_samp = [i1 i2];
    Bt.f_delivered   = [stimFs/i1, stimFs/i2];
    if abs(i1 - i2) < R.INT_TOL
        Bt.is_control = true;
        Bt.warnings{end+1} = sprintf('both trains at %.3f samples: no-offset control, no beat', i1);
        return;
    end
    % Both rows must be CARRIER trains: nearly equal rates. A row carrying a
    % trial or session marker passes the >=3-pulse test but has a wildly
    % different rate, and differencing it against a carrier yields a
    % one-carrier-interval "beat".
    if max(i1,i2)/min(i1,i2) > 1.5
        Bt.warnings{end+1} = sprintf(['digital rows differ too much to be two carriers ' ...
            '(%.2f and %.2f Hz) - row 2 may not be a stimulation train'], ...
            Bt.f_delivered(1), Bt.f_delivered(2));
        Bt.ok = false; return;
    end
    % Envelope period, p*q/|p-q| - NOT lcm(p,q). The two agree only when the
    % periods differ by exactly one sample. Apr30 also used a 1000/937 Hz
    % requested pair, delivered as 31 and 33 samples, where the envelope
    % recurs every 31*33/2 = 511.5 samples (58.65 Hz) while lcm(31,33) = 1023
    % is twice that - folding at the lcm would halve the beat count and
    % average alternate beats together.
    Pb = local_envelope_period(i1, i2, Fs, Bt.f_delivered) * Fs/stimFs;
    t1 = rise{1}; t2 = rise{2}; off = zeros(numel(t1),1);
    for k = 1:numel(t1), off(k) = min(abs(t2 - t1(k))); end
    [~,kA] = min(off);
    Bt.anchor = t1(kA);
    Bt.period_source = 'two_ttl_measured';
    Bt.phase_source  = 'two_ttl';
    Bt.phase_unc_ms  = 0;
else
    % ---------- one train recorded: quantisation model --------------------
    if ~all(isfinite(fTab))
        Bt.warnings{end+1} = 'single TTL and no frequency columns in the parameter row'; return;
    end
    i1 = iStim(1);
    % which quantisation offset explains the measurement?
    switch lower(R.QUANT)
        case 'plus_one', offs = 1;
        case 'round',    offs = 0;
        otherwise,       offs = [1 0 2 -1];   % 'auto', +1 first: it is the
    end                                       % rule this hardware follows
    best = []; 
    for k = offs
        for w = 1:2
            pred = round(stimFs/fTab(w)) + k;
            if abs(pred - i1) < max(R.INT_TOL, 0.5)
                best = struct('k',k,'which',w,'pred',pred); break;
            end
        end
        if ~isempty(best), break; end
    end
    if isempty(best)
        Bt.warnings{end+1} = sprintf(['measured %.3f stim-clock samples (%.2f Hz) matches no ' ...
            'table entry (%s Hz) under any quantisation offset'], i1, stimFs/i1, mat2str(fTab,6));
        % THE PARAMETER TABLE IS NOT THE ONLY SOURCE. Both carriers are
        % present in the recording as stimulus artifact, so the unrecorded
        % one can be measured directly from the carrier-band spectrum. This
        % is the better fallback: it needs no table at all, and it is the
        % only route when the frequency columns read 0, as Dec10 Step 3 does.
        fPartner = NaN;
        if R.SPEC_PARTNER
            fPartner = local_partner_from_spectrum(emg, Fs, stimFs/i1, Bt.stimStart, Bt.stimEnd, R);
        end
        if isfinite(fPartner)
            iOther = round(stimFs/fPartner);        % hardware uses integer stim periods
            Bt.interval_samp = [i1 iOther];
            Bt.f_delivered   = [stimFs/i1, stimFs/iOther];
            Bt.quant_offset  = NaN;
            Pb = local_envelope_period(i1, iOther, Fs, Bt.f_delivered) * Fs/stimFs;
            Bt.period_source = 'spectral_partner_carrier';
            Bt.warnings{end+1} = sprintf(['second carrier measured from the EMG spectrum at ' ...
                '%.2f Hz (%d stim samples); beat %.2f Hz'], stimFs/iOther, iOther, ...
                abs(Bt.f_delivered(1)-Bt.f_delivered(2)));
        elseif isfinite(fTab(2))
            iOther = stimFs/fTab(2); Bt.quant_offset = NaN;
            Pb = Fs/max(abs(stimFs/i1 - fTab(2)), eps);
            Bt.period_source = 'fallback_requested_freq';
        else
            Bt.warnings{end+1} = ['no usable table entry and no second carrier found in the ' ...
                'EMG spectrum - cannot resolve the beat'];
            return
        end
    else
        Bt.quant_offset = best.k;
        % The recorded train is column COL_F1 in every condition checked
        % against the Step 3_a2 log (rows 1, 2 and 4). If it ever matches
        % column 2 instead, the TTL was wired to the other contact for that
        % session and the carrier-to-contact assignment in any figure built
        % from it needs checking - Fig 2B treats that assignment as a
        % deliberate variable.
        if best.which ~= 1
            Bt.warnings{end+1} = sprintf(['the recorded TTL matches f2 (%.2f Hz), not f1 ' ...
                '(%.2f Hz): check which contact the sync is wired to'], ...
                fTab(2), fTab(1));
        end
        iOther = round(stimFs/fTab(3-best.which)) + best.k;
        Bt.interval_samp = [i1 iOther];
        Bt.f_delivered   = [stimFs/i1, stimFs/iOther];
        if abs(round(i1) - iOther) < R.INT_TOL
            Bt.is_control = true;
            Bt.warnings{end+1} = sprintf(['table (%.2f, %.2f Hz) both deliver %d samples: ' ...
                'no-offset control, no beat'], fTab(1), fTab(2), iOther);
            return;
        end
        Pb = local_envelope_period(i1, iOther, Fs, Bt.f_delivered) * Fs/stimFs;
        Bt.period_source = 'one_ttl_quantisation_model';
        % Intended beat vs delivered beat. These are NOT the same number and
        % the difference is reportable: with a requested pair of 1000 and
        % 967.74 Hz the intended beat is 32.26 Hz (31.00 ms) but the
        % delivered pair is 967.74 and 937.50 Hz, giving 30.24 Hz (33.07 ms).
        Bt.beat_hz_intended = abs(fTab(1) - fTab(2));
        bDel = abs(Bt.f_delivered(1) - Bt.f_delivered(2));
        if Bt.beat_hz_intended > 0 && abs(bDel - Bt.beat_hz_intended)/Bt.beat_hz_intended > 0.02
            Bt.warnings{end+1} = sprintf(['beat delivered at %.2f Hz, not the %.2f Hz the ' ...
                'parameter table implies - report the delivered value'], bDel, Bt.beat_hz_intended);
        end
        if best.k ~= 1
            Bt.warnings{end+1} = sprintf(['quantisation offset %+d, not the usual +1 - ' ...
                'check this condition'], best.k);
        end
    end

    % phase from the carrier-band envelope, probed at the resolved period
    [envPool, miCh] = local_pool_envelope(emg, Fs, Bt.stimStart, Bt.stimEnd, Bt.f_delivered, Pb, R);
    if isempty(envPool)
        Bt.anchor = Bt.stimStart;
        Bt.phase_source = 'assumed_stim_start'; Bt.phase_unc_ms = NaN;
        Bt.warnings{end+1} = 'no carrier-band signal for the phase: anchored on stimulation onset';
    else
        [phOff, mi] = local_demod(envPool, Bt.stimStart, Bt.stimEnd, Pb);
        Bt.anchor = Bt.stimStart + phOff;  Bt.mi = mi;  Bt.mi_per_channel = miCh;
        Bt.phase_source = 'carrier_envelope'; Bt.phase_unc_ms = 2.0;
        if mi < R.MI_MIN
            Bt.phase_source = 'carrier_envelope_weak';
            Bt.warnings{end+1} = sprintf(['carrier modulation index %.2f: phase is unreliable, ' ...
                'do not report latency for this condition'], mi);
        end
    end
end

%% ---- 4. physical plausibility of the period ------------------------------
% A beat is the slow envelope of two nearly equal carriers, so its period
% MUST be many carrier intervals long. Without this guard a frequency column
% that reads 0 - or a second digital row that is not a carrier train at all -
% makes |f1 - f2| about one carrier frequency, and the "beat period" comes
% back as a single carrier interval: 31 samples at 30 kHz, 20.67 at 20 kHz,
% both 1.03 ms. That then fails far downstream, in the snippet-length assert,
% with no indication of where the bad number came from.
ivMax = max(abs(Bt.interval_samp(isfinite(Bt.interval_samp))));
if isempty(ivMax), ivMax = Fs/max(Bt.f_measured); end
beatHz = Fs/Pb;
if ~isfinite(Pb) || Pb <= 0
    Bt.warnings{end+1} = 'beat period did not resolve to a finite positive value';
    Bt.ok = false; return;
end
if beatHz < R.BEAT_HZ_MIN || beatHz > R.BEAT_HZ_MAX
    Bt.warnings{end+1} = sprintf(['implausible beat %.2f Hz (period %.3f ms) - outside ' ...
        '%.3g-%.3g Hz. measured %s Hz, table %s Hz. Check that the frequency columns ' ...
        '(COL_F1=%d, COL_F2=%d) really hold CARRIER frequencies: a 0 or an offset ' ...
        'value in one of them produces exactly this.'], beatHz, Pb/Fs*1e3, ...
        R.BEAT_HZ_MIN, R.BEAT_HZ_MAX, mat2str(round(Bt.f_measured,2)), ...
        mat2str(round(fTab,2)), R.COL_F1, R.COL_F2);
    Bt.ok = false; return;
end
if Pb < R.MIN_BEAT_RATIO*ivMax
    Bt.warnings{end+1} = sprintf(['beat period %.1f samples is only %.1fx the carrier ' ...
        'interval %.1f - a beat must be many carrier periods long. measured %s Hz, ' ...
        'table %s Hz.'], Pb, Pb/ivMax, ivMax, mat2str(round(Bt.f_measured,2)), ...
        mat2str(round(fTab,2)));
    Bt.ok = false; return;
end

%% ---- 5. beat grid --------------------------------------------------------
first = Bt.anchor - Pb*floor((Bt.anchor - Bt.stimStart)/Pb);
Bt.beat_idx    = round(first : Pb : Bt.stimEnd);
Bt.period_samp = Pb;  Bt.period_ms = Pb/Fs*1e3;  Bt.beat_hz = Fs/Pb;
Bt.ok = numel(Bt.beat_idx) >= 3;
if ~Bt.ok
    Bt.warnings{end+1} = sprintf('only %d beats in the train (period %.1f ms)', ...
                                 numel(Bt.beat_idx), Bt.period_ms);
end
end

%% ===========================================================================
function fP = local_partner_from_spectrum(emg, Fs, fMeas, s0, s1, R)
% Locate the second carrier directly in the recording. Both trains appear as
% stimulus artifact, so the carrier band holds two lines about 30 Hz apart.
% A 250-pulse train is ~260 ms, giving ~4 Hz native resolution; zero-padding
% and a parabolic peak fit resolve the separation to well under 1 Hz, which
% is ample to choose between candidate integer stim periods.
fP = NaN;
if isempty(emg) || ~isfinite(fMeas) || s1 <= s0, return; end
seg = double(emg(:, s0:s1));
n = size(seg,2);
if n < round(0.05*Fs), return; end
w = hann(n)';
nfft = 2^nextpow2(n*8);
P = zeros(1, floor(nfft/2)+1);
for ch = 1:size(seg,1)
    x = seg(ch,:) - mean(seg(ch,:));
    X = abs(fft(x.*w, nfft)).^2;
    P = P + X(1:floor(nfft/2)+1);
end
fax = (0:floor(nfft/2)) * Fs / nfft;
band = fax > fMeas - R.CARRIER_PAD & fax < fMeas + R.CARRIER_PAD & fax < Fs/2;
if ~any(band), return; end
fb = fax(band); Pb_ = P(band);
[pk, loc] = findpeaks(Pb_, 'SortStr','descend', 'NPeaks', 6);
if numel(loc) < 2, return; end
fpk = fb(loc);
% the peak nearest the measured carrier is the recorded train; the partner is
% the next strongest peak separated from it by more than 5 Hz
[~, kSelf] = min(abs(fpk - fMeas));
cand = find(abs(fpk - fpk(kSelf)) > 5);
if isempty(cand), return; end
fP = fpk(cand(1));
% refine by parabolic interpolation on the log spectrum
j = loc(cand(1));
if j > 1 && j < numel(Pb_)
    y1 = log(Pb_(j-1)+eps); y2 = log(Pb_(j)+eps); y3 = log(Pb_(j+1)+eps);
    d = 0.5*(y1-y3)/max(y1-2*y2+y3, eps);
    if abs(d) < 1, fP = fP + d*(fb(2)-fb(1)); end
end
end

function Pb = local_envelope_period(i1, i2, Fs, fDel)
% Period of the amplitude envelope of two pulse trains of period i1, i2.
% For integer periods this is i1*i2/|i1-i2|; it equals lcm(i1,i2) only when
% the periods differ by one sample, which is the common case here but not
% the only one.
if abs(i1-round(i1)) < 1e-6 && abs(i2-round(i2)) < 1e-6 && round(i1) ~= round(i2)
    Pb = round(i1)*round(i2)/abs(round(i1)-round(i2));
else
    Pb = Fs/abs(fDel(1) - fDel(2));
end
end

function f = local_predict(fReq, Fs, offs)
f = Fs ./ (round(Fs./fReq) + offs);
end

function [pool, miCh] = local_pool_envelope(emg, Fs, s0, s1, fCar, Pb, R)
% Carrier-band amplitude envelope, pooled over channels weighted by how much
% carrier power they actually carry. The stimulus artifact is amplitude-
% modulated at the beat frequency by construction, so channels the analysis
% otherwise discards are the best available timing reference.
% NOTE: weighting is by carrier POWER, not by modulation index. Gating on MI
% was what produced "no channel carried enough carrier modulation" when the
% probe period was wrong - a circular failure, since a wrong period gives a
% low MI on every channel.
pool = []; miCh = [];
if isempty(emg) || ~all(isfinite(fCar)), return; end
lo = max(min(fCar) - R.CARRIER_PAD, 1);
hi = min(max(fCar) + R.CARRIER_PAD, Fs/2 - 1);
if hi <= lo, return; end
[bC,aC] = butter(4, [lo hi]./(Fs/2), 'bandpass');
[bE,aE] = butter(2, R.ENV_LP/(Fs/2), 'low');
nCh = size(emg,1); miCh = zeros(nCh,1); w = zeros(nCh,1);
E = zeros(nCh, size(emg,2));
for ch = 1:nCh
    c = filtfilt(bC, aC, double(emg(ch,:))')';
    E(ch,:) = filtfilt(bE, aE, abs(hilbert(c))')';
    w(ch)   = rms(c(s0:s1));                      % carrier power during stim
    [~, miCh(ch)] = local_demod(E(ch,:), s0, s1, Pb);
end
if ~any(w > 0), return; end
w = w / max(w);
pool = zeros(1, size(emg,2));
for ch = 1:nCh
    sd = std(E(ch, s0:s1));
    if sd > 0 && w(ch) > 0.05, pool = pool + E(ch,:)/sd*w(ch); end
end
end

function [offset, mi] = local_demod(e, s0, s1, P)
seg = e(s0:s1); seg = seg(:)' - mean(seg);
n = 0:numel(seg)-1;
z = sum(seg .* exp(-2i*pi*n/P));
den = sum(abs(seg));
mi = 0; if den > 0, mi = abs(z)/den; end
offset = mod(-angle(z)/(2*pi), 1) * P;
end

function R = local_default(R, f, v)
if ~isfield(R, f) || isempty(R.(f)), R.(f) = v; end
end
