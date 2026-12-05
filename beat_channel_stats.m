function S = beat_channel_stats(x, carr, ssBeats, onsBeats, G, P, chName)
%BEAT_CHANNEL_STATS  All beat-locked statistics for one channel.
%
% Extracted verbatim from emg_params_calc_v08 so that the extraction and any
% re-analysis compute the IDENTICAL quantities. Two scripts holding their own
% copy of this arithmetic is the defect that has already produced three
% silent failures in this pipeline; there is now one copy.
%
%   x        1 x N, carrier-suppressed EMG for this channel
%   carr     1 x N, carrier-band signal for the contamination ratio
%   ssBeats  steady-state beat onsets (sample indices)
%   onsBeats onset-epoch beat onsets
%   G        geometry: .blank .snip .preHi .stimStart .stimEnd .fs
%   P        parameters: .detrend .noise_k .nboot .null_pct .min_ratio .alpha_r
%                        .min_supra_beats .supra_pct
%   chName   channel name string
%
% THE BOOTSTRAP IS VECTORISED here, where emg_params_calc_v08 looped. The
% statistic is unchanged; the draws are different random numbers, so
% bootstrap p-values differ in their last digits between a looped and a
% vectorised run. That is inherent to redrawing and not a change of method.

% Count gate. A muscle must show at least P.min_supra_beats individual
% steady-state beats whose OWN peak-to-peak exceeds the P.supra_pct
% percentile of the SINGLE-EPOCH null. This reinstates the
% `numel(amp) > 3` gate of the original SI script, which existed to stop one
% large excursion from carrying a beat-average, but against a calibrated
% null instead of a fixed threshold. Defaults are applied here so that a P
% struct saved by an earlier run still works.
if ~isfield(P, 'min_supra_beats'), P.min_supra_beats = 4;  end
if ~isfield(P, 'supra_pct'),       P.supra_pct       = 99; end

L = G.snip - G.blank + 1;

pre = x(1:G.stimStart-1);
sd  = std(pre);
thr = P.noise_k * sd;

cStim = carr(G.stimStart + round(0.04*G.fs) : G.stimEnd);
cPre  = carr(1:G.stimStart-1);
carrier_ratio = rms(cStim) / max(rms(cPre), eps);

[obsP2P, obsR, meanSnip] = local_locked(x, ssBeats,  G.blank, L, P.detrend);
[onsP2P, ~,     onsSnip] = local_locked(x, onsBeats, G.blank, L, P.detrend);
[ampPerBeat, rawPerBeat] = local_p2p(x, ssBeats, G.blank, L, thr, P.detrend);

nSS = numel(ssBeats);
if nSS >= 2 && G.preHi > 1
    [nullP2P, nullR, nullSingle] = local_boot(x, nSS, L, G.blank, G.preHi, P);
else
    nullP2P = nan(P.nboot,1); nullR = nan(P.nboot,1); nullSingle = NaN;
end
nullHi = local_prctile(nullP2P, P.null_pct);
% CRITICAL: the per-beat gate must use the SINGLE-EPOCH null, not nullHi.
% nullHi is the null for an average of nSS epochs and is smaller by roughly
% sqrt(nSS); using it per beat would pass almost every beat of pure noise.
supraHi = local_prctile(nullSingle, P.supra_pct);
n_supra = sum(rawPerBeat > supraHi);
p_amp  = (sum(nullP2P >= obsP2P) + 1) / (P.nboot + 1);
p_r    = (sum(nullR   >= obsR  ) + 1) / (P.nboot + 1);

S.channel_name    = chName;
S.p2p_mean        = obsP2P;
S.amplitude       = ampPerBeat(:);
S.p2p_sd          = std(ampPerBeat);
S.n_beats         = nSS;
S.onset_p2p_mean  = onsP2P;
S.n_onset_beats   = numel(onsBeats);
S.splithalf_r     = obsR;
S.p_amp           = p_amp;
S.p_splithalf     = p_r;
S.null_p2p_pct    = nullHi;
S.null_p2p_mean   = mean(nullP2P, 'omitnan');
S.amp_ratio       = obsP2P / max(nullHi, eps);
S.baseline_sd     = sd;
S.threshold_used  = thr;
S.carrier_ratio   = carrier_ratio;
S.peak_latency_ms = local_latency(meanSnip, G.blank, G.fs);
S.mean_snippet    = meanSnip;
S.onset_snippet   = onsSnip;
S.null_single_pct = supraHi;
S.n_supra         = n_supra;
S.frac_supra      = n_supra / max(nSS, 1);
S.min_supra_req   = P.min_supra_beats;
% true when the condition has too few steady-state beats for the gate to be
% satisfiable at all - a short recording, not an absent response
S.gate_unsatisfiable = nSS < P.min_supra_beats;
S.responded       = (obsP2P >= P.min_ratio*nullHi) && (p_r < P.alpha_r) ...
                    && (n_supra >= P.min_supra_beats);
end

%% ---------------------------------------------------------------------
function [p2p, r, meanSnip] = local_locked(x, starts, blank, L, doDetrend)
p2p = NaN; r = NaN; meanSnip = [];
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

function [v, raw] = local_p2p(x, starts, blank, L, thr, doDetrend)
% v   : per-beat p2p with sub-threshold beats set to 0 (legacy `amplitude`)
% raw : per-beat p2p with no thresholding, for the calibrated count gate
v = []; raw = []; n = 0;
for k = 1:numel(starts)
    a = starts(k) + blank; b = a + L - 1;
    if b > numel(x) || a < 1, continue; end
    s = x(a:b);
    if doDetrend, s = detrend(s(:)', 'linear'); end
    n = n + 1;
    raw(n) = max(s) - min(s);                                          %#ok<AGROW>
    if max(abs(s)) < thr, v(n) = 0; else, v(n) = raw(n); end           %#ok<AGROW>
end
end

function [nullP2P, nullR, nullSingle] = local_boot(x, nSS, L, blank, preHi, P)
% Same null as the looped version - P.nboot draws of nSS randomly placed,
% response-free pre-stimulus epochs - built as whole matrices instead of one
% draw at a time. Chunked so the index matrix stays modest in memory.
nullP2P = zeros(P.nboot,1); nullR = zeros(P.nboot,1);
nullSingle = zeros(P.nboot*nSS, 1); nsDone = 0;   % un-averaged epoch p2p
chunk = max(1, floor(2e6 / max(nSS*L, 1)));
off   = 0:L-1;
done  = 0;
while done < P.nboot
    m  = min(chunk, P.nboot - done);
    st = randi(preHi, m*nSS, 1) + blank;
    st(st + L - 1 > numel(x)) = numel(x) - L + 1;
    E  = x(st + off);                      % (m*nSS) x L
    if P.detrend
        E = detrend(E', 'linear')';        % detrend along time
    else
        E = E - mean(E, 2);
    end
    % single-epoch null, before any averaging, for the per-beat count gate
    s1 = max(E, [], 2) - min(E, [], 2);
    nullSingle(nsDone+1:nsDone+numel(s1)) = s1; nsDone = nsDone + numel(s1);
    E = reshape(E, nSS, m, L);             % beat x draw x time
    M = squeeze(mean(E, 1));               % m x L
    if m == 1, M = M(:)'; end
    nullP2P(done+1:done+m) = max(M, [], 2) - min(M, [], 2);
    if nSS >= 4
        A = squeeze(mean(E(1:2:end,:,:), 1));
        B = squeeze(mean(E(2:2:end,:,:), 1));
        if m == 1, A = A(:)'; B = B(:)'; end
        A = A - mean(A,2); B = B - mean(B,2);
        nullR(done+1:done+m) = sum(A.*B,2) ./ max(sqrt(sum(A.^2,2).*sum(B.^2,2)), eps);
    else
        nullR(done+1:done+m) = NaN;
    end
    done = done + m;
end
nullSingle = nullSingle(1:nsDone);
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
