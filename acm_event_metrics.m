function [n, amp, rec] = acm_event_metrics(a, Q, baseline_sd)
%ACM_EVENT_METRICS  Per-beat events from a saved emg_stats amplitude vector.
%
%   [n, amp, rec] = acm_event_metrics(es.amplitude, Q, es.baseline_sd)
%
% THE INSIGHT THAT MAKES THIS FREE. emg_stats.amplitude already holds one
% peak-to-peak value per steady-state beat, with beats whose maximum absolute
% deflection fell below P.noise_k x the baseline SD set to exactly 0. Counting
% its non-zero entries IS the evoked-event count, and v08's one-value-per-beat
% construction already enforces "at most one event per beat". So the event
% metric needs no raw records, no re-extraction and no beat grid - it is a
% reduction of a field every existing run already carries.
%
%   n   = number of beats with a supra-threshold response
%   amp = median amplitude over those beats (median, not mean: one residual
%         onset beat should not set the value)
%   rec = n >= Q.N_MIN
%
% Q.DROP_FIRST_BEAT removes element 1 before counting. The onset transient
% does not finish inside the beat excluded by P.onset_beats = 1, so the first
% STEADY-STATE beat still carries residue. Unlike p2p_mean - the peak-to-peak
% OF the beat-average, which cannot be rebuilt once a beat is dropped - this
% statistic is a per-beat reduction, so dropping element 1 here is exact and
% needs no re-reading of the raw data.
%
% Measured on one Jul11 condition with 7 steady-state beats: of 14 channels,
% EIGHT had exactly one non-zero beat, and in SEVEN of those eight it was
% beat 1 (LS, LGM, RG, RTA, LG, RVL, RGM). Dropping beat 1 took those seven
% to zero events. The eighth, RS, had its single beat at position 2 and keeps
% one event - still far below N_MIN, so the call does not change.
%
% After the drop exactly one muscle cleared N_MIN = 3 (LTA, 4 events), which
% is what the trace plot shows. Without the drop, two cleared it (LTA 5, LBF
% 3), and the largest single amplitude anywhere on the condition - 31.3 uV on
% RVL - was one isolated beat on a muscle with no sustained response at all.
% That is the whole case for the drop: the first steady-state beat is where
% the onset residue lands, and it is the beat that manufactures spurious
% single-event 'responses'.

% AMPLITUDE FLOOR, and why it is not optional when a result is a MAXIMUM
% over hundreds of conditions. The per-beat gate in emg_params_calc_v08 zeroes
% a beat when max|snippet| < P.noise_k x baseline SD, with noise_k = 3.
% Measured on response-free pre-stimulus data, that gate fires on 3.4% of
% beats, so three of seven beats clear it by chance in 0.08% of
% muscle-conditions - about 7 spurious "recruited" muscle-conditions across a
% 759-condition sweep of 12 muscles. Individually negligible.
%
% It stops being negligible the moment a muscle's reported condition is the
% ARGMAX of concentration over the whole sweep. A spurious recruitment is
% almost always the only one in its condition, so its concentration is
% exactly 1.00, and a maximum over 759 conditions will select those 1.00s
% ahead of any genuine 0.7. The symptom is a panel whose highlighted muscle
% has the SMALLEST amplitude in the figure.
%
% The floor separates them cleanly because a spurious event only just cleared
% 3 x SD by construction. On the same null data the event amplitude of such
% beats is 5.5 x SD at the median and 7.1 x SD at its maximum over 4000
% draws, while genuine selective conditions sit at 10-30 x SD. MIN_AMP_SD = 8
% is above every null draw observed and well below the real responses.
if nargin < 2, Q = struct(); end
if nargin < 3, baseline_sd = []; end
if ~isfield(Q,'N_MIN'),           Q.N_MIN = 3;            end
if ~isfield(Q,'DROP_FIRST_BEAT'), Q.DROP_FIRST_BEAT = true; end
if ~isfield(Q,'MIN_AMP_SD'),      Q.MIN_AMP_SD = 8;       end

a = double(a(:));
if Q.DROP_FIRST_BEAT && numel(a) >= 1, a = a(2:end); end
a = a(isfinite(a) & a > 0);
n = numel(a);
if n > 0, amp = median(a); else, amp = 0; end
rec = n >= Q.N_MIN;
if rec && Q.MIN_AMP_SD > 0
    if isempty(baseline_sd) || ~isfinite(baseline_sd) || baseline_sd <= 0
        error(['acm_event_metrics: MIN_AMP_SD is set but no baseline_sd was ' ...
               'passed. Call it as acm_event_metrics(es.amplitude, Q, ' ...
               'es.baseline_sd), or set Q.MIN_AMP_SD = 0 to disable the floor.']);
    end
    rec = amp >= Q.MIN_AMP_SD * baseline_sd;
end
end
