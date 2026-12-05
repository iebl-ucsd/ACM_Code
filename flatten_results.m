function C = flatten_results(all_results)
% FLATTEN_RESULTS  Struct array from emg_response_extraction -> flat condition table.
%
%   C = flatten_results(all_results)
%
%   Returns ONE ROW PER (condition, muscle), which is the shape
%   plot_frequency_response.m expects. Entries whose extraction was skipped
%   (empty .summary) are dropped.
%
%   Columns: condition, sequence, Fs, n_pulses, freq_measured_Hz,
%            pulse_width_measured_us, freq_nominal_Hz, pulse_width_nominal_us,
%            amplitude_uA, pulses_nominal, n_valid_windows, window_ms,
%            + every column of results(ii).summary.

keep = arrayfun(@(r) isfield(r,'summary') && ~isempty(r.summary), all_results);
R = all_results(keep);
assert(~isempty(R), 'No extracted conditions in all_results.');

parts = cell(numel(R),1);
for ii = 1:numel(R)
    S  = R(ii).summary;
    n  = height(S);
    st = R(ii).stimulation;
    pr = R(ii).parameters;
    rep = @(v) repmat(v, n, 1);

    head = table( ...
        rep(string(R(ii).filename)), ...
        rep(double(R(ii).sequence)), ...
        rep(double(R(ii).Fs)), ...
        rep(double(st.n_pulses)), ...
        rep(double(st.frequency_measured_Hz)), ...
        rep(double(st.pulse_width_measured_us)), ...
        rep(double(pr.frequency_nominal_Hz)), ...
        rep(double(pr.pulse_width_nominal_us)), ...
        rep(double(pr.amplitude_nominal_uA)), ...
        rep(double(pr.pulses_nominal)), ...
        rep(double(st.n_valid_windows)), ...
        rep(double(st.window_ms)), ...
        'VariableNames', {'condition','sequence','Fs','n_pulses','freq_measured_Hz', ...
                          'pulse_width_measured_us','freq_nominal_Hz','pulse_width_nominal_us', ...
                          'amplitude_uA','pulses_nominal','n_valid_windows','window_ms'});

    parts{ii} = [head, S];
end
C = vertcat(parts{:});

% ---- provenance checks, previously done inside the extraction function
relerr = abs(C.freq_measured_Hz - C.freq_nominal_Hz) ./ C.freq_nominal_Hz;
bad = relerr > 0.05;                  % NaN comparisons are false
if any(bad)
    warning(['%d condition-rows disagree by >5%% between the MEASURED pulse rate and the ' ...
             'spreadsheet SetupFreq. The condition-to-file mapping may be misaligned.'], sum(bad));
    disp(unique(C(bad, {'condition','sequence','freq_measured_Hz','freq_nominal_Hz'})));
end
badPW = abs(C.pulse_width_measured_us - C.pulse_width_nominal_us) > 25;
if any(badPW)
    warning('%d condition-rows disagree by >25 us between measured and nominal pulse width.', sum(badPW));
end
noWin = C.n_valid_windows == 0;
if any(noWin)
    fprintf(['NOTE: %d condition-rows have NO valid per-pulse window (inter-pulse interval ' ...
             'shorter than the artifact blank). response_ratio, mean amplitude and ' ...
             'inter-response frequency are undefined there; use train_rms_over_baseline.\n'], ...
            sum(noWin));
end
end
