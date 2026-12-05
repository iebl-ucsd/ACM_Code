%% Selectivity -- v4, evoked-event metric
% Replaces plot_selectivityindex_amplitude_v3.m. Runs on an EXISTING
% <case>_responses.mat: no re-extraction, no raw records, no bootstrap, no
% split-half test, no beat grid, no carrier gate, no noise-floor subtraction.
%
% WHAT CHANGED AND WHY. v3 scored each muscle by p2p_mean, the peak-to-peak
% of the beat-average. That measure fails on exactly the conditions the
% selectivity claim rests on, because the steady-state response is a handful
% of brief deflections with timing jitter: on condition c5 the target's five
% events arrived 30.0, 33.5 and 29.7 ms apart against a 33.07 ms beat, so a
% fixed-grid average smears them, and an RMS envelope dilutes them by about
% the square root of their ~9% duty cycle. Both put the target only 1.5x
% above two other muscles where the trace plainly shows one.
%
% v4 scores each muscle by HOW MANY BEATS produced a supra-threshold response
% and HOW BIG those responses were - read straight off emg_stats.amplitude,
% which already carries one value per beat with sub-threshold beats zeroed.
%
% TWO OUTPUT NUMBERS, deliberately. A condition can score well on one and
% poorly on the other, and the difference is informative:
%
%   selectivity_index  Greiner et al., Nat Commun 2021;12:435 (ref 32).
%       Recruitment normalised by each muscle's maximum over the WHOLE sweep,
%       then target minus the mean of the others. CONFLATES selectivity with
%       recruitment strength by design: a condition that drives the target
%       cleanly at 40% of that muscle's best caps near 0.4 however silent the
%       others are. A low SI on a visibly selective trace usually means
%       submaximal drive, not a measurement failure - frac_of_own_max says
%       which.
%
%   concentration      Target recruitment / total recruitment in that
%       condition. Scale-free, chance = 1/nMuscles. This is what the eye
%       reads off a stacked trace plot.
%
% NOT EXECUTED - MATLAB unavailable where this was written.

clear; close all; clc;

%% ---- case selection -------------------------------------------------------
case_number = 2;          % 1 = Dec10, 2 = Jul11, 3 = Apr30
variant     = '';         % recompute_onset_beats suffix, e.g. '_onset2_min4'
C = acm_case(case_number, variant);

Q.N_MIN           = 3;    % beats with a response required for recruitment
Q.MIN_AMP_SD      = 8;    % and the median event must clear this many baseline
                          % SD. Without it, a muscle that scrapes 3 beats past
                          % the 3-SD per-beat gate by chance is alone in its
                          % condition, scores concentration 1.00, and wins the
                          % argmax over the whole sweep. 0 disables.
Q.DROP_FIRST_BEAT = true; % the first steady-state beat still carries onset
Q.SELECT_BY       = 'concentration';   % 'concentration' | 'si'
                          % which number picks each muscle's best condition
                          % and orders figure 2A. Concentration is the one
                          % that shows "a single muscle is active": a column
                          % with one red cell and the rest white. The Greiner
                          % SI is still computed and written to the CSV and
                          % the log, it just does not drive the figures.
Q.MIN_CONC_FACTOR = 2;    % display cutoff for figure 2A, in multiples of
                          % chance. Chance concentration is 1/nMuscles, so
                          % this is an explicit multiple rather than an
                          % absolute number that silently means different
                          % things for a 12- and a 14-muscle montage.
Q.MIN_SI_DISPLAY  = 0.15; % used only when Q.SELECT_BY = 'si'
Q.PANEL_C         = 'z_response';  % what Figure 2C's cells show:
                          % 'z_response'    each evoked response in units of
                          %                 the spread of ALL evoked
                          %                 responses in the plotted contact
                          %                 pair. Unrecruited muscle-
                          %                 conditions are not responses,
                          %                 are left out of the pool and are
                          %                 drawn white.
                          % 'concentration' the previous behaviour.
Q.CONTACT_PAIR    = '';   % restrict Figure 2C to ONE stimulating contact
                          % pair. '' lists every pair with its condition
                          % count and uses the largest. The key is the
                          % condition folder, with the contact labels
                          % appended when the parameter file records them
                          % (Apr30 only, until Dec10 is re-extracted - see
                          % the note at Figure 2C). Panel A and the
                          % best-condition CSV still use the whole sweep.

load(C.responses_file, 'all_responses');
R = all_responses;
fprintf('%s: %d records from %s\n', C.case_name, numel(R), C.responses_file);

% A pilot or partially skipped recompute mixes two statistics in one file.
if isfield(R, 'rescored')
    rs = cellfun(@(x) ~isempty(x) && logical(x), {R.rescored});
    if any(rs) && ~all(rs)
        error(['%s holds %d re-scored and %d original records. Resolve the ' ...
               'recompute skip reasons before scoring.'], C.responses_file, ...
              sum(rs), sum(~rs));
    end
end

%% ---- step 1: events per muscle per condition ------------------------------
idx = C.display_idx;  labels = C.display_lab;  nM = numel(idx);
isC = false(1, numel(R));
if isfield(R, 'is_control')
    isC = cellfun(@(x) ~isempty(x) && logical(x), {R.is_control});
end
NEV = nan(numel(R), nM); AMP = nan(numel(R), nM); REC = false(numel(R), nM);
% secondary numbers, annotated in the response figures but never used to
% select or score anything
CAR = nan(numel(R), nM); LAT = nan(numel(R), nM);
P2P = nan(numel(R), nM); SHR = nan(numel(R), nM);
for c = 1:numel(R)
    for j = 1:nM
        e = R(c).emg_stats(idx(j));
        [NEV(c,j), AMP(c,j), REC(c,j)] = acm_event_metrics(e.amplitude, Q, e.baseline_sd);
        CAR(c,j) = local_get(e, 'carrier_ratio');
        LAT(c,j) = local_get(e, 'peak_latency_ms');
        P2P(c,j) = local_get(e, 'p2p_mean');
        SHR(c,j) = local_get(e, 'splithalf_r');
    end
end
RECRUIT = AMP .* REC;                       % 0 unless it recurred

% Obliques are innervated rostral to the electrode. Reported, never used as a
% threshold: they carry real in-band signal, so they cannot monitor artifact.
obl = setdiff(1:numel(C.channel_names), C.analyse);
for m = obl
    nn = zeros(1, numel(R)); rr = false(1, numel(R));
    for c = 1:numel(R)
        es = R(c).emg_stats(m);
        [nn(c), ~, rr(c)] = acm_event_metrics(es.amplitude, Q, es.baseline_sd);
    end
    fprintf('negative control %-4s: %.0f%% recruited, median %g events\n', ...
            C.channel_names{m}, 100*mean(rr), median(nn));
end

%% ---- the control arm IS the null ------------------------------------------
if any(isC)
    fprintf(['no-offset controls: %d of %d records; %.0f%% of their muscle-' ...
             'conditions recruited vs %.0f%% for ACM; control event count p95 = %g\n'], ...
            sum(isC), numel(R), 100*mean(reshape(REC(isC,:),[],1)), ...
            100*mean(reshape(REC(~isC,:),[],1)), prctile(reshape(NEV(isC,:),[],1), 95));
else
    fprintf(2, ['no controls in this run - N_MIN = %d has no empirical null here.\n' ...
                'Re-extract with P.score_controls = true.\n'], Q.N_MIN);
end
% Controls are not part of the ACM search, so they leave before the per-muscle
% maxima are taken - otherwise they would deflate every muscle's recruitment.
RECRUIT = RECRUIT(~isC, :); NEV = NEV(~isC, :); REC = REC(~isC, :);
CAR = CAR(~isC, :); LAT = LAT(~isC, :); P2P = P2P(~isC, :); SHR = SHR(~isC, :);
Rk = R(~isC);
nC = numel(Rk);

%% ---- step 2: normalise, and drop muscles that never recruit ---------------
mx = max(RECRUIT, [], 1);
dead = mx <= 0;
if any(dead)
    fprintf('  %d muscle(s) never recruited, excluded from the SI: %s\n', ...
            sum(dead), strjoin(labels(dead), ', '));
end
mx(dead) = NaN;
Rn = RECRUIT ./ mx;

%% ---- step 3: the two selectivity numbers ----------------------------------
all_si = nan(nC, nM);  conc = nan(nC, nM);
tot = sum(RECRUIT, 2);
for c = 1:nC
    if ~any(REC(c,:)), continue; end        % nothing recurred: not scored
    r = Rn(c,:);
    for j = 1:nM
        all_si(c,j) = r(j) - mean(r([1:j-1 j+1:nM]), 'omitnan');
    end
    conc(c,:) = RECRUIT(c,:) ./ tot(c);
end
nScored = sum(any(~isnan(all_si), 2));
fprintf('%d of %d ACM conditions scored (%d had no recurring response)\n', ...
        nScored, nC, nC - nScored);

%% ---- house colormap -------------------------------------------------------
% White at 0 to pure red at 1, as in plot_selectivityindex_amplitude_v2.
% Kept byte-identical so v4 figures sit beside the existing ones unchanged.
nCmap = 256;
CMAP  = [ones(nCmap,1), linspace(1,0,nCmap)', linspace(1,0,nCmap)'];

%% ---- step 4: best condition per muscle ------------------------------------
% Selected on whichever number Q.SELECT_BY names; the other is then reported
% AT THAT CONDITION, not at its own maximum, so the two columns of the CSV
% always describe the same condition.
best_conc = nan(nM,1); best_si = nan(nM,1); best_condition = nan(nM,1);
switch lower(Q.SELECT_BY)
    case 'concentration'
        for j = 1:nM, [best_conc(j), best_condition(j)] = max(conc(:,j)); end
    case 'si'
        for j = 1:nM, [best_si(j), best_condition(j)] = max(all_si(:,j)); end
    otherwise
        error('Q.SELECT_BY must be ''concentration'' or ''si''');
end
for j = 1:nM
    ci = best_condition(j);
    if isnan(ci), continue; end
    best_conc(j) = conc(ci,j); best_si(j) = all_si(ci,j);
end
chance = 1/nM;
fprintf('selected by %s | chance concentration = 1/%d = %.3f\n', ...
        Q.SELECT_BY, nM, chance);

log_fid = fopen(sprintf('best_conditions_%s%s.txt', C.case_name, variant), 'w');
best_conditions = struct([]); n_best = 0;
for j = 1:nM
    ci = best_condition(j);
    if isnan(best_si(j)) || isnan(ci), continue; end
    p = Rk(ci).parameters;
    n_best = n_best + 1;
    bc = struct( ...
        'muscle',         labels{j}, ...
        'muscle_global_index', idx(j), ...
        'si',             best_si(j), ...
        'concentration',  conc(ci,j), ...
        'n_muscles_driven', sum(RECRUIT(ci,:) > 0), ...
        'frac_of_own_max',  Rn(ci,j), ...
        'n_events',       NEV(ci,j), ...
        'amp_uV',         RECRUIT(ci,j), ...
        'condition',      Rk(ci).conditions, ...
        'folder',         Rk(ci).folder, ...
        'emg_file',       local_emg_file(C, Rk(ci)), ...
        'current1', p(1), 'current2', p(2), ...
        'freq1',    p(3), 'freq2',    p(4), 'pw', p(5), ...
        'recruit_all',   RECRUIT(ci,:), ...
        'n_events_all',  NEV(ci,:), ...
        'carrier_ratio_all', CAR(ci,:), ...
        'latency_all',       LAT(ci,:), ...
        'amp_ratio_all',     P2P(ci,:), ...
        'splithalf_r_all',   SHR(ci,:), ...
        'responded_all', REC(ci,:), ...
        'indices', idx, 'labels', {labels});
    if n_best == 1, best_conditions = bc; else, best_conditions(n_best) = bc; end
    fprintf(log_fid, ['%-4s  idx %d  concentration %.2f  SI %.3f  drives %d muscle(s)  ' ...
                      '%d events at %.1f uV  (%.0f%% of its own max)  params: %g %g %g %g %g\n'], ...
            labels{j}, ci, conc(ci,j), best_si(j), sum(RECRUIT(ci,:) > 0), ...
            NEV(ci,j), RECRUIT(ci,j), 100*Rn(ci,j), p(1), p(2), p(3), p(4), p(5));
end
fclose(log_fid);
save(sprintf('best_condition_vector_%s%s.mat', C.case_name, variant), 'best_conditions');

T = struct2table(rmfield(best_conditions, {'recruit_all','responded_all','indices','labels'}));
writetable(T, sprintf('%s_selectivity_v4%s.csv', C.case_name, variant));
disp(T(:, {'muscle','concentration','si','n_muscles_driven','frac_of_own_max','n_events'}));

%% ---- Figure 2A: best condition per muscle ---------------------------------
% Cells are CONCENTRATION: each column is one condition and sums to 1 across
% muscles, so a selective condition reads as a single red cell in a white
% column. That is the claim the panel is making, and it is why the cells are
% not the per-muscle recruitment fraction, which says nothing about the other
% muscles.
if strcmpi(Q.SELECT_BY, 'concentration')
    keep = find(~isnan(best_conc) & best_conc >= Q.MIN_CONC_FACTOR*chance);
    [~, ord] = sort(best_conc(keep), 'descend');
else
    keep = find(~isnan(best_si) & best_si >= Q.MIN_SI_DISPLAY);
    [~, ord] = sort(best_si(keep), 'descend');
end
keep = keep(ord);
Hm = nan(numel(keep), nM);
for k = 1:numel(keep), Hm(k,:) = conc(best_condition(keep(k)), :); end
figure('Units','inches','Position',[1 1 10 8],'Color','w');
imagesc(Hm'); clim([0 1]); colormap(CMAP);
yticks(1:nM); yticklabels(labels);
xticks(1:numel(keep)); xticklabels(labels(keep)); xtickangle(45);
xlabel('Condition selected for'); ylabel('Muscle');
cb = colorbar; cb.Label.String = 'Share of recruitment in this condition';
cb.Ticks = sort([0 chance 0.25 0.5 0.75 1]);
title(sprintf('%s: most concentrated condition per muscle (chance = %.2f)', ...
      C.case_name, chance));
set(gca,'FontSize',13,'FontWeight','bold','LineWidth',1.5);
exportgraphics(gcf, sprintf('Figure 2A %s%s.jpg', C.case_name, variant), 'Resolution', 1200);

%% ---- Figure 2C: every scored ACM condition in ONE contact pair ------------
% The cells are the NORMALISED RESPONSE, not the selectivity. Panel A already
% answers "was recruitment concentrated on one muscle"; this panel answers
% "how large was each evoked response, relative to the other evoked
% responses this contact pair produced".
%
% THE Z IS TAKEN OVER THE RESPONSES THEMSELVES. Mean and standard deviation
% come from the pool of recruited muscle-conditions in the plotted pair -
% every cell that is an actual evoked response - not from the pre-stimulus
% baseline and not from each muscle's own row. Two consequences follow and
% both are deliberate:
%
%   A muscle-condition that was not recruited is not a small response, it is
%   the absence of one, so it is excluded from the pool. It is drawn WHITE,
%   as in every other panel. That leaves one thing to arrange: the white end
%   of the red scale would otherwise also be the smallest evoked response,
%   and the two must not look identical. The colour axis is therefore padded
%   below the smallest response (PAD_LO), so the faintest real response still
%   carries visible tint and pure white only ever means "not recruited".
%
%   One pool for the whole panel, not one per row. Standardising each muscle
%   separately and then sharing a colour axis inverts the reading: for a
%   muscle recruited in k of n conditions at roughly one amplitude the z of a
%   responding cell is sqrt((n-k)/k) whatever its size, so the rarest
%   responders become the brightest rows. On Dec10 right vastus lateralis
%   (6 of 552 conditions) would saturate at z = 9.5 while right
%   semitendinosus (208 of 552) could not exceed 1.29.
%
% ONE CONTACT PAIR. Pooling responses across contact pairs standardises
% against a mixture: the pairs sit at different distances from each motor
% pool, so the same stimulation current produces systematically different
% response sizes and the pooled standard deviation is inflated by
% between-pair spread that has nothing to do with the parameters being
% compared. Restricting to one pair makes every cell in the panel a response
% to the same electrode geometry.

% --- contact-pair key, one per scored condition
pairKey = strings(nC, 1);
for c = 1:nC
    ct = Rk(c).contact;
    if isempty(ct)
        pairKey(c) = string(Rk(c).folder);
    else
        pairKey(c) = string(Rk(c).folder) + " | " + join(string(ct(:))', "-");
    end
end
% Only Apr30's parameter file carries text contact columns, so only there is
% the key the true contact pair. For Dec10 the Channel 1 / Channel 2 columns
% exist in the parameter file but were not saved into the response records;
% acm_read_params now reads them (C.col_contact_num), so a re-extraction will
% split those folders properly. Until then the folder is the finest
% available grouping for cases 1 and 2.
sel0 = find(any(REC, 2));
if isempty(sel0), error('no scored conditions to plot'); end
pairs  = unique(pairKey(sel0));
counts = arrayfun(@(p) sum(pairKey(sel0) == p), pairs);
[counts, po] = sort(counts, 'descend'); pairs = pairs(po);
if isempty(Q.CONTACT_PAIR)
    usePair = pairs(1);
    fprintf('Figure 2C contact pairs available (Q.CONTACT_PAIR):\n');
    for k = 1:numel(pairs)
        fprintf('    %-28s %4d scored conditions%s\n', pairs(k), counts(k), ...
                string(repmat(' <- used', 1, k == 1)));
    end
else
    usePair = string(Q.CONTACT_PAIR);
    if ~any(pairs == usePair)
        error('Q.CONTACT_PAIR = ''%s'' matches no scored condition. Available: %s', ...
              usePair, strjoin(cellstr(pairs(:)'), ', '));
    end
end
sel = sel0(pairKey(sel0) == usePair);

switch lower(Q.PANEL_C)
    case 'z_response'
        pool = RECRUIT(sel,:); pool = pool(pool > 0 & isfinite(pool));
        if numel(pool) < 10
            error(['only %d evoked responses in contact pair %s - too few to ' ...
                   'standardise against. Pick a pair with more conditions.'], ...
                  numel(pool), usePair);
        end
        mu = mean(pool); sg = std(pool);
        Mc = (RECRUIT - mu) ./ sg;
        Mc(~(RECRUIT > 0)) = NaN;          % not recruited is not a small response
        clab  = 'Evoked response (z across all responses in this pair)';
        mname = 'response z';
        fprintf(['Figure 2C: %s, %d evoked responses pooled, mean %.1f uV, ' ...
                 'SD %.1f uV\n'], usePair, numel(pool), mu, sg);
    case 'concentration'
        Mc = conc; Mc(~(RECRUIT > 0)) = NaN;
        clab  = 'Share of recruitment in this condition';
        mname = 'concentration';
    otherwise
        error('Q.PANEL_C must be ''z_response'' or ''concentration''');
end

Hc = Mc(sel,:)';
[~, o] = sort(max(Hc, [], 1, 'omitnan'), 'descend'); Hc = Hc(:, o);

% Colour axis over the plotted responses only, padded at the bottom. NaN
% cells carry zero alpha and show the axis colour, which is white; the pad
% keeps the smallest real response off pure white so the two are still
% distinguishable without introducing a second colour.
PAD_LO = 0.10;                 % fraction of the response range held below it
fin = Hc(isfinite(Hc));
vmin = prctile(fin, 1); vhi = prctile(fin, 99);
if ~(vhi > vmin), vmin = min(fin); vhi = max(fin); end
vlo   = vmin - PAD_LO*(vhi - vmin);
nClip = sum(fin > vhi | fin < vmin);

figure('Units','inches','Position',[1 1 14 5],'Color','w');
ax = axes; imagesc(ax, Hc, 'AlphaData', isfinite(Hc)); clim(ax, [vlo vhi]);
colormap(ax, CMAP); set(ax, 'Color', [1 1 1]);
yticks(1:nM); yticklabels(labels); xticks([]); axis tight;
cb = colorbar; cb.Label.String = clab;
title(sprintf(['%s, contact pair %s: %d conditions with a recurring response, ' ...
               'ordered by peak %s'], C.case_name, usePair, numel(sel), mname));
set(ax,'FontSize',14,'FontWeight','bold','LineWidth',1.5);
exportgraphics(gcf, sprintf('Figure 2C %s %s %s%s.jpg', C.case_name, Q.PANEL_C, ...
               matlab.lang.makeValidName(usePair), variant), 'Resolution', 1200);
fprintf(['Figure 2C: %d of %d muscle-conditions in this pair were recruited ' ...
         '(white = not recruited); responses span z %.2f to %.2f, colour axis ' ...
         '%.2f to %.2f, %d cells clipped\n'], ...
        numel(fin), numel(Hc), min(fin), max(fin), vlo, vhi, nClip);

%% ---------------------------------------------------------------------
function v = local_get(s, f)
% tolerate a run that predates a field
v = NaN;
if isfield(s, f) && ~isempty(s.(f)), v = double(s.(f)); end
end

function f = local_emg_file(C, r)
if isfield(C,'emg_pattern')
    f = sprintf(C.emg_pattern, num2str(r.conditions));
else
    f = sprintf('%d.mat', r.conditions);
end
end
