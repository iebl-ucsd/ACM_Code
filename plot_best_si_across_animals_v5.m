function T = plot_best_si_across_animals_v5(cases, style, variant, metric)
% PLOT_BEST_SI_ACROSS_ANIMALS_V4  Figure 2D - peak NORMALISED RESPONSE per
% muscle, per animal.
%
%   T = plot_best_si_across_animals_v4(cases, style, variant, metric)
%
%   cases  : vector of case numbers into acm_case.m, default [1 2 3]
%            (1 = Dec10, 2 = Jul11, 3 = Apr30). File names and display names
%            both come from acm_case, so they cannot disagree.
%   style  : 'grouped' (default) | 'bar3'.  CHAR, not a struct.
%   variant: optional recompute_onset_beats suffix passed to acm_case, e.g.
%            '_onset2_min4'. Default '' reads the base run.
%   metric : what the bars show. CHAR.
%            'z_baseline'    (default) response amplitude in units of that
%                            channel's own pre-stimulus noise,
%                            z = median event amplitude / baseline_sd.
%            'z_search'      z of the recruitment value within that muscle's
%                            own distribution over the animal's ACM search,
%                            z = (recruitment - mean) / sd across conditions.
%            'concentration' the previous behaviour: share of the condition's
%                            total recruitment falling on that muscle.
%
% WHICH Z TO USE. Both options are z-scores; they differ in what the standard
% deviation is taken over, and that choice decides what the panel measures.
%
%   z_baseline normalises by the NOISE FLOOR of the channel. It is a response
%   amplitude expressed in a unit that is comparable across muscles, animals
%   and recording sessions, and it does not depend on what else was in the
%   search. Because acm_event_metrics already requires the event amplitude to
%   clear Q.MIN_AMP_SD times baseline_sd before a muscle counts as recruited,
%   every non-zero bar is at least Q.MIN_AMP_SD high and the detection floor
%   is visible on the axis.
%
%   z_search normalises by the SPREAD OF THE SEARCH. Its defect is structural,
%   not incidental: for a muscle recruited in k of n conditions at roughly one
%   amplitude, the largest attainable z is sqrt((n-k)/k) regardless of how big
%   the response was, so the bar heights rank the muscles by RARITY of
%   recruitment, not by size of response. Measured on the two animals already
%   scored, the Spearman correlation between response rate and maximum
%   attainable z is exactly -1.000, and in Dec10 right vastus lateralis
%   (recruited in 6 of 552 conditions) can reach z = 9.5 while right
%   semitendinosus (208 of 552) is capped at z = 1.29 - a 7.4-fold spread at
%   identical response amplitude. Figure 5D z-scores across conditions as a
%   heatmap, where every condition is shown and the reader sees the
%   distribution; taking a MAXIMUM of that same z, as this panel does, is
%   where the artifact bites. Use z_search only if the claim is about how far
%   the best condition stands out from the rest of that muscle's search.
%
% The recruitment value itself comes from the EVOKED-EVENT metric of
% plot_selectivityindex_amplitude_v4, not the beat-average peak-to-peak of v3:
%   recruitment = median amplitude over beats with a supra-threshold response,
%                 0 unless at least Q.N_MIN beats responded and the amplitude
%                 clears Q.MIN_AMP_SD * baseline_sd
% Both come from acm_event_metrics, so this panel cannot drift from the
% per-animal figures.
%
% WHAT THIS PANEL SHOWS: every animal achieves a large, detectable response in
% most muscles, i.e. reproducibility of the capability.
% WHAT IT DOES NOT SHOW: that a condition found in one animal works in another.
% The plotted value is a MAXIMUM over each animal's own search, so an animal
% searched harder scores higher for free. The rarefied overlay re-computes the
% peak after subsampling every animal to the smallest search; read them
% together.
%
% NOT EXECUTED - MATLAB unavailable where this was written.

if nargin < 1 || isempty(cases),  cases  = [1 2 3];        end
if nargin < 2 || isempty(style),  style  = 'grouped';      end
if nargin < 3, variant = ''; end
if nargin < 4 || isempty(metric), metric = 'z_baseline';   end
assert(ischar(style) || isstring(style), ...
    ['plot_best_si_across_animals_v4: style must be ''grouped'' or ''bar3''. ' ...
     'The variant suffix is the THIRD argument and the metric the FOURTH: ' ...
     'plot_best_si_across_animals_v4([1 2 3], ''grouped'', ''_onset2_min4'', ''z_baseline'')']);
metric = lower(char(metric));
assert(any(strcmp(metric, {'z_baseline','z_search','concentration'})), ...
    'metric must be ''z_baseline'', ''z_search'' or ''concentration'', not ''%s''.', metric);

% Event-metric settings, identical to plot_selectivityindex_amplitude_v4.
Q.N_MIN           = 3;
Q.DROP_FIRST_BEAT = true;
Q.MIN_AMP_SD      = 8;

Cs = cell(numel(cases),1);

for k = 1:numel(cases)
    Cs{k} = acm_case_local(cases(k), variant);
end
files     = cellfun(@(x) x.responses_file, Cs, 'UniformOutput', false);
caseNames = cellfun(@(x) x.case_name, Cs, 'UniformOutput', false);


REQUIRE_RESP  = true;     % reject conditions with no steady-state response
N_RAREFY_REPS = 500;

muscle_names = Cs{1}.channel_names;
displayIdx   = Cs{1}.display_idx;
displayLab   = Cs{1}.display_lab;
nM    = numel(displayIdx);
nCase = numel(files);


%% compute the plotted value
Vcell = cell(nCase,1); CCcell = cell(nCase,1); SIcell = cell(nCase,1);
nScored = zeros(nCase,1); nOnsetOnly = zeros(nCase,1);
rateP = nan(nCase, nM);
for k = 1:nCase
    L = load(files{k}, 'all_responses'); Rr = L.all_responses;
    % controls carry no beat and no selectivity; they must also stay out of
    % the per-muscle normalisation statistics below
    if isfield(Rr, 'is_control')
        keepC = ~cellfun(@(x) ~isempty(x) && logical(x), {Rr.is_control});
        fprintf('%s: %d control records excluded\n', caseNames{k}, sum(~keepC));
        Rr = Rr(keepC);
    end
    nC = numel(Rr);
    P2P  = nan(nC, nM);  RESP = false(nC, nM);  BSD = nan(nC, nM);
    drop = false(nC,1);
    for c = 1:nC
        p = Rr(c).parameters;
        if numel(p) >= 4 && p(3) == 0 && p(4) == 0, drop(c) = true; continue; end
        for j = 1:nM
            m  = displayIdx(j);
            es = Rr(c).emg_stats(m);
            [ne, am, rc] = acm_event_metrics(es.amplitude, Q, es.baseline_sd); %#ok<ASGLU>
            P2P(c,j)  = am * rc;        % recruitment: 0 unless it recurred
            RESP(c,j) = rc;
            BSD(c,j)  = es.baseline_sd;
        end
    end

    % rows that enter the figure, and therefore the normalisation statistics
    keep = ~drop & any(~isnan(P2P), 2);
    if REQUIRE_RESP
        nOnsetOnly(k) = sum(~drop & ~any(RESP,2));
        keep = keep & any(RESP, 2);
    end

    % --- the three candidate normalisations, all on the same recruitment value
    % z against the channel's own pre-stimulus noise
    Zb = P2P ./ BSD;
    % z within the muscle's own distribution over this animal's ACM search
    mu = mean(P2P(keep,:), 1, 'omitnan');
    sd =  std(P2P(keep,:), 0, 1, 'omitnan'); sd(sd <= 0) = NaN;
    Zs = (P2P - mu) ./ sd;
    % Greiner margin, carried to the table for the literature comparison
    mx = max(P2P(keep,:), [], 1, 'omitnan'); mx(mx <= 0) = NaN;
    Rn = P2P ./ mx;
    si = nan(nC, nM);
    for c = find(keep(:))'
        r = Rn(c,:);
        for j = 1:nM
            si(c,j) = r(j) - mean(r([1:j-1 j+1:nM]), 'omitnan');
        end
    end
    % concentration, the previous default
    cc  = nan(nC, nM);
    tot = sum(P2P, 2);
    ok  = keep & tot > 0;
    cc(ok,:) = P2P(ok,:) ./ tot(ok);

    switch metric
        case 'z_baseline',    V = Zb;
        case 'z_search',      V = Zs;
        case 'concentration', V = cc;
    end
    Vcell{k}  = V(keep,:);
    CCcell{k} = cc(keep,:);
    SIcell{k} = si(keep,:);
    nScored(k) = sum(keep);
    rateP(k,:) = 100 * sum(RESP(keep,:), 1) ./ max(1, nScored(k));
    fprintf('%-12s %5d conditions scored (%d rejected: no steady-state response)\n', ...
            caseNames{k}, nScored(k), nOnsetOnly(k));
end

%% --------------------------------- peak value, observed and rarefied
nRare = min(nScored);
obs = nan(nCase, nM); rmu = obs; rlo = obs; rhi = obs;
for k = 1:nCase
    M = Vcell{k};
    obs(k,:) = max(M, [], 1, 'omitnan');
    if size(M,1) > nRare
        reps = nan(N_RAREFY_REPS, nM);
        for r = 1:N_RAREFY_REPS
            reps(r,:) = max(M(randperm(size(M,1), nRare), :), [], 1, 'omitnan');
        end
    else
        reps = obs(k,:);
    end
    rmu(k,:) = mean(reps,1,'omitnan');
    rlo(k,:) = prctile_local(reps,  5);
    rhi(k,:) = prctile_local(reps, 95);
end

%% --------------------------------- the z_search rarity warning, with numbers
if strcmp(metric, 'z_search')
    fprintf(['\nWARNING: metric = z_search. For a muscle recruited in k of n conditions\n' ...
             'the largest attainable z is sqrt((n-k)/k) whatever the response amplitude,\n' ...
             'so these bars rank muscles partly by how RARELY they responded.\n']);
    fprintf('%-8s', 'muscle');
    for k = 1:nCase, fprintf('%18s', caseNames{k}); end
    fprintf('\n');
    for j = 1:nM
        fprintf('%-8s', displayLab{j});
        for k = 1:nCase
            kk = round(rateP(k,j)/100 * nScored(k));
            if kk > 0 && kk < nScored(k)
                cap = sqrt((nScored(k)-kk)/kk);
            else
                cap = NaN;
            end
            fprintf('%6.1f%% cap%5.2f', rateP(k,j), cap);
        end
        fprintf('\n');
    end
    fprintf('Compare each observed peak with its cap: a bar sitting at its cap is a\n');
    fprintf('rarity effect, not a large response. Use z_baseline to avoid it.\n\n');
end

%% --------------------------------------------------------------------- table
T = table(displayLab(:), 'VariableNames', {'muscle'});
for k = 1:nCase
    nm = caseNames{k};
    T.(matlab.lang.makeValidName([nm '_peak_' metric]))      = obs(k,:)';
    T.(matlab.lang.makeValidName([nm '_rarefied_mean']))     = rmu(k,:)';
    T.(matlab.lang.makeValidName([nm '_rarefied_p05']))      = rlo(k,:)';
    T.(matlab.lang.makeValidName([nm '_rarefied_p95']))      = rhi(k,:)';
    % the other two normalisations at this animal's own peak, carried so the
    % panel can be re-read without re-running
    T.(matlab.lang.makeValidName([nm '_peak_concentration'])) = ...
        max(CCcell{k}, [], 1, 'omitnan')';
    T.(matlab.lang.makeValidName([nm '_peak_SI']))            = ...
        max(SIcell{k}, [], 1, 'omitnan')';
    T.(matlab.lang.makeValidName([nm '_response_rate_pct']))  = rateP(k,:)';
    T.(matlab.lang.makeValidName([nm '_n_scored']))           = repmat(nScored(k), nM, 1);
end
writetable(T, sprintf('F2D_best_%s_per_muscle_%s.csv', metric, strjoin(caseNames,'_')));

%% ------------------------------------------------------- axis configuration
switch metric
    case 'z_baseline'
        ylab    = 'Peak response (z, multiples of baseline SD)';
        yref    = Q.MIN_AMP_SD;
        yreflab = sprintf('detection floor %g', Q.MIN_AMP_SD);
        ylims   = [0 max(1.08*max(obs(:)), Q.MIN_AMP_SD*1.5)];
        yticks  = 'auto';
    case 'z_search'
        ylab    = 'Peak response (z within this animal''s search)';
        yref    = 0;
        yreflab = 'search mean';
        ylims   = [min(-0.3, 1.08*min(obs(:))) 1.12*max(obs(:))];
        yticks  = 'auto';
    case 'concentration'
        ylab    = 'Peak concentration (share of recruitment)';
        yref    = 1/nM;
        yreflab = sprintf('chance %.2f', 1/nM);
        ylims   = [-0.15 1.08];
        yticks  = -0.25:0.25:1;
end

%% --------------------------------------------------------------------- draw
col = [0.192 0.380 0.561; 0.757 0.267 0.180; 0.243 0.490 0.310];
col = col(1:min(nCase,3), :); if nCase > 3, col = lines(nCase); end
fig = figure('Units','centimeters','Position',[2 2 18 7],'Color','w');

switch lower(style)
case 'bar3'
    b = bar3(obs');
    for k = 1:numel(b), set(b(k),'FaceColor',col(k,:),'EdgeColor',[1 1 1],'LineWidth',0.3); end
    set(gca,'XTick',1:nCase,'XTickLabel',caseNames,'YTick',1:nM,'YTickLabel',displayLab, ...
            'ZLim',ylims,'FontSize',7,'LineWidth',0.8,'Box','off');
    zlabel(ylab,'FontSize',8); view(-40,26);
otherwise
    ax = axes(fig); hold(ax,'on');
    x = 1:nM; w = 0.26;
    for k = 1:nCase
        xo = x + (k - (nCase+1)/2)*w;
        bar(ax, xo, obs(k,:), w*0.92, 'FaceColor', col(k,:), 'EdgeColor','none');
        for j = 1:nM      % rarefied overlay, inside its own bar
            plot(ax, [xo(j) xo(j)], [rlo(k,j) rhi(k,j)], 'w-', 'LineWidth', 0.9);
            plot(ax, xo(j), rmu(k,j), 'w_', 'MarkerSize', 4, 'LineWidth', 1.2);
        end
    end
    yline(ax, 0, '-', 'Color',[.3 .3 .3], 'LineWidth',0.8);
    set(ax,'XTick',x,'XTickLabel',displayLab,'XLim',[0.5 nM+0.5], ...
           'YLim',ylims,'FontSize',7,'LineWidth',0.8,'TickDir','out','Box','off');
    if ~ischar(yticks), set(ax,'YTick',yticks); end
    ylabel(ax, ylab, 'FontSize',8);
    yline(ax, yref, ':', yreflab, 'Color', [.4 .4 .4], ...
          'FontSize', 6, 'LabelHorizontalAlignment', 'left');
end

exportgraphics(fig, sprintf('Fig_2D_best_%s_per_muscle_%s.pdf', metric, lower(style)), 'ContentType','vector');
exportgraphics(fig, sprintf('Fig_2D_best_%s_per_muscle_%s.jpg', metric, lower(style)), 'Resolution',1200);

fprintf('\n%-8s', 'muscle'); fprintf('%16s', caseNames{:}); fprintf('\n');
for j = 1:nM
    fprintf('%-8s', displayLab{j});
    for k = 1:nCase, fprintf('%8.2f%7s', obs(k,j), sprintf('(%.2f)', rmu(k,j))); end
    fprintf('\n');
end
fprintf('\nmetric = %s. Values in brackets are rarefied to n = %d conditions.\n', metric, nRare);
end

% -------------------------------------------------------------------------

function q = prctile_local(M, p)
S = sort(M, 1); n = size(S,1);
if n == 1, q = S; return; end
pos = max(1, min(n, p/100*n + 0.5));
lo = floor(pos); hi = ceil(pos); w = pos - lo;
q = (1-w).*S(lo,:) + w.*S(hi,:);
end
