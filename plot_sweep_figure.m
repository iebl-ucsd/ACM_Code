function S = plot_sweep_figure(inFile, muscles, metric)
% PLOT_SWEEP_FIGURE  Publication figures for the frequency x pulse width x amplitude sweep.
%
%   S = plot_sweep_figure(inFile, muscles, metric)
%
%   Replaces the eight per-muscle 4-panel figures with two figures:
%     Figure 1  <metric>_grid.pdf     - 2 x 4 grid of frequency x charge surfaces, ONE
%                                       SHARED COLOUR SCALE, shared axes, muscle name
%                                       as the only per-panel text.
%     Figure 2  <metric>_summary.pdf  - (a) strength-duration for all muscles
%                                       (b) following limit f50 vs charge
%                                       (c) rheobase vs chronaxie
%
%   Text is kept to axis labels, muscle names and panel letters; titles, n, and
%   interpretation belong in the caption. Exports vector PDF with embedded fonts.
%
%   Three corrections over plot_sweep_surface.m:
%     1. Shared colour limits. Per-panel autoscaling made a muscle whose ratio never
%        exceeds 0.10 look identical to one that reaches 1.00.
%     2. Censored thresholds. A threshold equal to the lowest amplitude tested at that
%        pulse width is a left-censored observation, not a measurement. Those points are
%        drawn open and excluded from the Weiss fit.
%     3. f50 by downward crossing. Taking the highest frequency with ratio >= 0.5 lets a
%        single noisy high-frequency bin set the limit. f50 is now the first crossing of
%        0.5 scanning upward, interpolated in log frequency, and undefined (NaN) when the
%        muscle does not reach 0.5 at the lowest frequency tested.

if nargin < 1 || isempty(inFile), inFile = 'all_emg_responses.mat'; end
if nargin < 2 || isempty(muscles)
    muscles = {'R Bicep','R Vastus','R Tibialis','R Gastro', ...
               'L Bicep','L Vastus','L Tibialis','L Gastro'};
end
if nargin < 3 || isempty(metric), metric = 'response_ratio'; end

RATIO_THR = 0.5;    % following criterion
NQ        = 18;     % charge bins
MIN_N     = 1;      % conditions required in a surface cell

L = load(inFile);
A = flatten_results(L.all_results);
pw = A.pulse_width_nominal_us;
pw(isnan(pw)) = A.pulse_width_measured_us(isnan(pw));
A.pw = round(pw/100)*100;
A.charge_nC = A.amplitude_uA .* A.pw / 1000;
A = A(~isnan(A.charge_nC) & ~isnan(A.freq_measured_Hz) & A.charge_nC > 0, :);

% ---- one set of bin edges for EVERY muscle, so the panels are comparable
fv    = unique(round(A.freq_measured_Hz, 2));
fEdge = [fv(1)/1.3; sqrt(fv(1:end-1).*fv(2:end)); fv(end)*1.3];
qEdge = logspace(log10(min(A.charge_nC)*0.95), log10(max(A.charge_nC)*1.05), NQ+1)';
fC    = sqrt(fEdge(1:end-1).*fEdge(2:end));
qC    = sqrt(qEdge(1:end-1).*qEdge(2:end));

isRatio = strcmp(metric, 'response_ratio');
S = struct('muscle', muscles(:), 'metric', metric);

%% ---------------------------------------------------- compute, then draw
Zall = cell(numel(muscles),1);
for k = 1:numel(muscles)
    C = A(strcmp(A.muscle, muscles{k}), :);
    [Z, N] = local_bin(C, metric, fEdge, qEdge, MIN_N);
    Zall{k} = Z;
    [thr, cens, pwL, fLow] = local_thresholds(C, RATIO_THR);
    [rheo, chron] = local_weiss(pwL, thr, cens);
    S(k).muscle = muscles{k};
    S(k).pulse_widths_us = pwL;  S(k).threshold_uA = thr;  S(k).censored = cens;
    S(k).rheobase_uA = rheo;     S(k).chronaxie_us = chron;
    S(k).n_per_cell = N;         S(k).surface = Z;
    S(k).f50_Hz = local_f50(Z, fC, RATIO_THR, isRatio);
    S(k).charge_centres_nC = qC;
    S(k).freq_low_Hz = fLow;
end

if isRatio, clim_ = [0 1]; else, clim_ = local_robustlim(Zall); end

%% ================================================= Figure 1: surface grid
f1 = figure('Units','centimeters','Position',[2 2 18 9],'Color','w');
T  = tiledlayout(f1, 2, 4, 'TileSpacing','compact','Padding','compact');
for k = 1:numel(muscles)
    ax = nexttile(T, k); hold(ax,'on'); axLast = ax; %#ok<NASGU>
    ax.Color = [0.90 0.90 0.90];                       % empty cells read as grey, not white
    Z = Zall{k};
    pcolor(ax, fEdge, qEdge, [Z, nan(NQ,1); nan(1, numel(fEdge))]);
    shading(ax,'flat');
    if isRatio && any(Z(:) >= RATIO_THR)
        contour(ax, fC, qC, Z, [RATIO_THR RATIO_THR], 'LineColor','w', 'LineWidth', 1.1);
    end
    set(ax, 'XScale','log', 'YScale','log', 'CLim', clim_, ...
            'XLim',[fEdge(1) fEdge(end)], 'YLim',[qEdge(1) qEdge(end)], ...
            'Layer','top','Box','on','LineWidth',0.8,'TickDir','out','FontSize',7);
    xticks(ax, [1 10 100 1000]); yticks(ax, [1 10 100]);
    if k <= 4, xticklabels(ax, []); end                % §3.4 label edges only
    if ~ismember(k, [1 5]), yticklabels(ax, []); end
    text(ax, 0.045, 0.94, muscles{k}, 'Units','normalized', 'FontSize',7.5, ...
         'Color','w', 'FontWeight','bold', 'VerticalAlignment','top');
end
colormap(f1, parula(256));
cb = colorbar(axLast);  cb.Layout.Tile = 'east';
cb.Label.String = local_nice(metric);  cb.FontSize = 7;  cb.Label.FontSize = 7.5;
xlabel(T, 'Stimulation frequency (Hz)', 'FontSize', 8);
ylabel(T, 'Charge per phase (nC)',      'FontSize', 8);
exportgraphics(f1, sprintf('sweep_grid_%s.pdf', metric), 'ContentType','vector');

%% ============================================== Figure 2: summary panels
f2 = figure('Units','centimeters','Position',[2 2 18 6],'Color','w');
T2 = tiledlayout(f2, 1, 3, 'TileSpacing','compact','Padding','compact');
[col, isLeft] = local_musclecolours(muscles);

% (a) strength-duration
ax = nexttile(T2,1); hold(ax,'on');
for k = 1:numel(muscles)
    t = S(k).threshold_uA; c = S(k).censored; p = S(k).pulse_widths_us;
    g = ~isnan(t);
    if ~any(g), continue; end
    if ~isnan(S(k).rheobase_uA)
        pf = logspace(log10(min(p(g))*0.85), log10(max(p(g))*1.15), 100);
        plot(ax, pf, S(k).rheobase_uA*(1 + S(k).chronaxie_us./pf), '-', ...
             'Color', [col(k,:) 0.85], 'LineWidth', 1.1);
    end
    plot(ax, p(g & ~c), t(g & ~c), 'o', 'MarkerSize',3.5, ...
         'MarkerFaceColor', col(k,:), 'MarkerEdgeColor','none');
    plot(ax, p(g &  c), t(g &  c), 'o', 'MarkerSize',3.5, ...
         'MarkerFaceColor','none', 'MarkerEdgeColor', col(k,:), 'LineWidth',0.7);
end
local_axes(ax, 'Pulse width (\mus)', 'Threshold amplitude (\muA)');

% (b) following limit
ax = nexttile(T2,2); hold(ax,'on');
for k = 1:numel(muscles)
    y = S(k).f50_Hz; g = ~isnan(y);
    if nnz(g) < 2, if any(g), plot(ax, qC(g), y(g), 'o', 'MarkerSize',3.5, ...
            'MarkerFaceColor',col(k,:), 'MarkerEdgeColor','none'); end, continue; end
    plot(ax, qC(g), y(g), '-', 'Color', col(k,:), 'LineWidth', 1.3);
    text(ax, qC(find(g,1,'last'))*1.06, y(find(g,1,'last')), muscles{k}, ...
         'Color', col(k,:), 'FontSize', 6, 'VerticalAlignment','middle');
end
local_axes(ax, 'Charge per phase (nC)', 'Following limit f_{50} (Hz)');

% (c) rheobase vs chronaxie
ax = nexttile(T2,3); hold(ax,'on');
for k = 1:numel(muscles)
    if isnan(S(k).rheobase_uA), continue; end
    plot(ax, S(k).chronaxie_us, S(k).rheobase_uA, 'o', 'MarkerSize',5, ...
         'MarkerFaceColor', col(k,:), 'MarkerEdgeColor','none');
    text(ax, S(k).chronaxie_us*1.04, S(k).rheobase_uA, muscles{k}, ...
         'Color', col(k,:), 'FontSize', 6, 'VerticalAlignment','middle');
end
local_axes(ax, 'Chronaxie (\mus)', 'Rheobase (\muA)');

for k = 1:3, local_panelletter(nexttile(T2,k), char('a'+k-1)); end
exportgraphics(f2, sprintf('sweep_summary_%s.pdf', metric), 'ContentType','vector');

fprintf('\n%-12s %8s %9s %9s %8s %9s\n', 'muscle','rheo uA','chron us','cens PW','max val','f50 max');
for k = 1:numel(muscles)
    fprintf('%-12s %8.1f %9.0f %9d %8.2f %9.0f\n', S(k).muscle, S(k).rheobase_uA, ...
        S(k).chronaxie_us, nnz(S(k).censored), max(S(k).surface(:)), max(S(k).f50_Hz));
end
if any(isLeft), fprintf('\n(left-side muscles listed last)\n'); end
end

% =========================================================== helpers
function [Z, N] = local_bin(C, metric, fEdge, qEdge, minN)
NQ = numel(qEdge)-1; NF = numel(fEdge)-1;
Z = nan(NQ, NF); N = zeros(NQ, NF);
if isempty(C), return; end
for i = 1:NQ
    mi = C.charge_nC >= qEdge(i) & C.charge_nC < qEdge(i+1);
    if ~any(mi), continue; end
    for j = 1:NF
        m = mi & C.freq_measured_Hz >= fEdge(j) & C.freq_measured_Hz < fEdge(j+1) & ...
            ~isnan(C.(metric));
        N(i,j) = nnz(m);
        if N(i,j) >= minN, Z(i,j) = mean(C.(metric)(m)); end
    end
end
end

function [thr, cens, pwL, fLow] = local_thresholds(C, ratioThr)
pwL = unique(C.pw(~isnan(C.pw)));
thr = nan(numel(pwL),1); cens = false(numel(pwL),1); fLow = NaN;
if isempty(C), return; end
fLow = min(C.freq_measured_Hz);
for p = 1:numel(pwL)
    m = C.pw == pwL(p) & C.freq_measured_Hz == fLow & ~isnan(C.response_ratio);
    if nnz(m) < 2, continue; end
    [aa, o] = sort(C.amplitude_uA(m)); rr = C.response_ratio(m); rr = rr(o);
    k = find(rr >= ratioThr, 1);
    if isempty(k), continue; end
    if k == 1
        thr(p)  = aa(1);
        cens(p) = true;      % already suprathreshold at the lowest amplitude tested
    else
        w = (ratioThr - rr(k-1)) / max(rr(k) - rr(k-1), eps);
        thr(p) = aa(k-1) + w*(aa(k) - aa(k-1));
    end
end
end

function [rheo, chron] = local_weiss(pwL, thr, cens)
rheo = NaN; chron = NaN;
g = ~isnan(thr) & ~cens;                 % censored points are not measurements
if nnz(g) < 3, return; end
b = [ones(nnz(g),1), 1./pwL(g)] \ thr(g);
if b(1) <= 0 || b(2) <= 0, return; end   % a fit with negative rheobase is not a fit
rheo = b(1); chron = b(2)/b(1);
end

function f50 = local_f50(Z, fC, ratioThr, isRatio)
NQ = size(Z,1); f50 = nan(NQ,1);
if ~isRatio, return; end
for i = 1:NQ
    r = Z(i,:); v = find(~isnan(r));
    if numel(v) < 2 || r(v(1)) < ratioThr, continue; end   % never follows: undefined
    d = v(find(r(v) < ratioThr, 1));
    if isempty(d), f50(i) = fC(v(end)); continue; end      % follows throughout
    a = v(find(v < d, 1, 'last'));
    w = (r(a) - ratioThr) / max(r(a) - r(d), eps);
    f50(i) = exp(log(fC(a)) + w*(log(fC(d)) - log(fC(a))));
end
end

function lim = local_robustlim(Zall)
v = cell2mat(cellfun(@(z) z(:), Zall, 'UniformOutput', false));
v = v(~isnan(v));
if isempty(v), lim = [0 1]; else, lim = [min(v) prctileish(v, 0.99)]; end
if lim(2) <= lim(1), lim(2) = lim(1) + eps; end
end

function q = prctileish(v, p)
s = sort(v); q = s(max(1, min(numel(s), round(p*numel(s)))));
end

function [col, isLeft] = local_musclecolours(muscles)
% Hierarchical: hue = muscle group, lightness = side (§4.3).
base = containers.Map({'Bicep','Vastus','Tibialis','Gastro'}, ...
    {[0.76 0.27 0.18], [0.19 0.38 0.56], [0.24 0.49 0.31], [0.45 0.31 0.58]});
col = zeros(numel(muscles),3); isLeft = false(numel(muscles),1);
for k = 1:numel(muscles)
    parts = strsplit(muscles{k});
    c = base(parts{end});
    isLeft(k) = strcmpi(parts{1}, 'L');
    if isLeft(k), c = c + 0.45*(1 - c); end     % left side lightened
    col(k,:) = c;
end
end

function local_axes(ax, xl, yl)
set(ax, 'XScale','log', 'YScale','log', 'Box','on', 'LineWidth',0.8, ...
        'TickDir','out', 'FontSize',7);
xlabel(ax, xl, 'FontSize', 8); ylabel(ax, yl, 'FontSize', 8);
axis(ax, 'tight'); ax.XLim = ax.XLim .* [0.85 1.3]; ax.YLim = ax.YLim .* [0.85 1.2];
end

function local_panelletter(ax, ch)
text(ax, -0.26, 1.06, ch, 'Units','normalized', 'FontWeight','bold', ...
     'FontSize', 9, 'VerticalAlignment','bottom');
end

function s = local_nice(metric)
switch metric
    case 'response_ratio',                 s = 'Response ratio';
    case 'mean_amp_detected_no_onset_uV',  s = 'Response amplitude (\muV)';
    case 'mean_amp_all_pulses_uV',         s = 'Response amplitude (\muV)';
    case 'train_rms_over_baseline',        s = 'Train RMS / baseline RMS';
    case 'inter_response_freq_Hz',         s = 'Inter-response frequency (Hz)';
    otherwise,                             s = strrep(metric,'_','\_');
end
end
