function R = pig_figures(procpath, plotpath, fileIdx)
% PIG_FIGURES  Trace plots and Figure-2 recreations for the large-animal case.
%
%   R = pig_figures(procpath, plotpath, fileIdx)
%
%   procpath : folder of <k>_calculated.mat written by pig_emg_extraction
%   plotpath : output folder
%   fileIdx  : which processed file to use (default 1)
%
%   Produces
%     traces/<cond>.pdf        stacked EMG traces, ALL muscles in one colour, in the
%                              Figure 1D/E style, with per-trace muscle labels and the
%                              stimulus times marked.
%     fig2a_selectivity.pdf    Figure 2(A) recreation - for each muscle, the SI vector of
%                              the condition that maximises that muscle's SI.
%     fig2d_recruitment.pdf    Figure 2(D) recreation - every condition, z-scored response
%                              amplitude, muscle x condition.
%     pig_condition_key.csv    the C1..Cn -> stimulation-parameter key for the 2A x-axis.
%
%   NOTE ON FIGURE 2(A): the bright diagonal is produced by the selection rule (each column
%   is chosen to maximise its own muscle's SI), not by the data. It shows what profiles are
%   achievable, not how often they occur. The caption must say so; fig2d carries the
%   all-conditions view that answers the parameter-search objection.

if nargin < 1 || isempty(procpath), procpath = fullfile(pwd, 'Processed Data v02'); end
if nargin < 2 || isempty(plotpath), plotpath = fullfile(pwd, 'Figures Sep 26');        end
if nargin < 3 || isempty(fileIdx),  fileIdx  = 1;                                end
if ~isfolder(plotpath), mkdir(plotpath); end

TRACE_COLOR = [0 0 0];      % single colour for every muscle, as in Figure 1D/E
ZSCORE_DIM  = 'muscle';     % 'muscle' = standardise each muscle across conditions (default;
                            % makes "which conditions drive this muscle" readable).
                            % 'condition' standardises each condition across muscles instead.
                            % State whichever you use in the caption - the ACM/LFS contrast
                            % reads differently under the two.
AMP_FIELD   = 'mean_amp_all_pulses_uV';   % all pulses, not detected-only: a mean over
                            % suprathreshold responses only is biased by its own threshold.

L = load(fullfile(procpath, sprintf('%d_calculated.mat', fileIdx)));
A = L.all_responses;
lab = string(L.CH_LABELS(:));
nMus = numel(lab); nCond = numel(A);

%%  stacked traces, Figure 1 style
% Requires the segmented data alongside; skipped with a note if not reachable.
traceDir = fullfile(plotpath, 'traces');
if ~isfolder(traceDir), mkdir(traceDir); end

SEG = fullfile(fileparts(procpath), 'Segmented Data');
segFiles = dir(fullfile(SEG, '*.mat'));
if isempty(segFiles)
    fprintf('No Segmented Data found next to %s - skipping trace plots.\n', procpath);
else
    D  = load(fullfile(SEG, segFiles(fileIdx).name));
    fs = D.fs;
    [b,a] = butter(L.P.BAND_ORDER, L.P.BAND./(fs/2), 'bandpass');
    t = (0:size(D.emg_data,3)-1)/fs;
    stimT = L.P.STIM_ONSET_S + (0:L.P.N_PULSES-1)/L.P.STIM_FREQ_HZ;

    for c = 1:nCond
        x = squeeze(D.emg_data(c, L.CH_ORDER, :));
        x = filtfilt(b, a, x')';
        % spacing = 4 * median(max(x,[],2) - min(x,[],2));   % data-driven, not hardcode'
        spacing = 200;
        fig = figure('Color','w','Units','centimeters','Position',[2 2 9 12]);
        ax = axes(fig); hold(ax,'on');
        for s = 1:numel(stimT)
            xline(ax, stimT(s), '-', 'Color', [0.82 0.82 0.82], 'LineWidth', 0.6);
        end
        for m = 1:nMus
            off = (nMus - m) * spacing;
            plot(ax, t, x(m,:) + off, 'Color', TRACE_COLOR, 'LineWidth', 0.5);
            text(ax, t(1), off, lab(m), 'HorizontalAlignment','right', ...
                 'VerticalAlignment','middle', 'FontSize', 6, 'Margin', 0.1);
        end
        % scale bar instead of a y-axis
        %{
        xb = stimT(end) + 0.02;
        plot(ax, [xb xb], [0 spacing/2], 'k-', 'LineWidth', 1.2);
        text(ax, xb, spacing/4, sprintf('  %.0f \\muV', spacing/2), 'FontSize', 6);
        plot(ax, [xb xb+0.02], [0 0], 'k-', 'LineWidth', 1.2);
        text(ax, xb, -spacing*0.25, '  20 ms', 'FontSize', 6);
        %}

        xlim(ax, [stimT(1)-0.05, stimT(end)+0.10]);
        ylim(ax, [-spacing, nMus*spacing]);
        axis(ax, 'off');
        p = A(c).parameters;
        exportgraphics(fig, fullfile(traceDir, ...
            sprintf('cond%02d_%s.pdf', c, local_tag(p))), 'ContentType','vector');
        exportgraphics(fig, fullfile(traceDir, ...
            sprintf('cond%02d_%s.jpg', c, local_tag(p))), 'Resolution', 1200);
        close(fig);
    end
    fprintf('wrote %d trace figures to %s\n', nCond, traceDir);
end

%% ------------------------------------------------- SI matrix
SI = nan(nMus, nCond);
AM = nan(nMus, nCond);
for c = 1:nCond
    SI(:,c) = A(c).summary.selectivity_index;
    AM(:,c) = A(c).summary.(AMP_FIELD);
end

%% ------------------------------------------------- Figure 2(A) recreation
sel = nan(nMus,1);
for m = 1:nMus
    [v, k] = max(SI(m,:));
    if isfinite(v) && v > 0, sel(m) = k; end
end
good = ~isnan(sel);
M2a  = SI(:, sel(good));

fig = figure('Color','w','Units','centimeters','Position',[2 2 15 10]);
ax = axes(fig);
imagesc(ax, M2a, 'AlphaData', ~isnan(M2a)); set(ax,'Color',[0.92 0.92 0.92]);
colormap(ax, local_whitered(256)); caxis(ax, [0 1]);
cb = colorbar(ax); cb.Label.String = 'Selectivity index'; cb.FontSize = 7;
set(ax, 'YTick', 1:nMus, 'YTickLabel', lab, ...
        'XTick', 1:sum(good), 'XTickLabel', compose('C%d', 1:sum(good)), ...
        'FontSize', 7, 'TickDir','out', 'LineWidth', 0.8);
xlabel(ax, 'Stimulation condition', 'FontSize', 8);
axis(ax, 'image');
exportgraphics(fig, fullfile(plotpath, 'fig2a_selectivity.pdf'), 'ContentType','vector');
exportgraphics(fig, fullfile(plotpath, 'fig2a_selectivity.jpg'), 'Resolution',1200);

close(fig);

key = table(compose('C%d', (1:sum(good))'), lab(good), sel(good), ...
            arrayfun(@(k) string(local_tag(A(k).parameters)), sel(good)), ...
            diag(SI(good, sel(good))), ...
            'VariableNames', {'label','target_muscle','condition_index','parameters','peak_SI'});
writetable(key, fullfile(plotpath, 'pig_condition_key.csv'));

%% ------------------------------------------------- Figure 2(D) recreation
switch ZSCORE_DIM
    case 'muscle',    Z = (AM - mean(AM,2,'omitnan')) ./ std(AM,0,2,'omitnan');
    case 'condition', Z = (AM - mean(AM,1,'omitnan')) ./ std(AM,0,1,'omitnan');
    otherwise, error('ZSCORE_DIM must be ''muscle'' or ''condition''');
end

fig = figure('Color','w','Units','centimeters','Position',[2 2 14 5]);
ax = axes(fig);
imagesc(ax, Z, 'AlphaData', ~isnan(Z)); set(ax,'Color',[0.92 0.92 0.92]);
colormap(ax, local_whitered(256)); caxis(ax, [0 max(3, prctile_safe(Z))]);
cb = colorbar(ax);
cb.Label.String = sprintf('Response amplitude (z per %s)', ZSCORE_DIM); cb.FontSize = 7;
set(ax, 'YTick', 1:nMus, 'YTickLabel', lab, 'XTick', [], ...
        'FontSize', 7, 'TickDir','out', 'LineWidth', 0.8);
xlabel(ax, sprintf('%d stimulation conditions', nCond), 'FontSize', 8);
exportgraphics(fig, fullfile(plotpath, 'fig2d_recruitment.pdf'), 'ContentType','vector');
exportgraphics(fig, fullfile(plotpath, 'fig2d_recruitment.jpg'), 'Resolution',1200);

close(fig);

R = struct('SI', SI, 'amplitude', AM, 'z', Z, 'muscles', {lab}, ...
           'selected_condition', sel, 'condition_key', key);
fprintf('\npeak SI per muscle:\n');
for m = 1:nMus
    if good(m)
        fprintf('  %-5s %.3f  (condition %d: %s)\n', lab(m), SI(m, sel(m)), sel(m), ...
                local_tag(A(sel(m)).parameters));
    else
        fprintf('  %-5s   -    (no condition scores an SI)\n', lab(m));
    end
end
end

% ---------------------------------------------------------------------------
function s = local_tag(p)
% Condition label from the parameter row. Var1/Var2 are the two currents, Var3 the pulse
% width. NOTE: script_analysis.m multiplied Var1/Var2 by 5 and emg_params_calc_v02.m did
% not, so the same condition was labelled with two different currents. Set SCALE to
% whichever is correct for your parameter file - it must be the same everywhere.
SCALE = 1;
try
    s = sprintf('%guA_%guA_%gus', double(p.Var1)*SCALE, double(p.Var2)*SCALE, double(p.Var3));
catch
    v = double(table2array(p));
    s = sprintf('%guA_%guA_%gus', v(1)*SCALE, v(2)*SCALE, v(3));
end
end

function cm = local_whitered(n)
cm = [linspace(1,0.76,n)', linspace(1,0.07,n)', linspace(1,0.11,n)'];
end

function v = prctile_safe(Z)
z = Z(isfinite(Z)); z = sort(z);
if isempty(z), v = 3; else, v = z(max(1, round(0.99*numel(z)))); end
end
