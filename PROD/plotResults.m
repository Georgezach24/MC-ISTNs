function files = plotResults(resultsMat, outDir)
%PLOTRESULTS Όλα τα γραφήματα αποτελεσμάτων από το simulation_results.mat,
% χωρίς νέα εκτέλεση της προσομοίωσης.
%
%   plotResults()                                    % Results/simulation_results.mat
%   plotResults('Results/simulation_results.mat', 'Results')
%
% Γραφήματα (μέσοι όροι σε όλη τη συνεχή εκτέλεση, πολυσυνδεσιμότητα MR-DC):
%   mobility_events.png  HO, ping-pong, RLF, αποτυχίες HO του MN (TR 36.839) και
%                        διαδικασίες του SN (TS 37.340)
%   reference_window.png χρονική εξέλιξη στο πρώτο τμήμα της εκτέλεσης
%   network_snapshot.png τοπολογία στη μέγιστη ανύψωση του πρώτου τμήματος
if nargin < 1 || isempty(resultsMat)
    resultsMat = fullfile(fileparts(mfilename('fullpath')), '..', 'Results', 'simulation_results.mat');
end
if nargin < 2 || isempty(outDir)
    outDir = fileparts(resultsMat);
end
R = load(resultsMat);
if ~isfield(R, 'plotInfo')
    error('plotResults:NoPlotInfo', ...
        '%s has no plotInfo; it is written by runSimulation together with the results.', resultsMat);
end
P = R.plotInfo;
pol = policyArray(R.policyTable);

files = {};
files{end+1} = plotMobilityEvents(pol, P, fullfile(outDir, 'mobility_events.png'));
if ~isempty(R.refChunkTable)
    files{end+1} = plotReferencePass(R.refChunkTable, P, fullfile(outDir, 'reference_window.png'));
end
if isfield(P, 'refSnapshot') && ~isempty(fieldnames(P.refSnapshot))
    f = fullfile(outDir, 'network_snapshot.png');
    plotNetworkSnapshot(P.refSnapshot, P, f);
    files{end+1} = f;
end
for k = 1:numel(files)
    fprintf('  Figure -> %s\n', files{k});
end
end

% =====================================================================
% Γραφήματα
% =====================================================================

function f = plotMobilityEvents(pol, P, f)
% Γεγονότα κινητικότητας ανά χρήστη και λεπτό (μέσος όρος της εκτέλεσης):
% του MN (TR 36.839) και του SN (TS 37.340 §10.2, §10.4, §10.5).
C = thesisColors();
rows = {'HoRateTerrTerr_perUserMin', 'MN handover TN–TN', 1; ...
        'HoRateTerrSat_perUserMin',  'MN handover TN–NTN', 1; ...
        'HoRateSatSat_perUserMin',   'MN handover NTN–NTN', 1; ...
        'PingPongRate_perUserMin',   sprintf('Ping-pong (MTS = %g s)', P.pingPongMtsS), 1; ...
        'RlfRate_perUserMin',        'Radio link failure (MN)', 1; ...
        'HoFailRate_perUserMin',     'Handover failure (MN)', 1};
if isfield(P, 'mlActive') && P.mlActive
    rows(end+1,:) = {'HoEarlyRate_perUserMin', 'Handover advanced by ML', 1};
end
rows = [rows; {'SnAddRate_perUserMin', 'SN addition', 2; ...
               'SnChangeRate_perUserMin', 'SN change', 2; ...
               'SnReleaseRate_perUserMin', 'SN release', 2; ...
               'ScgFailRate_perUserMin', 'SCG failure', 2}];
n = size(rows, 1);
m = zeros(n, 1);
for k = 1:n
    v = pol.get(rows{k,1});
    m(k) = v(1);
end
grp = cell2mat(rows(:,3));
cols = [C.cat(1,:); C.cat(3,:)];

fig = thesisFigure(17, 11);
ax = axes(fig); hold(ax, 'on');
b = barh(ax, 1:n, m, 'BarWidth', 0.62, 'FaceColor', 'flat', 'EdgeColor', 'none');
b.CData = cols(grp,:);
barLabels(ax, m, zeros(n,1), '%.3f');
h = [plot(ax, NaN, NaN, 's', 'MarkerFaceColor', cols(1,:), 'MarkerEdgeColor', 'none'), ...
     plot(ax, NaN, NaN, 's', 'MarkerFaceColor', cols(2,:), 'MarkerEdgeColor', 'none')];
legend(ax, h, {'Master node (MN)', 'Secondary node (SN)'}, 'Location', 'southeast', 'FontSize', 7.5);
finishBarAxes(ax, rows(:,2), true, m);
xlabel(ax, 'Per user per minute');
ppF  = pol.get('PingPongFrac');
hofF = pol.get('HoFailFrac');
mcF  = pol.get('FracMultiConn');
title(ax, 'Mobility events with multi-connectivity (MR-DC, TS 37.340)', 'FontWeight', 'bold', 'FontSize', 10);
subtitle(ax, {runNote(P, 'Mean over the run'), ...
    sprintf('A3 with Hys = %g dB, TTT = %d ms; definitions per TR 36.839', P.hysteresisDb, P.timeToTriggerMs), ...
    sprintf('Ping-pong share of MN handovers %.1f%%; handover failure ratio %.1f%%; UEs with an SN %.1f%%', ...
    100*ppF(1), 100*hofF(1), 100*mcF(1))}, 'FontSize', 7.5, 'Color', C.muted);
saveThesisFigure(fig, f);
end

function f = plotReferencePass(T, P, f)
% Χρονική εξέλιξη στο πρώτο τμήμα της εκτέλεσης (MN· ρυθμός = MN + SN).
C = thesisColors();
T = sortrows(T, {'Step','UserID'});
nU = T.NumUsers(1);
nS = height(T) / nU;
tS = T.Time_s(1:nU:end);
M = @(col) reshape(T.(col), nU, nS);
typ = reshape(T.ServingType, nU, nS);

fig = thesisFigure(17, 17);
tl = tiledlayout(fig, 4, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

ax = nexttile(tl); hold(ax, 'on');
plot(ax, tS, median(M('CandSat_Elevation_deg'), 1, 'omitnan'), 'Color', C.ntn);
yline(ax, P.satMinElevationDeg, '--', 'Color', C.text, 'LineWidth', 0.9);
text(ax, tS(1) + 0.01*(tS(end) - tS(1)), P.satMinElevationDeg, sprintf('elevation mask %g°', P.satMinElevationDeg), ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 7.5, 'Color', C.muted);
ylabel(ax, 'Elevation [°]');
title(ax, '(a) Elevation of the best satellite', 'FontWeight', 'normal');
timeAxes(ax, tS, false);

ax = nexttile(tl); hold(ax, 'on');
cnt = [sum(typ == "Terrestrial", 1); sum(typ == "Satellite", 1); sum(typ == "Outage", 1)]';
a = area(ax, tS, cnt, 'EdgeColor', 'none');
a(1).FaceColor = C.tn; a(2).FaceColor = C.ntn; a(3).FaceColor = C.neutral;
ylim(ax, [0 1.3*nU]);   % κενό πάνω για το υπόμνημα
yticks(ax, 0:max(1, round(nU/4)):nU);
ylabel(ax, 'Users');
legend(ax, a([2 1 3]), {'NTN','TN','no usable link'}, 'Location', 'north', ...
    'Orientation', 'horizontal', 'FontSize', 7.5);
title(ax, '(b) Users per layer of the MN', 'FontWeight', 'normal');
timeAxes(ax, tS, false);

ax = nexttile(tl); hold(ax, 'on');
bandPlot(ax, tS, M('SINR_dB'), C);
ylabel(ax, 'SINR [dB]');
title(ax, '(c) SINR of the MN link', 'FontWeight', 'normal');
timeAxes(ax, tS, false);

ax = nexttile(tl); hold(ax, 'on');
bandPlot(ax, tS, M('Capacity_Mbps'), C);
ylabel(ax, 'Rate [Mbps]');
title(ax, '(d) User rate (MN + SN)', 'FontWeight', 'normal');
timeAxes(ax, tS, true);

title(tl, sprintf('Reference window (first %g s of the run, %d users, multi-connectivity)', P.chunkS, nU), ...
    'FontWeight', 'bold', 'FontSize', 10);
subtitle(tl, {sprintf('Time step %g s; line: median over users; band: 10th–90th percentile', tS(2) - tS(1)), ...
    'Users without a usable link are excluded from (c) and (d)'}, 'FontSize', 7.5, 'Color', C.muted);
saveThesisFigure(fig, f);
end

% =====================================================================
% Βοηθητικές
% =====================================================================

function pol = policyArray(policyTable)
% Μέσος όρος της εκτέλεσης για κάθε δείκτη.
names = policyTable.Policy;
pol = struct();
pol.names = cellstr(names(:))';
pol.get = @(metric) policyTable.(metric)(:)';
end

function s = runNote(P, what)
s = sprintf('%s; one continuous run of %.0f s (%.1f h) with %d UEs', what, ...
    P.simDurationS, P.simDurationS/3600, P.numUsers);
end

function barLabels(ax, m, hw, fmt)
top = max(m + hw, [], 'omitnan');
for i = 1:numel(m)
    if isfinite(m(i))
        text(ax, m(i) + hw(i) + 0.02*top, i, sprintf(fmt, m(i)), 'FontSize', 7.5, ...
            'VerticalAlignment', 'middle', 'Color', [0.2 0.2 0.2]);
    end
end
end

function finishBarAxes(ax, lbl, showY, ends)
top = max(ends, [], 'omitnan');
if ~(top > 0), top = 1; end
xlim(ax, [0 1.25*top]);
ylim(ax, [0.4 numel(lbl) + 0.6]);
set(ax, 'YDir', 'reverse', 'YTick', 1:numel(lbl), 'TickLength', [0 0]);
if showY
    set(ax, 'YTickLabel', lbl);
else
    set(ax, 'YTickLabel', {});
end
ax.XGrid = 'on';
ax.YAxis.Color = 'none';
ax.YAxis.TickLabelColor = [0.15 0.15 0.15];
hold(ax, 'off');
end

function bandPlot(ax, t, X, C)
q = prctile(X, [10 50 90], 1);
ok = all(isfinite(q), 1);
t = t(:)'; q = q(:, ok); t = t(ok);
fill(ax, [t fliplr(t)], [q(1,:) fliplr(q(3,:))], C.band, 'EdgeColor', 'none', ...
    'FaceAlpha', 0.8);
plot(ax, t, q(2,:), '-', 'Color', C.tn, 'LineWidth', 0.8);
end

function timeAxes(ax, t, showX)
xlim(ax, [t(1) t(end)]);
grid(ax, 'on');
if showX
    xlabel(ax, 'Time [s]');
else
    set(ax, 'XTickLabel', {});
end
hold(ax, 'off');
end
