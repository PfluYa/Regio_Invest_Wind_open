%% FIGURE 9. PRODUCER SURPLUS AT s = 1 (CAPACITY TARGET)
% Appendix D, Equations (25) and (26).

%% 1. Load the saved remuneration path

modelDir = fileparts(mfilename('fullpath'));
resultsDir = fullfile(fileparts(modelDir), 'Results Paper');
inputFile = fullfile(resultsDir, 'Results_scaling_capacity_based.mat');
outputFile = fullfile(resultsDir, 'Figure_9_producer_surplus.pdf');

if ~isfile(inputFile)
    error('Results file not found: %s', inputFile);
end

S = load(inputFile, 'baselineDiagnostics');
if ~isfield(S, 'baselineDiagnostics') || ~isstruct(S.baselineDiagnostics) ...
        || ~isscalar(S.baselineDiagnostics)
    error('Missing or invalid baselineDiagnostics.');
end

D = S.baselineDiagnostics;
required = {'scaleRefYield', 'rhoGrid', 'weightedGenerationGrid'};
if ~all(isfield(D, required))
    error('Incomplete Figure 9 data. Rerun the capacity sensitivity analysis.');
end
assert(isscalar(D.scaleRefYield) && abs(D.scaleRefYield - 1) < 1e-10, ...
    'Figure 9 requires s = 1.');

%% 2. Integrate correction-weighted generation over the base rate

rho = D.rhoGrid(:);                  % EUR/kWh
W = D.weightedGenerationGrid(:);     % Correction-weighted kWh/year

assert(numel(rho) >= 2 && numel(rho) == numel(W) && ...
    all(isfinite(rho)) && all(isfinite(W)) && ...
    rho(1) == 0 && all(diff(rho) > 0) && ...
    W(1) == 0 && all(W >= 0) && W(end) > 0, ...
    'Invalid remuneration or generation path.');

psEUR = trapz(rho, W);
if isfield(D, 'producerSurplus')
    assert(abs(psEUR - D.producerSurplus) <= max(1, 1e-8 * psEUR), ...
        'Figure 9 disagrees with the saved producer surplus.');
else
    fprintf('Producer surplus recalculated from earlier grid data.\n');
end

%% 3. Prepare axes and verify the shaded area

x = W / 1e9;                         % TWh/year
y = rho * 100;                       % ct/kWh
xEnd = x(end);
yEnd = y(end);
xArea = [0; x; 0];
yArea = [0; y; yEnd];

% 1 TWh/year times 1 ct/kWh equals EUR 10 million/year.
areaEUR = polyarea(xArea, yArea) * 1e7;
assert(abs(areaEUR - psEUR) <= max(1, 1e-8 * psEUR), ...
    'The shaded area differs from the calculated producer surplus.');

%% 4. Plot the supply response and producer surplus

blue = [0.035 0.32 0.53];
shade = [0.73 0.864 0.945];
ink = [0.09 0.18 0.24];
gray = [0.32 0.39 0.43];

fig = figure('Color', 'w', 'Position', [120 90 880 560]);
ax = axes('Parent', fig, 'Position', [0.115 0.145 0.85 0.815]);
hold(ax, 'on');
set(ax, 'FontName', 'Arial', 'FontSize', 13, 'LineWidth', 0.85, ...
    'TickDir', 'out', 'Box', 'off', 'Layer', 'top', ...
    'XColor', ink, 'YColor', ink, 'YGrid', 'on', 'GridAlpha', 0.12);
xlim(ax, [0 1.035 * max(x)]);
ylim(ax, [0 1.105 * yEnd]);

patch(ax, xArea, yArea, shade, 'EdgeColor', 'none');
plot(ax, [xEnd xEnd], [0 yEnd], ':', 'Color', gray);
plot(ax, [0 xEnd], [yEnd yEnd], '--', 'Color', ink, 'LineWidth', 1.15);
plot(ax, x, y, 'Color', blue, 'LineWidth', 2.4);
plot(ax, xEnd, yEnd, 'o', 'MarkerSize', 7, ...
    'MarkerEdgeColor', 'w', 'MarkerFaceColor', blue);

text(ax, 0.018 * xEnd, 1.048 * yEnd, ...
    sprintf('Equilibrium base remuneration  %.3f ct/kWh', yEnd), ...
    'Color', ink, 'FontSize', 12);

% Point to the shaded area above the curve.
xTip = 0.155 * xEnd;
j = find(x >= xTip, 1, 'first');
yTip = (y(j) + yEnd) / 2;
plot(ax, [xTip xTip 0.322*xEnd], [yTip 0.545*yEnd 0.545*yEnd], ...
    'Color', gray, 'LineWidth', 1);
plot(ax, xTip, yTip, '.', 'Color', blue, 'MarkerSize', 14);
text(ax, 0.342*xEnd, 0.576*yEnd, 'Producer surplus', ...
    'Color', blue, 'FontSize', 15, 'FontWeight', 'bold');
text(ax, 0.342*xEnd, 0.502*yEnd, ...
    sprintf('%.2f bn EUR/year', psEUR / 1e9), ...
    'Color', ink, 'FontSize', 14);

xlabel(ax, 'Correction-weighted generation (TWh/year)', 'FontSize', 14);
ylabel(ax, 'Base remuneration (ct/kWh)', 'FontSize', 14);

%% 5. Export the vector PDF

exportgraphics(fig, outputFile, 'ContentType', 'vector', 'BackgroundColor', 'white');
fprintf('Producer surplus at s = 1: %.4f bn EUR/year\n', psEUR / 1e9);
fprintf('Figure 9 saved to:\n%s\n', outputFile);
