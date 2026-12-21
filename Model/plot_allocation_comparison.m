%% FIGURE 4: COMPARISON OF ALLOCATION STRATEGIES BY FEDERAL STATE
% Comparison of total installed wind capacity in 2040 under:
%   Case A - choice-based investment via nested logit
%   Case B - proportional allocation to remaining available land
%   Case C - merit-order allocation based on NPV
%
% The national capacity target is held fixed across all three cases.
% Capacities are aggregated from NUTS3 regions to German federal states
% using the first three characters of the NUTS code (NUTS1).
%
% Output:
%   Results Paper/Figure_4_allocation_comparison.pdf

scriptPath = ...
    mfilename('fullpath');

scriptFolder = ...
    fileparts(scriptPath);

repoFolder = ...
    fileparts(scriptFolder);

resultsFolder = ...
    fullfile(repoFolder, 'Results Paper');


%% ------------------------------------------------------------------------
% 1. INPUT FILES
% -------------------------------------------------------------------------

fileCaseA = ...
    fullfile( ...
        resultsFolder, ...
        'results_nuts3_base2024_target2040_expCase1_capacity.mat');

fileCaseB = ...
    fullfile( ...
        resultsFolder, ...
        'results_nuts3_base2024_target2040_expCase3_capacity.mat');

fileCaseC = ...
    fullfile( ...
        resultsFolder, ...
        'results_nuts3_base2024_target2040_expCase4_capacity.mat');

requiredFiles = ...
    {fileCaseA, fileCaseB, fileCaseC};

for iFile = 1:numel(requiredFiles)

    if ~isfile(requiredFiles{iFile})

        error( ...
            'Required 2040 result file not found: %s', ...
            requiredFiles{iFile});
    end
end


%% ------------------------------------------------------------------------
% 2. LOAD REGIONAL RESULTS
% -------------------------------------------------------------------------

S_A = ...
    load(fileCaseA, 'selected_data');

S_B = ...
    load(fileCaseB, 'selected_data');

S_C = ...
    load(fileCaseC, 'selected_data');

dataA = ...
    S_A.selected_data;

dataB = ...
    alignToReference( ...
        S_B.selected_data, ...
        dataA);

dataC = ...
    alignToReference( ...
        S_C.selected_data, ...
        dataA);


%% ------------------------------------------------------------------------
% 3. AGGREGATE NUTS3 RESULTS TO FEDERAL STATES
% -------------------------------------------------------------------------

stateCodes = ...
    ["DE1"; "DE2"; "DE4"; "DE7"; "DE8"; "DE9"; ...
     "DEA"; "DEB"; "DEC"; "DED"; "DEE"; "DEF"; "DEG"];

stateNames = ...
    ["Baden-Wuerttemberg"; ...
     "Bavaria"; ...
     "Brandenburg"; ...
     "Hesse"; ...
     "Mecklenburg-Vorpommern"; ...
     "Lower Saxony"; ...
     "North Rhine-Westphalia"; ...
     "Rhineland-Palatinate"; ...
     "Saarland"; ...
     "Saxony"; ...
     "Saxony-Anhalt"; ...
     "Schleswig-Holstein"; ...
     "Thuringia"];

% City states (Berlin, Bremen, Hamburg) are omitted from the plotted bars,
% matching the presentation in the paper. Their capacity remains part of
% the national totals.

capacityA = ...
    aggregateCapacityByState( ...
        dataA, ...
        stateCodes);

capacityB = ...
    aggregateCapacityByState( ...
        dataB, ...
        stateCodes);

capacityC = ...
    aggregateCapacityByState( ...
        dataC, ...
        stateCodes);

stateCapacityTable = ...
    table( ...
        stateCodes, ...
        stateNames, ...
        capacityA, ...
        capacityB, ...
        capacityC, ...
        'VariableNames', { ...
            'NUTS1', ...
            'FederalState', ...
            'CaseA_GW', ...
            'CaseB_GW', ...
            'CaseC_GW'});

fprintf('\n');
fprintf('============================================================\n');
fprintf('FIGURE 4: INSTALLED CAPACITY BY FEDERAL STATE [GW]\n');
fprintf('============================================================\n\n');

disp(stateCapacityTable);

figure4DataCsv = ...
    fullfile( ...
        resultsFolder, ...
        'Figure_4_allocation_comparison_data.csv');

figure4DataMat = ...
    fullfile( ...
        resultsFolder, ...
        'Figure_4_allocation_comparison_data.mat');

writetable( ...
    stateCapacityTable, ...
    figure4DataCsv);

save( ...
    figure4DataMat, ...
    'stateCapacityTable');


%% ------------------------------------------------------------------------
% 4. BUILD FEDERAL-STATE OUTLINES
% -------------------------------------------------------------------------

nStates = ...
    numel(stateCodes);

stateShapes = ...
    cell(nStates, 1);

nutsID = ...
    string(dataA.nutsID);

nuts1 = ...
    extractBetween( ...
        nutsID, ...
        1, ...
        3);

for iState = 1:nStates

    idxState = ...
        nuts1 == stateCodes(iState);

    if ~any(idxState)

        error( ...
            'No NUTS3 regions found for federal state %s.', ...
            stateCodes(iState));
    end

    stateShapes{iState} = ...
        combineRegionalPolygons( ...
            dataA.lonPoly(idxState), ...
            dataA.latPoly(idxState));
end


%% ------------------------------------------------------------------------
% 5. PAPER LAYOUT
% -------------------------------------------------------------------------

% Geographic anchors mark the left end of each baseline. Their positions
% are fixed across runs, so changing a capacity only changes the bar height.
% Coordinates are longitude and latitude in degrees, in stateCodes order.
anchors = [ ...
     8.84  48.55; ... % DE1 Baden-Wuerttemberg
    11.27  48.96; ... % DE2 Bavaria
    13.17  52.75; ... % DE4 Brandenburg
     8.93  50.63; ... % DE7 Hesse
    12.30  53.72; ... % DE8 Mecklenburg-Vorpommern
     9.10  52.82; ... % DE9 Lower Saxony
     7.34  51.57; ... % DEA North Rhine-Westphalia
     7.27  50.02; ... % DEB Rhineland-Palatinate
     6.79  49.50; ... % DEC Saarland
    13.28  51.04; ... % DED Saxony
    11.38  52.08; ... % DEE Saxony-Anhalt
     9.78  54.19; ... % DEF Schleswig-Holstein
    10.98  50.85  ... % DEG Thuringia
    ];

caseColors = [ ...
    0.451  0.816  0.961; ... % Case A
    0.176  0.475  0.592; ... % Case B
    0.133  0.180  0.196];    % Case C
caseNames = {'Case A','Case B','Case C'};
mapEdge = [0.22 0.22 0.22];
barEdge = [0.18 0.18 0.18];
anchorColor = [0.88 0.349 0.537];
white = [1 1 1];

valuesGW = [capacityA, capacityB, capacityC];
if any(~isfinite(valuesGW(:))) || any(valuesGW(:) < 0)
    error('Figure 4 requires finite, nonnegative state capacities.');
end

barWidth = 0.53;            % longitude degrees
barGap = 0.137;
barStep = barWidth + barGap;
groupWidth = 3 * barWidth + 2 * barGap;
barHeightScale = 0.0175;    % latitude degrees per GW, common to all states
labelGap = 0.055;           % latitude degrees below each baseline
legendOrigin = [13.42, 50.02];

% A degree of longitude is shorter than a degree of latitude in Germany.
% Use the central latitude to correct the aspect of the geographic axes.
lonScale = cosd(51.15);
pointsPerDegree = 76;
barHeights = barHeightScale .* valuesGW;

% Include islands, the tallest bars and the full width of every group.
% Do not infer the map limits from the regional reference points.
allVertices = cellfun(@(p) p.Vertices, stateShapes, 'UniformOutput', false);
allVertices = vertcat(allVertices{:});
allVertices = allVertices(all(isfinite(allVertices),2), :);
xBounds = [min([allVertices(:,1); anchors(:,1)]) - 0.13, ...
    max([allVertices(:,1); anchors(:,1) + groupWidth; legendOrigin(1) + 1.43]) + 0.13];
yBounds = [min([allVertices(:,2); anchors(:,2) - 0.28]) - 0.12, ...
    max([allVertices(:,2); anchors(:,2) + max(barHeights,[],2)]) + 0.12];

%% ------------------------------------------------------------------------
% 6. STATE OUTLINES AND BAR GROUPS
% -------------------------------------------------------------------------

plotSize = pointsPerDegree .* [lonScale * diff(xBounds), diff(yBounds)];
fig = figure('WindowStyle', 'normal', 'Units', 'points', ...
    'Position', [36 36 plotSize], 'Color', white, 'NumberTitle', 'off', ...
    'Name', 'Figure 4 - Installed capacity by federal state');
movegui(fig, 'center');
ax = axes('Parent', fig, 'Units', 'normalized', 'Position', [0 0 1 1], ...
    'Color', white, 'SortMethod', 'childorder');
hold(ax, 'on');
axis(ax, 'off');
xlim(ax, xBounds);
ylim(ax, yBounds);
daspect(ax, [1 / lonScale, 1, 1]);
disableDefaultInteractivity(ax);
if ~isempty(ax.Toolbar)
    ax.Toolbar.Visible = 'off';
end

% Also keep the outlines of the three city states, without bar groups.
mapShapes = stateShapes;
for code = ["DE3", "DE5", "DE6"]
    inCity = nuts1 == code;
    if any(inCity)
        mapShapes{end+1,1} = combineRegionalPolygons( ...
            dataA.lonPoly(inCity), dataA.latPoly(inCity)); %#ok<SAGROW>
    end
end

for kShape = 1:numel(mapShapes)
    plot(ax, mapShapes{kShape}, 'FaceColor', 'none', ...
        'EdgeColor', mapEdge, 'LineWidth', 0.48);
end

% Scale type and markers together if MATLAB has resized the window.
drawnow;
posFig = fig.Position;
sizeFactor = min(posFig(3:4) ./ plotSize);
labelSize = 11.4 * sizeFactor;
legendSize = 12.1 * sizeFactor;

for iState = 1:nStates
    left = anchors(iState,1);
    base = anchors(iState,2);
    right = left + groupWidth;

    % Keep state boundaries from passing through the numbers.
    labelTop = base - labelGap;
    patch(ax, [left right right left], ...
        labelTop + [0.012 0.012 -0.164 -0.164], white, 'EdgeColor', 'none');

    for iCase = 1:3
        x0 = left + (iCase - 1) * barStep;
        h = barHeights(iState, iCase);
        if h > 0
            patch(ax, x0 + [0 barWidth barWidth 0], ...
                base + [0 0 h h], caseColors(iCase,:), ...
                'EdgeColor', barEdge, 'LineWidth', 0.42);
        end
        text(ax, x0 + barWidth/2, labelTop - 0.075, ...
            sprintf('%.1f', valuesGW(iState,iCase)), ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
            'FontName', 'Arial', 'FontSize', labelSize, ...
            'Color', [0.16 0.16 0.16], 'Interpreter', 'none');
    end

    plot(ax, [left right], [base base], '-', 'Color', barEdge, 'LineWidth', 0.63);
    plot(ax, left, base, 'o', 'MarkerSize', 4.3 * sizeFactor, ...
        'MarkerFaceColor', anchorColor, 'MarkerEdgeColor', 'none');
end

%% ------------------------------------------------------------------------
% 7. COMPACT LEGEND IN THE OPEN SPACE SOUTHEAST OF THE MAP
% -------------------------------------------------------------------------

% Draw the legend in map coordinates so it stays in place in the PDF.
keyHeight = 14 / pointsPerDegree;
keyWidth = keyHeight / lonScale;
for iCase = 1:3
    xKey = legendOrigin(1);
    yKey = legendOrigin(2) - (iCase - 1) * 0.27;
    patch(ax, xKey + keyWidth * [0 1 1 0], ...
        yKey + keyHeight * [-0.5 -0.5 0.5 0.5], ...
        caseColors(iCase,:), 'EdgeColor', 'none');
    text(ax, xKey + keyWidth + 0.10, yKey, caseNames{iCase}, ...
        'FontName', 'Arial', 'FontSize', legendSize, 'FontWeight', 'bold', ...
        'Color', [0.10 0.10 0.10], 'Interpreter', 'none', ...
        'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');
end

hold(ax, 'off');

%% ------------------------------------------------------------------------
% 8. VECTOR EXPORT
% -------------------------------------------------------------------------

outputFigure = fullfile(resultsFolder, 'Figure_4_allocation_comparison.pdf');
drawnow;
exportgraphics(ax, outputFigure, 'ContentType', 'vector', 'BackgroundColor', white);
fprintf('Figure 4 saved to:\n%s\n', outputFigure);


%% ========================================================================
% LOCAL FUNCTIONS
% ========================================================================

function aligned = alignToReference(data, reference)

    [isMatched, idx] = ...
        ismember( ...
            reference.nutsID, ...
            data.nutsID);

    if any(~isMatched)

        error( ...
            'Mismatch in NUTS3 IDs across allocation cases.');
    end

    aligned = ...
        data(idx, :);
end


function capacityGW = aggregateCapacityByState(data, stateCodes)

    nutsID = ...
        string(data.nutsID);

    nuts1 = ...
        extractBetween( ...
            nutsID, ...
            1, ...
            3);

    capacityGW = ...
        zeros(numel(stateCodes), 1);

    for iState = 1:numel(stateCodes)

        idxState = ...
            nuts1 == stateCodes(iState);

        capacityGW(iState) = ...
            sum( ...
                data.capacityTotal(idxState), ...
                'omitnan') ./ ...
            1e6;
    end
end


function stateShape = combineRegionalPolygons(lonCells, latCells)

    stateShape = ...
        polyshape();

    for iRegion = 1:numel(lonCells)

        regionalShape = ...
            polyshape( ...
                lonCells{iRegion}, ...
                latCells{iRegion}, ...
                'Simplify', ...
                false);

        if isempty(stateShape.Vertices)

            stateShape = ...
                regionalShape;

        else

            stateShape = ...
                union( ...
                    stateShape, ...
                    regionalShape);
        end
    end
end
