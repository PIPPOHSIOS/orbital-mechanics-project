function porkchopPlot(deltaV, departureTimes, arrivalTimes, threshold, levels, showIsochrones, numIsochrones)
%PORKCHOPPLOT Plot a porkchop delta-v contour map with datetime axes
%   Generates a filled contour plot of total transfer delta-v over MJD2000
%   departure and arrival time grids with formatted calendar date ticks
%   and optional round-valued constant time-of-flight (isochrone) contour lines.
%
%   Syntax:
%       porkchopPlot(deltaV, departureTimes, arrivalTimes)
%       porkchopPlot(deltaV, departureTimes, arrivalTimes, threshold, levels)
%       porkchopPlot(deltaV, departureTimes, arrivalTimes, threshold, levels, showIsochrones, numIsochrones)
%
%   Input arguments:
%       deltaV         (NxM double)  - Matrix of total transfer delta-v values
%                                      [km/s] across departure (rows) and
%                                      arrival (columns).
%       departureTimes (NxM double)  - Matrix of departure epochs in MJD2000
%                                      [days since J2000].
%       arrivalTimes   (NxM double)  - Matrix of arrival epochs in MJD2000
%                                      [days since J2000].
%       threshold      (1x1 double)  - Maximum allowed total delta-v [km/s].
%                                      Samples above this value are discarded.
%       levels         (1x1 double)  - Number of filled delta-v contour levels
%                                      (0 draws filled contours without lines).
%       showIsochrones (1x1 logical) - Toggle isochrone lines on/off (default false).
%       numIsochrones  (1x1 double)  - Target number of round-valued isochrone
%                                      lines (constant time of flight [days]).

arguments (Input)
    deltaV         (:, :) double
    departureTimes (:, :) double
    arrivalTimes   (:, :) double
    threshold      (1, 1) double {mustBePositive} = 15
    levels         (1, 1) double {mustBeFinite, mustBeNonnegative} = 20
    showIsochrones (1, 1) logical = false
    numIsochrones  (1, 1) double {mustBeInteger, mustBePositive} = 5
end

% If the total deltaV is higher than a certain threshold, then
% discard the value
isOverTreshold = deltaV > threshold;
deltaV(isOverTreshold) = nan;

% Reference epoch for MJD2000 (J2000: 01-Jan-2000 12:00:00)
mjd2000Epoch = datetime(2000, 1, 1, 12, 0, 0);

% Time of flight [days] across the grid (includes zero and negative values)
tofGrid = arrivalTimes - departureTimes;

% Get minimum delta-v departure and arrival time
[dvMin, minIdx] = min(deltaV(:), [], 'omitnan');
[i, j] = ind2sub(size(deltaV), minIdx);

figure;
ax = gca;
hold(ax, 'on');

if levels == 0
    [~, hFill] = contourf(ax, departureTimes, arrivalTimes, deltaV, 20);
    hFill.LineStyle = 'none';
else
    [~, hFill] = contourf(ax, departureTimes, arrivalTimes, deltaV, levels);
end

% Lock color limits to deltaV range so isochrones don't alter the colorbar scale
dvMax = max(deltaV(:), [], 'omitnan');
if isfinite(dvMin) && isfinite(dvMax) && dvMax > dvMin
    clim(ax, [dvMin, dvMax]);
end

% Plot point of minimum delta-v if a valid minimum exists
if ~isnan(dvMin)
    plot(ax, departureTimes(i, j), arrivalTimes(i, j), 'r.', 'MarkerSize', 20);
end

% Plot round constant time-of-flight lines across the full tofGrid range
if showIsochrones
    tofMin = min(tofGrid(:), [], 'omitnan');
    tofMax = max(tofGrid(:), [], 'omitnan');

    if isfinite(tofMin) && isfinite(tofMax) && tofMax > tofMin
        rawLevels = linspace(tofMin, tofMax, numIsochrones);
        roundStep = 15;
        isoLevels = unique(round(rawLevels / roundStep) * roundStep);
    elseif isfinite(tofMin)
        isoLevels = round(tofMin / 15) * 15;
    else
        isoLevels = [];
    end

    if ~isempty(isoLevels)
        if isscalar(isoLevels)
            isoArg = [isoLevels, isoLevels];
        else
            isoArg = isoLevels;
        end

        [C_iso, hIso] = contour(ax, departureTimes, arrivalTimes, tofGrid, isoArg, ...
            'w', 'LineStyle', '-', 'LineWidth', 1.0, ...
            'HandleVisibility', 'off');

        if ~isempty(C_iso) && size(C_iso, 1) == 2
            clabel(C_iso, hIso, 'Color', 'w', 'FontSize', 9, 'LabelSpacing', 150);
        end
    end
end

xlabel(ax, "Departure Time");
ylabel(ax, "Arrival Time");
xlim(ax, [departureTimes(1, 1) departureTimes(end, 1)]);
ylim(ax, [arrivalTimes(1, 1) arrivalTimes(1, end)]);
grid on;
title(ax, "Pork Chop Plot");

c = colorbar(ax);
c.Title.String = '\Deltav [km/s]';

% Map numeric MJD2000 tick positions back to formatted datetime labels
depTicks = xticks(ax);
validDep = (depTicks >= departureTimes(1, 1)) & (depTicks <= departureTimes(end, 1));
xticks(ax, depTicks(validDep));
xticklabels(ax, string(mjd2000Epoch + days(depTicks(validDep)), "dd-MMM-yyyy"));

arrTicks = yticks(ax);
validArr = (arrTicks >= arrivalTimes(1, 1)) & (arrTicks <= arrivalTimes(1, end));
yticks(ax, arrTicks(validArr));
yticklabels(ax, string(mjd2000Epoch + days(arrTicks(validArr)), "dd-MMM-yyyy"));
end