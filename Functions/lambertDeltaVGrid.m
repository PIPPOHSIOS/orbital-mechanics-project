function [deltaV, depGrid, arrGrid] = lambertDeltaVGrid(departureBody, arrivalBody, ...
    earliestDeparture, latestDeparture, earliestArrival, latestArrival, ...
    timeResolution, launcherConstraint)
%COMPUTEDELTAVGRID Build a delta-v grid over departure and arrival windows
%   Evaluates two-impulse Sun-centered Lambert transfer costs across sampled
%   departure and arrival epochs between two planetary bodies using analytical
%   ephemerides.
%   For each valid departure/arrival pair with positive time of flight, the
%   function computes both planetary states, solves Lambert's problem, and
%   records the sum of departure and arrival burn magnitudes.
%
%   Syntax:
%       deltaV = computeDeltaVGrid(departureBody, arrivalBody, earliestDeparture, latestDeparture, earliestArrival, latestArrival, timeResolution)
%
%   Input arguments:
%       departureBody     (1x1 double)   - Body ID for the departure planet
%                                          (1: Mercury, ..., 10: Sun, as in uplanet.m).
%       arrivalBody       (1x1 double)   - Body ID for the arrival planet
%                                          (1: Mercury, ..., 10: Sun, as in uplanet.m).
%       earliestDeparture (1x1 datetime) - Earliest departure epoch.
%       latestDeparture   (1x1 datetime) - Latest departure epoch.
%       earliestArrival   (1x1 datetime) - Earliest arrival epoch.
%       latestArrival     (1x1 datetime) - Latest arrival epoch.
%       timeResolution    (1x1 double)   - Sampling step size [days] used to
%                                          discretize both MJD time windows.
%       launcherConstraint (1x1 double)  - Maximum hyperbolic excess
%                                          velocity [km/s] allowed by the
%                                          launcher. If the value is zero
%                                          then the constraint is ignored.
%
%   Output arguments:
%       deltaV (NxM double) - Matrix of total transfer delta-v magnitudes
%                             across departure indices (rows) and arrival
%                             indices (columns).
%       depTimes (Nx1 datetime) - Departure epoch for each row.
%       arrTimes (Mx1 datetime) - Arrival epoch for each column.

arguments (Input)
    departureBody     (1, 1) double {mustBeInteger, mustBeGreaterThanOrEqual(departureBody, 1), mustBeLessThanOrEqual(departureBody, 10)}
    arrivalBody       (1, 1) double {mustBeInteger, mustBeGreaterThanOrEqual(arrivalBody, 1), mustBeLessThanOrEqual(arrivalBody, 10)}
    earliestDeparture (1, 1) datetime
    latestDeparture   (1, 1) datetime
    earliestArrival   (1, 1) datetime
    latestArrival     (1, 1) datetime
    timeResolution    (1, 1) double {mustBePositive, mustBeFinite}
    launcherConstraint (1, 1) double {mustBeNonnegative, mustBeFinite} = 0
end

arguments (Output)
    deltaV  (:, :) double
    depGrid (:, :) double
    arrGrid (:, :) double
end

if earliestArrival <= earliestDeparture
    error("Earliest arrival must occur after the earliest departure.");
end
if latestDeparture >= latestArrival
    error("Latest departure must occur before the latest arrival.");
end

% Convert datetimes to Modified Julian-date for propagation
earliestDepMJD2000 = date2mjd2000(datevec(earliestDeparture));
latestDepMJD2000 = date2mjd2000(datevec(latestDeparture));
earliestArrMJD2000 = date2mjd2000(datevec(earliestArrival));
latestArrMJD2000 = date2mjd2000(datevec(latestArrival));

% Sample each window on the requested time grid
depTimes = earliestDepMJD2000:timeResolution:latestDepMJD2000;
arrTimes = earliestArrMJD2000:timeResolution:latestArrMJD2000;
[depGrid, arrGrid] = ndgrid(depTimes, arrTimes);

% Allocate the full departure-arrival delta-v table
deltaV = nan(numel(depTimes), numel(arrTimes));

% Sweep all departure times and nested arrival times
for i = 1:numel(depTimes)
    depTime = depTimes(i);

    % Skip infeasible arrival times before the chosen departure
    for j = 1:numel(arrTimes)
        arrTime = arrTimes(j);

        % You can't go back in time
        % TODO: maybe there's a more efficient way to do this
        if depTime >= arrTime
            continue;
        end

        % Get the total deltaV of the transfer arc
        [deltaVTot, deltaV1T, ~] = lambertDeltaV(departureBody, arrivalBody, depTime, arrTime);
    
        % Discard values outside the given launcher constraint
        if launcherConstraint ~= 0 && norm(deltaV1T) > launcherConstraint
            continue;
        end

        deltaV(i, j) = deltaVTot;
    end
end

end