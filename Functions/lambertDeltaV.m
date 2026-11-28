function [deltaV, deltaV1, deltaV2] = lambertDeltaV(departureBody, arrivalBody, t1MJD2000, t2MJD2000)
%LAMBERTDELTAV Compute total two-impulse delta-v for a Lambert transfer
%   Evaluates the two-impulse transfer cost [km/s] between two celestial
%   bodies at specified MJD2000 departure and arrival epochs using analytical
%   ephemerides (`uplanet`), Keplerian-to-Cartesian conversion (`kep2car`),
%   and Lambert's problem solver (`lambertMR`).
%
%   Syntax:
%       deltaV = lambertDeltaV(departureBody, arrivalBody, t1MJD2000, t2MJD2000)
%
%   Input arguments:
%       departureBody (1x1 double) - Body ID for the departure body
%                                    (1: Mercury, ..., 10: Sun, as in `uplanet`).
%       arrivalBody   (1x1 double) - Body ID for the arrival body
%                                    (1: Mercury, ..., 10: Sun, as in `uplanet`).
%       t1MJD2000     (1x1 double) - Departure epoch in MJD2000 [days since J2000].
%       t2MJD2000     (1x1 double) - Arrival epoch in MJD2000 [days since J2000].
%
%   Output arguments:
%       deltaV  (1x1 double) - Total transfer delta-v magnitude [km/s]
%                              (sum of departure and arrival impulse norms).
%       deltaV1 (Nx1 double) - Transfer velocity at the initial point of
%                              the transfer arc [km/s]
%       deltaV2 (Nx1 double) - Transfer velocity at the final point of the 
%                              transfer arc [km/s]

arguments (Input)
    departureBody (1, 1) double {mustBeInteger, mustBeGreaterThanOrEqual(departureBody, 1), mustBeLessThanOrEqual(departureBody, 10)}
    arrivalBody   (1, 1) double {mustBeInteger, mustBeGreaterThanOrEqual(arrivalBody, 1), mustBeLessThanOrEqual(arrivalBody, 10)}
    t1MJD2000     (1, 1) double {mustBePositive}
    t2MJD2000     (1, 1) double {mustBePositive}
end

arguments (Output)
    deltaV  (1, 1) double
    deltaV1 (:, 1) double
    deltaV2 (:, 1) double
end

% Get state of departure body
[kep1, muSun] = uplanet(t1MJD2000, departureBody);
state1 = kep2car(kep1, muSun);
r1 = state1(1:3);
v1 = state1(4:6);

% Get state of arrival body
kep2 = uplanet(t2MJD2000, arrivalBody);
state2 = kep2car(kep2, muSun);
r2 = state2(1:3);
v2 = state2(4:6);

% Solve Lambert's problem
tof = (t2MJD2000 - t1MJD2000) * 86400; % [s]
[~, ~, ~, errid, v1T, v2T, ~, ~] = lambertMR(r1, r2, tof, muSun, 0, 0, 0, 2);
v1T = v1T';
v2T = v2T';

if errid ~= 0 && errid ~= 4
    error("The was an error in the Lambert Solver.");
end

% Combine departure and arrival burn magnitudes
deltaV1 = v1T - v1;
deltaV2 = v2 - v2T;
deltaV = norm(deltaV1) + norm(deltaV2);
end