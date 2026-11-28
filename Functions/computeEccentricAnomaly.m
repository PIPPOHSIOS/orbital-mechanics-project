function [E, t] = computeEccentricAnomaly(e, a, mu, t0, E0, k, N, tol)
% COMPUTEECCENTRICANOMALY Computes the eccentric anomaly E for each time step
%   Computes the eccentric anomaly E for an orbit with fixed eccentricity 
%   e, semi-major axis a, and gravitation parameter of the primary mu for
%   an array of times with N-points covering k periods of the orbit, using 
%   the Kepler's equation solver.
%   
%   Syntax:
%       E = computeEccentricAnomaly(e, a, mu, t0, E0, k)
%       E = computeEccentricAnomaly(e, a, mu, t0, E0, k, N)
%       E = computeEccentricAnomaly(e, a, mu, t0, E0, k, N, tol)
%       [E, t] = computeEccentricAnomaly(___)
%
%   Input arguments:
%       - e   (double) - Eccentricity [-]
%       - a   (double) - Semi-major axis [km]
%       - mu  (double) - Gravitational parameter of the primary [km^3/s^2]
%       - t0  (double) - Reference initial time [s]
%       - E0  (double) - Reference initial eccentric anomaly [rad]
%       - k   (double) - Number of periods of the orbit to compute [-]
%       - tol (double) - Tolerance for the solver
% 
%   Output arguments:
%       - E (1xN double) - Eccentric anomaly computed for each time step [rad]
%       - t (1xN double) - Vector of time steps used in the solver [s]

arguments (Input)
    e   (1,1) double {mustBeNonnegative, mustBeLessThan(e, 1)} % Only elliptic orbits (0 <= e < 1)
    a   (1,1) double {mustBePositive}                          % Semi-major axis must be positive
    mu  (1,1) double {mustBePositive}                          % Gravitational parameter must be positive
    t0  (1,1) double
    E0  (1,1) double
    k   (1,1) double {mustBeNonnegative}
    N   (1,1) double {mustBePositive} = 100
    tol (1,1) double = 2e-16                                   % Default tolerance in fzero

end

arguments (Output)
    E (1,:) double
    t (1,:) double
end

% Construct the time steps vector
period = 2*pi*sqrt(a^3/mu);
numRevolutions = floor(t0 / period);
t = linspace(t0, (numRevolutions + k)*period, N);

% Initialize eccentric anomalies vector
E = zeros(1, N);

for index = 1:N
    E(index) = keplersSolver(t(index), e, a, mu, t0, E0, tol);
end
end