function E = keplersSolver(t, e, a, mu, t0, E0, tol)
% KEPLERSSOLVER Implements a Kepler's equation solver
%   Note that the eccentric anomaly E returned is considered 0 at the
%   initial time t0, so E after time (t - t0) is returned. Adding the 
%   initial eccentric anomaly E0 to the returned result yields the  
%   eccentric anomaly E after time t has passed (E = E0 at time t0).
%
%   Syntax:
%       E = keplersSolver(t, e, a, mu, t0, E0)
%       E = keplersSolver(t, e, a, mu, t0, E0, tol)
%
%   Input arguments:
%       - t (double) - Time [s]
%       - e (double) - Eccentricity [-]
%       - a (double) - Semi-major axis [km]
%       - mu (double) - Gravitational parameter of the primary [km^3/s^2]
%       - t0 (double) - Reference initial time [s]
%       - E0 (double) - Reference initial eccentric anomaly [rad]
%       - tol (double) - Tolerance for the solver
% 
%   Output arguments:
%       - E (double) - Eccentric anomaly [rad]

% Input validation
arguments (Input)
    t   (1,1) double
    e   (1,1) double {mustBeNonnegative, mustBeLessThan(e, 1)} % Only elliptic orbits (0 <= e < 1)
    a   (1,1) double {mustBePositive}                          % Semi-major axis must be positive
    mu  (1,1) double {mustBePositive}                          % Gravitational parameter must be positive
    t0  (1,1) double
    E0  (1,1) double
    tol (1,1) double = 2e-16                                   % Default tolerance in fzero
end

% Output validation
arguments (Output)
    E (1,1) double
end

% Mean motion
n = sqrt(mu/a^3);

% Improve the numerical behavior of the function by discounting the
% complete number of revolutions and solve the Kepler's equation for the
% remaining time

% Reduce time t to a full number of orbit plus a remainder, so we can get
% the remainder time as if it were in the first revolution:
% t = numRevolutions * period + tBar
period = 2*pi/n;
numRevolutions = floor(t / period);
tBar = t - numRevolutions * period;

% Normalize t0 in an orbital period
numRevolutions0 = floor(t0 / period);
t0Bar = t0 - numRevolutions0 * period;
elapsedTimeBar = tBar - t0Bar;

% Implement Kepler's equation
% f(E) = E - e*sin(E) - E0 + e*sin(E0) - n*(t - t0) = 0;
E0Bar = wrapTo2Pi(E0);
keplerFunc = @(anomaly) anomaly - e*sin(anomaly) - E0Bar + e*sin(E0Bar) - n*elapsedTimeBar;

% Good initial guess for the root
MGuess = n*tBar;
% EGuess = MGuess + (e*sin(MGuess)) / (1 - sin(MGuess + e) + sin(MGuess));
% From the Curtis' book [Appendix D.11, Algorithm 3.1, page e40]
if MGuess < pi
    EGuess = MGuess + e/2;
else
    EGuess = MGuess - e/2;
end

% Use fzero to find the root of the Kepler's equation using the informed
% guess
options = optimset('TolX', tol, 'Display', 'off'); 
Ebar = fzero(keplerFunc, EGuess, options);

% Add the complete number of orbits to the solution
E = numRevolutions*2*pi + Ebar;
end