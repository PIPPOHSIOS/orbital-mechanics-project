function [alpha, delta, lon, lat] = groundTrack(state, thetaG0, time, omegaE)
%GROUNDTRACK computes the ground track of an orbit
%
%   Syntax:
%       [alpha, delta, lon, lat] = groundTrack(state, thetaG0, time, omegaE)
%
%   Input arguments:
%       - state    (double 6xN) - Cartesian state of the orbit
%       - thetaG0  (double)     - Longitude of Greenwich meridian at initial time t0
%       - time     (double 1xN) - Vector of times at which the ground track will be computed
%       - omegaE   (double)     - Rotation of the Earth around its axis
%
%   Output arguments:
%       - alpha (double 1xN) - Right ascension in Earth Centered Equatorial Inertial frame
%       - delta (double 1xN) - Declination in Earth Centered Equatorial Inertial frame
%       - lon   (double 1xN) - Longitude with respect to rotating Earth (0 deg at Greenwich meridian) [rad]
%       - lat   (double 1xN) - Latitude with respect to rotating Earth [rad]

arguments (Input)
    state   (6,:) double
    thetaG0 (1,1) double
    time    (1,:) double
    omegaE  (1,1) double
end

arguments (Output)
    alpha (1,:) double
    delta (1,:) double
    lon   (1,:) double
    lat   (1,:) double
end

% The state of the orbit is in the Earth Centered Equatorial Inertial frame
% Extract position vector from the state vector
% 1st to 3rd row is position vector, all the columns are the different time
% steps
position = state(1:3, :);
r = vecnorm(position, 2, 1);
x = position(1, :);
y = position(2, :);
z = position(3, :);

% Right ascension
alpha = atan2(y, x);

% Declination
delta = asin(z ./ r);

% Longitude of Greenwich
t0 = time(1);
thetaG = thetaG0 + omegaE * (time - t0);

% Longitude
lon = alpha - thetaG;

% Latitude
lat = delta;
end