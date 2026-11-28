function kep = car2kep(state, mu)
%CAR2KEP Transformation from Cartesian coordinates to Keplerian parameters
%   Converts a time-series state vector (position and velocity) in Cartesian 
%   coordinates into its corresponding classical Keplerian orbital elements.
%   The function assumes constant orbital parameters (a, e, i, Omega, omega)
%   evaluated at the initial epoch, while the true anomaly (theta) varies 
%   over time across the N columns. Singularities for equatorial or 
%   circular orbits are handled by setting undefined angles to zero.
%
%   Syntax:
%       kep = car2kep(state, mu)
%
%   Input arguments:
%       state (6xN double) - Orbit state vectors over time.
%                            Rows 1:3 contain Cartesian position vector components.
%                            Rows 4:6 contain Cartesian velocity vector components.
%       mu    (double)     - Gravitational parameter of the primary body.
%
%   Output arguments:
%       kep (struct) - Keplerian elements structure containing:
%               .a     - Semi-major axis [double]
%               .e     - Eccentricity magnitude [double]
%               .inc   - Orbit inclination in radians [double]
%               .Omega - Right Ascension of the Ascending Node (RAAN) in radians [double]
%               .omega - Argument of pericenter in radians [double]
%               .theta - Row vector [1 x N double] of true anomalies in radians

arguments (Input)
    state (6,:) double
    mu    (1,1) double
end

arguments (Output)
    kep (1,1) struct
end

% Define principal reference frame unit vectors
ii = [1; 0; 0];
kk = [0; 0; 1];

% Extract initial state components to evaluate constant elements
rr0 = state(1:3, 1);
vv0 = state(4:6, 1);
r0 = norm(rr0);
v0 = norm(vv0);

% Semi-major axis
a = 1 / (2/r0 - (v0 * v0)/mu);

% Specific angular momentum vector
hh = cross(rr0, vv0);
h = norm(hh);

% Eccentricity vector and magnitude
ee = cross(vv0, hh) / mu - rr0/r0;
e = norm(ee);

% Inclination angle
inc = acos(hh(3)/h);

% Line of nodes vector
temp = cross(kk, hh);
n_norm = norm(temp);

% Right Ascension of the Ascending Node (RAAN)
% Handle equatorial orbit edge case (inc = 0 or pi)
if n_norm < 1e-12
    NN = [1; 0; 0];
    Omega = 0;
else
    NN = temp / n_norm;
    if NN(2) >= 0
        Omega = acos(dot(NN, ii));
    else
        Omega = 2*pi - acos(dot(NN, ii));
    end
end

% Argument of pericenter
% Handle circular orbit edge case (e = 0)
if e < 1e-12
    omega = 0;
else
    if ee(3) >= 0
        omega = acos(dot(NN, ee) / e);
    else
        omega = 2*pi - acos(dot(NN, ee) / e);
    end
end

% Time-dependent variables extraction
rr = state(1:3, :);
vv = state(4:6, :);
r = vecnorm(rr, 2, 1);
vr = dot(vv, rr, 1) ./ r;

% Clamp cosine argument to [-1, 1] to avoid numerical imaginary roots from floating error
cos_argument = dot(rr, ee, 1) ./ (r .* e);
cos_argument = min(max(cos_argument, -1), 1); 

base_acos = acos(cos_argument);

% Preallocate true anomaly vector
theta = zeros(1, size(state, 2));

% Map true anomaly quadrants based on radial velocity sign
mask_pos = (vr >= 0);
mask_neg = (vr < 0);

theta(mask_pos) = base_acos(mask_pos);

if e < 1 % Ellipse case
    theta(mask_neg) = 2*pi - base_acos(mask_neg);
else % Hyperbola case
    theta(mask_neg) = -base_acos(mask_neg);
end

% Store calculated parameters in the output structure
kep.a = a;
kep.e = e;
kep.inc = inc;
kep.Om = Omega;
kep.om = omega;
kep.th = theta;

end
