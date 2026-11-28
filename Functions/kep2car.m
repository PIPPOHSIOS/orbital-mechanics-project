function state = kep2car(kep, mu)
%KEP2CAR Transformation from Keplerian parameters to Cartesian coordinates
%   Converts classical Keplerian orbital elements—provided either as a
%   structure or a 6-element vector—into their corresponding state vector
%   (position and velocity) in the Inertial Reference Frame. When passed as
%   a structure, the function evaluates the time-series state across N
%   columns based on the row vector of true anomalies (theta), while treating
%   the shape and orientation elements as orbital constants.
%
%   Syntax:
%       state = kep2car(kep, mu)
%
%   Input arguments:
%       kep (struct | 6x1 or 1x6 double) - Keplerian elements provided either as:
%             1. A structure containing fields:
%                .a     - Semi-major axis [double]
%                .e     - Eccentricity magnitude [double]
%                .inc   - Orbit inclination in radians [double]
%                .Omega - Right Ascension of the Ascending Node (RAAN) in radians [double]
%                .omega - Argument of pericenter in radians [double]
%                .theta - Row vector [1xN double] of true anomalies in radians
%             2. A 6-element numeric vector ordered as:
%                [a, e, inc, Omega, omega, theta]
%       mu  (1x1 double) - Gravitational parameter of the primary body.
%
%   Output arguments:
%       state (6xN double) - Orbit state vectors over time (N = 1 for vector input).
%                            Rows 1:3 contain Cartesian position vector components.
%                            Rows 4:6 contain Cartesian velocity vector components.

arguments (Input)
    kep {mustBeValidKep}
    mu  (1,1) double
end

arguments (Output)
    state (6,:) double
end

% Extract Keplerian elements from the input structure or from the input
% vector
if isstruct(kep)
    a     = kep.a;
    e     = kep.e;
    inc   = kep.inc;
    Omega = kep.Omega;
    omega = kep.omega;
    theta = kep.theta;
else
    a     = kep(1);
    e     = kep(2);
    inc   = kep(3);
    Omega = kep(4);
    omega = kep(5);
    theta = kep(6);
end

% Calculate semi-latus rectum parameter (p) handling ellipses and hyperbolas
p = a * (1 - e^2);
if e > 1 
    p = abs(a) * (e^2 - 1);
end

% Compute time-dependent orbit radius norm vector
r = p ./ (1 + e * cos(theta));

% Describe the time-dependent position and velocity vectors in the Pericenter Frame (PF)
rr_pf = [r .* cos(theta); r .* sin(theta); zeros(1, length(theta))];
vv_pf = sqrt(mu / p) * [-sin(theta); e + cos(theta); zeros(1, length(theta))];

% Compute individual passive rotation matrices for frame transformation
% 1. RAAN rotation (Omega) around the initial K-axis
R_Omega = [ cos(Omega), sin(Omega), 0;
    -sin(Omega), cos(Omega), 0;
    0,          0, 1 ];

% 2. Inclination rotation (inc) around the new line of nodes (I'-axis)
R_inc = [ 1,         0,        0;
    0,  cos(inc), sin(inc);
    0, -sin(inc), cos(inc) ];

% 3. Argument of pericenter rotation (omega) around the final angular momentum vector (K''-axis)
R_omega = [ cos(omega), sin(omega), 0;
    -sin(omega), cos(omega), 0;
    0,          0, 1 ];

% Combine rotation matrices to define transformation from Inertial to Pericenter Frame (ECI -> PF)
T = R_omega * R_inc * R_Omega;

% Inverse transformation using the transpose matrix to project coordinates into ECI frame
rr = T' * rr_pf;
vv = T' * vv_pf;

% Concatenate position and velocity matrices into the final 6xN state matrix
state = [rr; vv];

end

function mustBeValidKep(kep)
if isstruct(kep)
    requiredFields = ["a", "e", "inc", "Om", "om", "th"];
    if ~isscalar(kep) || ~all(isfield(kep, requiredFields))
        error('kep2car:InvalidStruct', ...
            'Struct input must be a scalar struct with fields: a, e, inc, Om, om, th.');
    end
elseif isnumeric(kep)
    if ~isvector(kep) || numel(kep) ~= 6
        error('kep2car:InvalidVector', ...
            'Numeric input must be a 6-element vector: [a, e, inc, Om, om, th].');
    end
else
    error('kep2car:InvalidType', ...
        'kep must be either a Keplerian struct or a 6-element numeric vector.');
end
end