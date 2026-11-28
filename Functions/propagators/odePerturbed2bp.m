function dy = odePerturbed2bp( ~, y, mu, R, J2)
%ode_2bp ODE system for the perturbed two-body problem (Keplerian motion)
%
% PROTOTYPE
% dy = ode_2bp( t, y, mu )
%
% INPUT:
% t[1] Time (can be omitted, as the system is autonomous) [T]
% y[6x1] State of the body ( rx, ry, rz, vx, vy, vz ) [ L, L/T ]
% mu[1] Gravitational parameter of the primary [L^3/T^2]
% R[1] Radius of the primary body
% J2[1] Second zonal harmonic [ - ]
%
% OUTPUT:
% dy[6x1] Derivative of the state [ L/T^2, L/T^3 ]
%
% CONTRIBUTORS:
% Juan Luis Gonzalo Gomez
%
% VERSIONS
% 2018-09-26: First version
%
% -------------------------------------------------------------------------
% Position and velocity
r = y(1:3);
v = y(4:6);
% Distance from the primary
rnorm = norm(r);

% Contribution given by the second zonal harmonic J2
z = r(3);
J2Factor = (3/2)*(J2*mu*R^2)/rnorm^5;
J2Acceleration = J2Factor * [r(1)*(5*z^2/rnorm^2 - 1); ...
    r(2)*(5*z^2/rnorm^2 - 1); ...
    z*(5*z^2/rnorm^2 - 3)];

% Set the derivatives of the state
dy = [ v;
    (-mu/rnorm^3)*r + J2Acceleration];
end