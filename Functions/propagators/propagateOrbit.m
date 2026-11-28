function state = propagateOrbit(initialState, timeSpan, mu, varargin)
%PROPAGATEORBIT is an orbit propagator
%   Propagates an orbit given an initial state (position and velocity
%   vector) of a spacecraft for each timestep defined in timeSpan vector,
%   or over [0, tof] when a scalar numeric time of flight is provided.
%   The orbit can be propagated even with the initial keplerian parameters
%   by using a structure.
%
%   Syntax:
%       state = propagateOrbit(initialState, timeSpan, mu)
%       state = propagateOrbit(initialState, tof, mu)
%       state = propagateOrbit(initialState, timeSpan, mu, 'unperturbed')
%       state = propagateOrbit(initialState, timeSpan, mu, 'unperturbed', absTol, relTol)
%       state = propagateOrbit(initialState, timeSpan, mu, 'perturbed', R, J2, ___)
%       state = propagateOrbit(initialKep, ___)
%
%   Input arguments:
%       - initialState (6x1 double OR struct) - Cartesian initial state of the spacecraft
%       - timeSpan     (1xN double OR 1x1 double) - Time vector [s] or scalar tof [s]
%       - mu           (double) - Gravitational parameter of the primary body
%       - varargin              - Holds the following optional variables:
%           - propagatorType   (string) - Type of propagator, between "unperturbed" and "perturbed"
%           - R                (double) - Radius of the primary body
%           - J2               (double) - Second zonal harmonic of the primary
%           - absTol           (double) - Absolute tolerance of the integrator
%           - relTol           (double) - Relative tolerance of the integrator
%
%   Output arguments:
%       - state        (6xN double) - Cartesian state of the spacecraft over time

arguments (Input)
    initialState
    timeSpan     (1, :) double {mustBeReal, mustBeFinite}
    mu           (1, 1) double {mustBePositive, mustBeFinite}
end

arguments (Repeating)
    varargin
end

% Convert scalar numeric tof into a [0, tof] time span
if isscalar(timeSpan)
    timeSpan = [0, timeSpan];
end

% Check if the input is a Keplerian structure and convert if necessary
if isstruct(initialState)
    % Convert the keplerian parameters to a state vector
    y0 = kep2car(initialState, mu);
else
    % State vector case
    % Ensure a Cartesian double array is formatted correctly
    if ~isnumeric(initialState) || ~isequal(size(initialState), [6 1])
        error('propagateOrbit:InvalidInput', 'initialState must be either a 6x1 double vector or a Keplerian struct.');
    end

    y0 = initialState;
end

% Set default values for optional arguments
propagatorType = 'unperturbed';
absTol         = 1e-14;
relTol         = 1e-13;

% Parse varargin dynamically based on input length and propagator type
nArgs = length(varargin);

if nArgs >= 1
    propagatorType = string(varargin{1});
end

% Selector logic for the ODE derivative function
switch propagatorType
    case 'unperturbed'
        % Syntax mapping: varargin = {propagatorType, absTol, relTol}
        if nArgs >= 2, absTol = varargin{2}; end
        if nArgs >= 3, relTol = varargin{3}; end

        odeFunction = @(t, y) ode2bp(t, y, mu);

    case 'perturbed'
        % For perturbed mode, R and J2 are strictly required positional inputs
        if nArgs < 3
            error('propagateOrbit:MissingPerturbationArgs', ...
                'When using "perturbed" propagator, you must supply primary radius (R) and J2 coefficient.');
        end

        R  = varargin{2};
        J2 = varargin{3};

        % Syntax mapping: varargin = {propagatorType, R, J2, absTol, relTol}
        if nArgs >= 4, absTol = varargin{4}; end
        if nArgs >= 5, relTol = varargin{5}; end

        odeFunction = @(t, y) odePerturbed2bp(t, y, mu, R, J2);

    otherwise
        error('propagateOrbit:InvalidType', 'propagatorType must be "unperturbed" or "perturbed".');
end

% Set options for the ODE solver
options = odeset('RelTol', relTol, 'AbsTol', absTol);

% Integration
[~, state] = ode113(odeFunction, timeSpan, y0, options);

% Transpose output so position and velocity are column vectors at each
% timestep t
state = state';
end