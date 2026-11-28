function [hLine, hMarkers] = plotOrbit(state, alphaG0, orbitLineSpec, endpoints, centralBody)
%PLOTORBIT plots a 3D orbital trajectory around a central body
%   Displays a 3D orbital trajectory given the position or state vectors
%   of the spacecraft. If the central body has not been placed on the active
%   axis yet, it plots the Sun as a point or builds a 3D sphere for a planet.
%   No new figure is created, only the most relevant plot options are set.
%
%   Syntax:
%       plotOrbit(state)
%       hLine = plotOrbit(state, alphaG0, orbitLineSpec, endpoints, centralBody)
%       [hLine, hMarkers] = plotOrbit(...)
%
%   Input arguments:
%       state            (double 3xN or 6xN) - Cartesian positions (or full states) [km]
%       alphaG0          (double)            - Prime meridian / Z-rotation angle [rad]
%       orbitLineSpec    (string)            - LineSpec of the trajectory line
%       endpoints        (string)            - "none" (default), "start", "end", or "both"
%       centralBody      (string)            - Central body name (default "Earth")
%
%   Output arguments:
%       hLine            (matlab.graphics.chart.primitive.Line) - Trajectory line object
%       hMarkers         (gobjects)                             - Endpoint marker handles

arguments (Input)
    state (:, :) double
    alphaG0 (1,1) double = 0
    orbitLineSpec (1,1) string = ""
    endpoints (1,1) string {mustBeMember(endpoints, ["none", "start", "end", "both"])} = "none"
    centralBody (1,1) string {mustBeValidCentralBody} = "Earth"
end

arguments (Output)
    hLine (1,1) matlab.graphics.chart.primitive.Line
    hMarkers
end

% Extract position vectors (handles both 3xN and 6xN matrices)
if size(state, 1) == 6
    r = state(1:3, :);
elseif size(state, 1) == 3
    r = state;
else
    error('plotOrbit:InvalidInput', 'State matrix must have either 3 or 6 rows.');
end

bodyKey = lower(strtrim(centralBody));

% Plot central body once per axis
if bodyKey == "sun"
    if isempty(findobj(gca, 'Type', 'line', 'Tag', 'plotOrbit_Sun'))
        plot3(0, 0, 0, 'o', 'MarkerSize', 10, ...
            'MarkerFaceColor', [1.0 0.8 0.1], 'MarkerEdgeColor', [0.9 0.5 0.0], ...
            'HandleVisibility', 'off', 'Tag', 'plotOrbit_Sun');
    end
elseif isempty(findobj(gca, 'Type', 'surface'))
    [bodyRadius, texFile, fallbackColor] = getPlanetVisuals(bodyKey);
    [sx, sy, sz] = sphere(50);

    Rz = [cos(alphaG0), -sin(alphaG0), 0;
          sin(alphaG0),  cos(alphaG0), 0;
          0,             0,            1];

    try
        planetTexture = imread(texFile);
        X0 = -bodyRadius * sx;
        Y0 = -bodyRadius * sy;
        Z0 = -bodyRadius * sz;

        X = Rz(1,1)*X0 + Rz(1,2)*Y0;
        Y = Rz(2,1)*X0 + Rz(2,2)*Y0;
        Z = Z0;

        surf(X, Y, Z, ...
            'FaceColor', 'texturemap', 'CData', planetTexture, 'EdgeColor', 'none', ...
            'HandleVisibility', 'off');
    catch
        X0 = bodyRadius * sx;
        Y0 = bodyRadius * sy;
        Z0 = bodyRadius * sz;

        X = Rz(1,1)*X0 + Rz(1,2)*Y0;
        Y = Rz(2,1)*X0 + Rz(2,2)*Y0;
        Z = Z0;

        surf(X, Y, Z, ...
            'FaceColor', fallbackColor, 'FaceAlpha', 0.25, 'EdgeColor', 'none', ...
            'HandleVisibility', 'off');
    end
end

hold on;

% Plot the orbital path
if strlength(orbitLineSpec) == 0
    hLine = plot3(r(1, :), r(2, :), r(3, :), 'LineWidth', 1.5);
else
    hLine = plot3(r(1, :), r(2, :), r(3, :), orbitLineSpec, 'LineWidth', 1.5);
end
lineColor = hLine.Color;

% Plot departure ("start") and/or arrival ("end") points if requested
hMarkers = gobjects(0, 1);
if endpoints == "start" || endpoints == "both"
    hStart = plot3(r(1, 1), r(2, 1), r(3, 1), 'o', 'Color', lineColor, 'LineWidth', 2.0, ...
        'MarkerSize', 7, 'HandleVisibility', 'off');
    hMarkers = [hMarkers; hStart];
end
if endpoints == "end" || endpoints == "both"
    hEnd = plot3(r(1, end), r(2, end), r(3, end), 's', 'Color', lineColor, 'LineWidth', 2.0, ...
        'MarkerSize', 7, 'HandleVisibility', 'off');
    hMarkers = [hMarkers; hEnd]; 
end

% Core Axis Plot Options
grid on;
axis equal;
xlabel('x [km]'); ylabel('y [km]'); zlabel('z [km]');
view(3);

end

function mustBeValidCentralBody(body)
validBodies = ["sun", "mercury", "venus", "earth", "mars", ...
    "jupiter", "saturn", "uranus", "neptune", "pluto", "moon"];
key = lower(strtrim(body));
if ~ismember(key, validBodies)
    error('plotOrbit:InvalidCentralBody', ...
        'centralBody must be one of: %s.', strjoin(validBodies, ', '));
end
end

function [radius, texFile, fallbackColor] = getPlanetVisuals(bodyKey)
% Planet mean radius identifiers in astroConstants.m:
%   21: Mercury, 22: Venus, 23: Earth, 24: Mars, 25: Jupiter,
%   26: Saturn, 27: Uranus, 28: Neptune, 29: Pluto, 30: Moon
    switch bodyKey
        case "mercury"
            radius = astroConstants(21); %[cite: 1]
            texFile = "MercuryTexture.jpg";
            fallbackColor = [0.6 0.6 0.6];
        case "venus"
            radius = astroConstants(22); %[cite: 1]
            texFile = "VenusTexture.jpg";
            fallbackColor = [0.9 0.7 0.4];
        case "earth"
            radius = astroConstants(23); %[cite: 1]
            texFile = "EarthTexture.jpg";
            fallbackColor = [0 0.447 0.741];
        case "mars"
            radius = astroConstants(24); %[cite: 1]
            texFile = "MarsTexture.jpg";
            fallbackColor = [0.8 0.3 0.15];
        case "jupiter"
            radius = astroConstants(25); %[cite: 1]
            texFile = "JupiterTexture.jpg";
            fallbackColor = [0.8 0.6 0.4];
        case "saturn"
            radius = astroConstants(26); %[cite: 1]
            texFile = "SaturnTexture.jpg";
            fallbackColor = [0.9 0.8 0.5];
        case "uranus"
            radius = astroConstants(27); %[cite: 1]
            texFile = "UranusTexture.jpg";
            fallbackColor = [0.5 0.8 0.9];
        case "neptune"
            radius = astroConstants(28); %[cite: 1]
            texFile = "NeptuneTexture.jpg";
            fallbackColor = [0.2 0.4 0.9];
        case "pluto"
            radius = astroConstants(29); %[cite: 1]
            texFile = "PlutoTexture.jpg";
            fallbackColor = [0.7 0.6 0.5];
        case "moon"
            radius = astroConstants(30); %[cite: 1]
            texFile = "MoonTexture.jpg";
            fallbackColor = [0.65 0.65 0.65];
        otherwise
            error('plotOrbit:UnknownBody', 'Unsupported central body "%s".', bodyKey);
    end
end