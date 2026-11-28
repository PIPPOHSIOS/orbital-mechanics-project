function plotGroundTrack(lon, lat, trackColor)
%PLOTGROUNDTRACK plot the ground track
%   Display the ground track plot given the longitude and latitude values
%   that the spacecraft has at each time step.
%   No new figure is created, only the most relevant plot options are set,
%   such as:
%   YDir, xlim, ylim, xlabel, ylabel, 
%
%   Syntax:
%       plotGroundTrack(lon, lat)
%       plotGroundTrack(lon, lat, trackColor)
%
%   Input arguments:
%       lon        (double 1xN) - Longitudes of the spacecraft at each timestep
%       lat        (double 1xN) - Latitudes of the spacecraft at each timestep
%       trackColor (string)     - Color of the ground track plot lines

arguments (Input)
    lon (1,:) double
    lat (1,:) double
    trackColor (1,1) string = 'g'
end

lonDeg = rad2deg(wrapToPi(lon));
latDeg = rad2deg(wrapToPi(lat));

% Detect where the longitude wraps around (close to 360 degree jump)
threshold = 300;
jumpIndices = find(abs(diff(lonDeg)) > threshold);

% If no jumps are detected, use the original vectors
if isempty(jumpIndices)
    lonDegPlot = lonDeg;
    latDegPlot = latDeg;
else
    % Allocate new vectors with extra space for the NaNs
    numJumps = length(jumpIndices);
    lonDegPlot = zeros(1, length(lonDeg) + numJumps);
    latDegPlot = zeros(1, length(latDeg) + numJumps);
    
    % Fill vectors and inject NaNs at the jump points
    startIdx = 1;
    startIdxPlot = 1;
    
    for jumpIdx = 1:numJumps
        endIdx = jumpIndices(jumpIdx);
        segmentLength = endIdx - startIdx + 1;
    
        % Copy the valid segment
        lonDegPlot(startIdxPlot:startIdxPlot + segmentLength - 1) = lonDeg(startIdx:endIdx);
        latDegPlot(startIdxPlot:startIdxPlot + segmentLength - 1) = latDeg(startIdx:endIdx);
        
        % Insert the NaN line break
        lonDegPlot(startIdxPlot + segmentLength) = NaN;
        latDegPlot(startIdxPlot + segmentLength) = NaN;
    
        % Update indices
        startIdx = endIdx + 1;
        startIdxPlot = startIdxPlot + segmentLength + 1;
    end

    % Copy the final remaining segment
    lonDegPlot(startIdxPlot:end) = lonDeg(startIdx:end);
    latDegPlot(startIdxPlot:end) = latDeg(startIdx:end);
end

% Plot Earth's image as background
% Check if there's already a Earth surface plot on this axis
if isempty(findobj(gca, 'Type', 'image'))
    earthImage = imread('EarthTexture.jpg');
    image('XData', [-180 180], 'YData', [-90 90], 'CData', flipud(earthImage));
end

hold on;

% Plot the path
plot(lonDegPlot, latDegPlot, 'Color', trackColor, 'LineWidth', 1.2);
% Plot the starting point
plot(lonDegPlot(1), latDegPlot(1), 'o', 'Color', trackColor, ...
    'LineWidth', 2.5, 'MarkerSize', 12, 'HandleVisibility', 'off');
% Plot the ending point with a square
plot(lonDegPlot(end), latDegPlot(end), 's', 'Color', trackColor, ...
    'LineWidth', 2.5, 'MarkerSize', 12, 'HandleVisibility', 'off');

% Plot options
set(gca, 'YDir', 'normal');
xticks(-180:30:180);
yticks(-90:30:90);
xlim([-180 180]); ylim([-90 90]);
xlabel('Longitude [deg]'); ylabel('Latitude [deg]');

end