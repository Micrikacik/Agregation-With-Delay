function [theta, intCounts] = computeIntRadTheta(x, intRad, volume, boundConds)
    
arguments
    x 
    intRad = getIntRad(size(x, 2))
    volume = 1
    boundConds = "Periodic"
end

N = size(x, 1);
d = size(x, 2);

switch boundConds
    case "Periodic"
        D = torusDistances(x);
    case "Reflective"
    case "NoBoundary"
        D = distances(x);
    otherwise
        error("BCs not implemented")
end

kappa = pi^(d/2) / gamma(d / 2 + 1);    % volume of a unit d-ball
W_norm = kappa * intRad^d;              % W_norm to normalize W
intCounts = sum((D < intRad), 2);
theta = intCounts / W_norm / N * volume;