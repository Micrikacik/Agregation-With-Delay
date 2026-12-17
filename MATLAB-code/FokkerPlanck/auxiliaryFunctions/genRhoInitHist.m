function [rho, rhoInitHist] = genRhoInitHist(maxFlucts, rho, stepDelay)

% Generates initial history for density rho by adding random fluctuation of
% magnitude 'maxFlucts' to the given 'rho'. Random fluctuations are based
% on uniformly distributed random numbers.
%
% INPUT:
%   maxFlucts (nonnegative float scalar) - maximal fluctuations added to each 
%       timestep separately.
%   rho (double column vector) - column vector.
%       (represents vectorized density)
%   stepDelay (nonnegative integer scalar) - number of time steps in the
%       rhoInitHist (same as the stepDelay)
%
% OUTPUT:
%   rho (double column vector) - 'rho' with random fluctuations of
%       magnitude 'maxFlucts'.
%   rhoInitHist (double matrix) - length(rho) by stepDelay matrix, each
%       column is 'rho' with random fluctuations of magnitude 'maxFlucts'.

arguments
    maxFlucts (1,1) double {mustBeNonnegative, mustBeFinite}
    rho (:,1) double {mustBeColumn, mustBeReal, mustBeFinite}
    stepDelay (1,1) double {mustBeInteger, mustBeNonnegative, mustBeFinite}
end

N = numel(rho);

numHistColumns = stepDelay + 1;

histDims = [N, numHistColumns];
rhoInitHist = makeFlucts(maxFlucts, histDims);
rhoInitHist = rhoInitHist + rho;
rho = rhoInitHist(:,1);
rhoInitHist = rhoInitHist(:,2:end);