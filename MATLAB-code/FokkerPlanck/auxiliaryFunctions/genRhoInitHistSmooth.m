function [rho, rhoInitHist] = genRhoInitHistSmooth(maxFlucts, rho, stepDelay, gridDims, centralFreqs)

% Generates initial history for density rho by adding random 'smooth' and 
% periodic fluctuations of magnitude 'maxFlucts' to the given 'rho'.
%
% INPUT:
%   maxFlucts (nonnegative double scalar) - maximal fluctuations added to each 
%       timestep separately.
%   rho (double column vector) - column vector, must be reshapeable into an
%       array with size 'gridDims'. (represents vectorized density)
%   stepDelay (nonnegative integer scalar) - number of time steps in the
%       rhoInitHist (same as the stepDelay).
%   gridDims (positive integer vector) - dimensions of the original grid on
%       which 'rho' is defined. Noise will be 'smooth' and periodic 
%       according to this (plus in time).
%   centralFreqs (nonnegative double vector) - decides the oscillations of
%       the noise in both space and time - each element for one dimension 
%       of rhoInitHist - see 'makeFluctsSmooth.m'.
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
    gridDims double {mustBeInteger, mustBePositive, mustBeFinite, mustBeVector}
    centralFreqs double {mustBeVector, mustBeNonnegative, mustBeFinite}
end

gridDims = gridDims(:).'; % make it row
N = numel(rho);

if N ~= prod(gridDims)
    error("'rho' is not reshapable into an array of size 'gridDims' - it must contain prod(gridDims) elements.")
end

numHistColumns = stepDelay + 1;

histDims = [gridDims, numHistColumns];
rhoInitHist = reshape(makeFluctsSmooth(maxFlucts, histDims, centralFreqs), [N, numHistColumns]);
rhoInitHist = rhoInitHist + rho;
rho = rhoInitHist(:,1);
rhoInitHist = rhoInitHist(:,2:end);

