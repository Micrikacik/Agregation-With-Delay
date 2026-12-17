function flucts = makeFluctsSmooth(maxFlucts, gridDims, centralFreqs)

% Creates random 'smooth' and periodic fluctuations, with maximal value 
% (or magnitude) being 'maxFlucts' and with overall mean 0.
%
% INPUT:
%   maxFlucts (nonnegative double) - the maximal fluctuation magnitude 
%       (or infinity norm) of the whole fluctuation array. The maximum is 
%       always reached in at least one point.
%   gridDims (positive integer vector) - vector of dimensions (or size) of 
%       the resulting fluctuations.
%   centralFreqs (nonnegative double vector) - decides the oscillations of
%       the noise in separate dimensions - each element for one dimension 
%       of 'flucts' - see 'randSmoothFFT.m'.
%
% OUTPUT:
%   flucts (double array) - resulting array of random 'smooth' and periodic
%       fluctuations.

arguments
    maxFlucts (1,1) double {mustBeNonnegative, mustBeFinite}
    gridDims double {mustBePositive, mustBeInteger, mustBeFinite, mustBeVector}
    centralFreqs double {mustBeVector, mustBeNonnegative, mustBeFinite}
end

flucts = randSmoothFFT(gridDims, centralFreqs);
flucts = flucts - mean(flucts, "all");
maxf = max(abs(flucts), [], "all");
if maxf > 0
    flucts = flucts / maxf * maxFlucts;
end
