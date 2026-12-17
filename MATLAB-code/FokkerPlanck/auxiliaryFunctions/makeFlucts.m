function [flucts] = makeFlucts(maxFlucts, gridDims)

% Creates random fluctuations based on uniformly distributed random numbers
% with last dimension being temporal. Each timestep - slice with length 1 
% in the last dimension (i.e. flucts(:,:,...,:,i)) has infinity norm 
% exactly 'maxFlucts' and mean equal to 0.
%
% INPUT:
%   maxFlucts (nonnegative double) - the maximal fluctuation magnitude 
%       (or infinity norm) in each timestep. The maximum is always reached
%       in at least one point.
%   gridDims (positive integer vector) - vector of dimensions (or size) of 
%       the resulting fluctuations. It should have at least 2 elements to
%       account for the time dimension.
%
% OUTPUT:
%   flucts (double array) - resulting array of random fluctuations, with 
%       last dimension being temporal.

arguments
    maxFlucts (1,1) double {mustBeNonnegative, mustBeFinite}
    gridDims double {mustBePositive, mustBeInteger, mustBeFinite, mustBeVector}
end

nd = numel(gridDims);

if nd <= 1
    error("'gridDims' should have at least 2 elements to account for the time dimension.")
end

vecdim = 1:(nd-1);

flucts = rand(gridDims);

flucts = flucts - mean(flucts, vecdim);
maxf = max(abs(flucts), [], vecdim);
nonzero = maxf > 0;

scale = zeros(size(maxf));
scale(nonzero) = maxFlucts ./ maxf(nonzero);

flucts = flucts .* scale;
