
function discrVol = discretizedBallVolume(rad, dDim)

% Calculates the number of cells (hyperrectangles) of size 'dDim'
% whose centers lie strictly inside a ball of radius 'rad'.

arguments
    rad (1,1) double {mustBePositive, mustBeFinite}
    dDim (1,:) double {mustBePositive, mustBeFinite}
end

% Construct a sufficiently large grid
gridDims = 2 * ceil(rad ./ dDim) + 1;

% Handle the one-dimensional case
if isscalar(dDim)
    gridDims = [gridDims, 1];
end

N = prod(gridDims);
nDim = numel(dDim);

% Compute coordinates relative to the center cell
indices = cell(1, nDim);
[indices{:}] = ind2sub(gridDims, (1:N).');

centerIdx = ceil(gridDims(1:nDim) / 2);

coords = zeros(N, nDim);

for dim = 1:nDim
    coords(:, dim) = indices{dim} - centerIdx(dim);
end

% Compute squared Euclidean distances
distSquared = sum((coords .* dDim).^2, 2);

% Count cells whose centers are strictly inside the ball
discrVol = sum(distSquared < rad^2);

end
