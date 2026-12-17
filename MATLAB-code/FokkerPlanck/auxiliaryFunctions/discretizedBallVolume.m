function discrVol = discretizedBallVolume(rad, dDim)

% Calculates the number of cells (hyperrectangles) of size 'dDim' whose 
% center lies strictly inside of a ball with a radius 'rad', centered at 
% the center of the cell.
%
% INPUT:
%   rad (positive double scalar) - radius of the ball.
%   dDim (positive double vector) - dimensions of the cell.
%
% OUTPUT: 
%   discrVol (positive integer) - number of cells of size 'dDim' which have
%       the center in the ball of radius 'rad' centered at a center of some
%       cell.

arguments
    rad (1,1) double {mustBePositive, mustBeFinite}
    dDim (1,:) double {mustBePositive, mustBeFinite, mustBeRow}
end

% Construct large enough grid
gridDims = 2 * ceil(rad ./ dDim) + 1;
if isscalar(dDim)
    gridDims = [gridDims, 1]; % need 'numel(gridDims) >= 2' later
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

% Compute squared Euclidean distances of each cell 1:N
distSquared = sum((coords .* dDim).^2, 2);

% Count cells whose centers are strictly inside the ball
discrVol = sum(distSquared < rad^2);






% OLD IMPL WITH PERIODIC CALCULATIONS
%
% % construct large enough grid
% if isscalar(dDim)
%     grid = zeros(2 * ceil(rad / dDim) + 1, 1);
% else
%     grid = zeros(2 * ceil(rad ./ dDim) + 1); 
% end
% 
% gridDims = size(grid);
% nd = numel(gridDims);
% N = prod(gridDims);
% 
% % compute indices of all cells in grid
% indices = cell(1, nd);
% [indices{:}] = ind2sub(gridDims, (1:N).');
% 
% % shift the numbers so (1,1,...,1) -> (0,0,...,0) - the cell with the ball center
% coords_dist = zeros(N, nd);
% for d = 1:nd
%     coords_dist(:, d) = indices{d} - 1;
% end
% 
% % fill the grid with periodic squared distances from the ball center cell
% for i = 1:N
%     delta = min(coords_dist(i,:), gridDims - coords_dist(i,:));
%     grid(i) = sum((delta .* dDim) .^ 2);
% end
% 
% grid = sqrt(grid);
% 
% grid = grid < rad;
% 
% discrVol = sum(grid, "all");