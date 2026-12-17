function [A, distM] = makeFPMatricesOpt(gridDims, domainDims, boundConds, stencil)

% Creates a disscretization matrix 'A' based on the 'stencil' together with a
% matrix of distances 'ditM'
%
% INPUT:
%   gridDims (positive integer vector) - dimensions of the discretization
%       grid.
%   domainDims (posistive double vector) - dimension of a domain we solve
%       the PDE on.
%   boundConds (string) - boundary conditions, can be one of:
%           "Periodic"
%           "Reflective" (NOT IMPLEMENTED)
%   stencil (double array) - stencil of the discretization, should include
%       the division by the stepsize. The exact values in this array are
%       used in the matrix 'A'.
%
% OUTPUT:
%   A (double matrix) - matrix of the vectorized discretization, in the
%       sense A * rho is the discretization, if we use vectorized rho. 
%       Its size is prod(gridDims) by prod(gridDims). 
%       It is filled with the entries of 'stencil'.
%   distM (double matrix) - matrix of distances. It is strucctured in the
%       simmilar manner as 'A', meaning the (i,j)-th element is the
%       (periodic) distance of the centers of cells corresponding to the
%       i-th and j-th positions of the vectorized density rho.

arguments
    gridDims double {mustBeInteger, mustBePositive, mustBeVector}
    domainDims double {mustBePositive, mustBeVector} = ones(size(gridDims))
    boundConds (1,1) string = "Periodic"
    stencil double = makeStencil(gridDims, domainDims)
end

if boundConds ~= "Periodic"
    error("Only periodic boundary conditions are currently supported.");
end

nd = numel(gridDims);

if isscalar(gridDims)
    gridDims = [gridDims, 1];
end
if isscalar(domainDims)
    domainDims = [domainDims, 1];
end

if length(domainDims) ~= length(gridDims)
    error("'domainDims' and 'gridDims' do not match.");
end

N = prod(gridDims);
K = numel(stencil);
stencilDims = size(stencil);

nds = numel(stencilDims);
if nds < nd
    stencilDims = [stencilDims, ones(1, nd - nds)];
end

% Coordinates of all grid points in MATLAB's column-major linear order.
% We only use 'coords' from this, for quick coordinate conversion.
gridSubs = cell(1, nd);
[gridSubs{:}] = ind2sub(gridDims, (1:N).');
coords = zeros(N, nd);
for d = 1:nd
    coords(:, d) = gridSubs{d};
end

% Coordinates of stencil points and their offsets from the stencil center.
% We only use 'offsets' from this, for quick coordinate conversion.
stencilSubs = cell(1, nd);
[stencilSubs{:}] = ind2sub(stencilDims, (1:K).');
offsets = zeros(K, nd);
for d = 1:nd
    offsets(:, d) = stencilSubs{d} - ceil(stencilDims(d) / 2);
end

% Assemble A in one sparse construction. Repeated (row,column) pairs are
% summed by SPARSE, as in the original repeated updates to A(g_index, j).
rows = repelem((1:N).', K, 1); % = [1; 1; ...; 1; 2; ...]
cols = zeros(size(rows));
stencilVals = repmat(stencil(:), N, 1); % vectorize stencil and repeat it
for row_g = 1:N
    % Compute all grid coordinates affected by stecnil around g-th entry of
    % vectorized grid -> (g,g)-th entry of A (in g-th row)
    neighborSubs = mod(coords(row_g, :) + offsets - 1, gridDims) + 1;
    % Collumns into cell entries to index by them
    neighborCells = num2cell(neighborSubs, 1);
    % Which part of 'cols' are we filling up, for K elements 'rows' is 'row_g'
    range4row_g = (1:K) + (row_g-1)*K;
    % Transform the grid coordinates affected by stencil to vectorized
    % coordnates -> columns of A
    cols(range4row_g) = sub2ind(gridDims, neighborCells{:});
end
A = sparse(rows, cols, stencilVals, N, N);

% Pairwise periodic distances.
dDim = domainDims ./ gridDims;
distM = zeros(N, N);
for d = 1:nd
    % Take the vector of all d-t coordinates and compute all their
    % differences (gives symmetric matrix)
    delta = abs(coords(:, d) - coords(:, d).');
    delta = min(delta, gridDims(d) - delta) .* dDim(d);
    distM = distM + delta.^2;
end
distM = sqrt(distM);

end
