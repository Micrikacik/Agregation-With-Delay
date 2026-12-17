function stencil = makeStencil(gridDims, domainDims)

% Creates a stencil for finite volumes/differences scheme of laplace on 
% domain with 'domainDims' discretized by grid with 'gridDims'. 
% Scheme is simple second difference of type 
% (x(i+1) - 2x(i) + x(i-1)) / dx^2
% 
% INPUT:
%   gridDims (positive integer vector) - number of grid intervals in each 
%       dimension = [N1, N2, ..., Nd].
%   domainDims (positive double vector) - dimensions of the hyperrectangle
%       which is the domain of the PDE. Must have the same length as
%       'gridDims'.
%
% OUTPUT:
%   stencil (double array) - resulting stencil, its dimension is the same
%       as the lengths of 'gridDims' and 'domainDims'.

arguments
    gridDims double {mustBeVector, mustBePositive, mustBeFinite, mustBeInteger}
    domainDims double {mustBeVector, mustBePositive, mustBeFinite}
end

d = numel(gridDims);

if numel(domainDims) ~= d
    error("Input vectors do not have the same size.")
end

if d == 1
    stencil = zeros(3,1);
else
    stencil = zeros(3 * ones(1, d));
end

% indices of the center
center = cell(1,d);
for i = 1:length(center)
    center{i} = 2;
end

% dDims = domainDims ./ gridDims and we divide by its square
dDimsSqrdRecip = (gridDims ./ domainDims) .^ 2;

% center is -2 / dx^2 summed over dimension
stencil(center{:}) = -2 * sum(dDimsSqrdRecip);

for dim = 1:d
    % forward diff
    indices = center;
    indices{dim} = indices{dim} + 1;
    stencil(indices{:}) = dDimsSqrdRecip(dim);
    %backward diff
    indices = center;
    indices{dim} = indices{dim} - 1;
    stencil(indices{:}) = dDimsSqrdRecip(dim);
end