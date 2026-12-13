function x = spreadAgents(N, rho, dDim, origin)

arguments
    N 
    rho 
    dDim 
    origin = []
end

gridSize = numel(rho);
sz = size(rho);
d = numel(dDim);
weight = reshape(rho, [gridSize,1]);

if isempty(origin)
    origin = zeros(1, d);
end

random_cells = randsample(1:gridSize, N, true, weight);

x = zeros(N, d);

indices = cell(1, d);
[indices{:}] = ind2sub(sz, (1:gridSize).');
cellidxs = zeros(gridSize, d);
for dd = 1:d
    cellidxs(:, dd) = indices{dd};
end

for i = 1:N
    c = random_cells(i);
    x(i, :) = rand(1, d) .* dDim + origin + (cellidxs(c, :)  - 1) .* dDim;
end