function [flucts] = makeFlucts(maxFlucts, gridDims)

nd = numel(gridDims);

if nd > 1
    vecdim = 1:(nd-1);
else
    vecdim = 1;
end

if isscalar(gridDims)
    flucts = rand(gridDims, 1);
else 
    flucts = rand(gridDims);
end

flucts = flucts - mean(flucts, vecdim);
maxf = max(abs(flucts), [], vecdim);
if maxf > 0
    flucts = flucts * maxFlucts ./ maxf;
end
