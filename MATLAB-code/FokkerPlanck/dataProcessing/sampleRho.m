function rhoData = sampleRho(rho, dDim, N, nS)

d = numel(dDim);
rhoData = zeros(N, d, nS, 1);

for i_spread = 1:nS
    rhoData(:, :, i_spread, 1) = spreadAgents(N, rho, dDim);
end
