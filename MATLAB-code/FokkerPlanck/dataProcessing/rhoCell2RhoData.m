function rhoData = rhoCell2RhoData(rhoCell, dDim, N, nS)

d = numel(dDim);
nExp = numel(rhoCell);
rhoData = zeros(N, d, nS, nExp);

for i_exp = 1:nExp
    for i_spread = 1:nS
        rhoData(:, :, i_spread, i_exp) = spreadAgents(N, rhoCell{i_exp}, dDim);
    end
end