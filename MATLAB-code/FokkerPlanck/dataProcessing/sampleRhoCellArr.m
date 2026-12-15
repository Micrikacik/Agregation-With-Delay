function rhoData = sampleRhoCellArr(rhoCellArr, dDim, N, nSTotal)

rhoData = [];

for i_exp = 1:numel(rhoCellArr)

    rhoCell = rhoCellArr{i_exp};
    nS = ceil(nSTotal / numel(rhoCell));
    rhoDataExp = [];

    for j_res = 1:numel(rhoCell)

        rho = rhoCell{j_res};
        rhoDataExpNew = sampleRho(rho, dDim, N, nS);
        rhoDataExp = cat(3, rhoDataExp, rhoDataExpNew);

    end

    rhoData = cat(4, rhoData, rhoDataExp(:,:,1:nSTotal));
end