if ~exist("rho","var")
    error("Variable 'rho' does not exist")
end

sz = size(rho);

dDim = 1 ./ sz;

N_arr = 10 .^ (1:8);
nS_arr = 1; %10 .^ (0:5);

N_numel = numel(N_arr);
nS_numel = numel(nS_arr);

reconstRhoCA = cell(N_numel, nS_numel);
avgErr = zeros(N_numel, nS_numel);

for N_idx = 1:N_numel
    for nS_idx = 1:nS_numel

        N = N_arr(N_idx);
        nS = nS_arr(nS_idx);

        rhoData = rhoCell2RhoData({rho}, dDim, N, nS);
        
        reconstRhoCA{N_idx, nS_idx} = cell(nS,1);
        
        avgErr(N_idx, nS_idx) = 0;
        rhoSum = sum(rho, "all");
        
        for i = 1:nS
            reconstRho = accumarray(ceil(rhoData(:,:,i,1) .* sz), 1, sz);
            reconstRho = reconstRho / sum(reconstRho, "all") * rhoSum;
            avgErr(N_idx, nS_idx) = avgErr(N_idx, nS_idx) + norm(reconstRho - rho, 'fro');

            reconstRhoCA{N_idx, nS_idx}{i} = reconstRho;
        end
        
        avgErr(N_idx, nS_idx) = avgErr(N_idx, nS_idx) / nS;

    end
end