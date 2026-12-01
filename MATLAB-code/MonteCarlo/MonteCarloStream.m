function [results, time] = MonteCarloStream(expParams, nMC, simBaseIndex, streamConst)

% expParams - Parameters used as input to aggWithDelaySpeedup.m
% nMC - Number of Monte Carlo simulations.
% simBaseIndex - base index of the simulations runned on the workers,
%   simulation index will be index = simBaseIndex + parfor_index

arguments
    expParams 
    nMC 
    simBaseIndex
    streamConst parallel.pool.Constant
end

if isfield(expParams,"rngSetts") || isfield(expParams,"rngSeed")
    fprintf("There are rng settings present in experiment parameters! We shall remove them.")
    if isfield(expParams,"rngSetts")
        expParams = rmfield(expParams, 'rngSetts');
    end
    if isfield(expParams,"rngSeed")
        expParams = rmfield(expParams, 'rngSeed');
    end
end

results = struct( ...
    "xRec", cell(nMC,1), ...
    "thetaRec", cell(nMC,1), ...
    "thetaOccur", cell(nMC,1), ...
    "xHist", cell(nMC,1) ...
    );

tic
parfor i = 1:nMC
    params = expParams;
    params.expTitle = params.expTitle + sprintf("_sim%i", simBaseIndex + i);

    stream = streamConst.Value;
    stream.Substream = simBaseIndex + i;

    RandStream.setGlobalStream(stream);
    
    [xRec, thetaRec, thetaOccur, xHist] = aggWithDelaySpeedup(params); % the random simulation
    results(i) = struct("xRec", xRec, "thetaRec", thetaRec, "thetaOccur", thetaOccur, "xHist", xHist);
end
time = toc;