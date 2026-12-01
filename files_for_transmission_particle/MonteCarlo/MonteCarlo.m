function [results, time] = MonteCarlo(expParams, nMC, baseSeed)

% expParams - Parameters used as input to aggWithDelaySpeedup.m
% nMC - Number of Monte Carlo simulations.
% baseSeed - Number to which the worker index is added (baseSeed + i) and
%   the result is used as the seed for rng in the worker as rng(baseSeed + i). 
%   If 'baseSeed = []', then rng(baseSeed + i) is not used in the worker.

arguments
    expParams struct
    nMC (1,1) double {mustBePositive, mustBeFinite, mustBeInteger}
    baseSeed double {mustBeNonnegative, mustBeFinite, mustBeInteger, mustBeScalarOrEmpty} = []
end

rngFields = {'rngSetts', 'rngSeed'};
existingFields = intersect(rngFields, fieldnames(expParams));

if ~isempty(existingFields)
    expParams = rmfield(expParams, existingFields);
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
    params.expTitle = string(params.expTitle) + sprintf("_worker%i", i);

    if ~isempty(baseSeed)
        params.rngSeed = baseSeed + i; % Set the seed for the worker
    end

    [xRec, thetaRec, thetaOccur, xHist] = aggWithDelaySpeedup(params);
    results(i) = struct("xRec", xRec, "thetaRec", thetaRec, "thetaOccur", thetaOccur, "xHist", xHist);
end
time = toc;