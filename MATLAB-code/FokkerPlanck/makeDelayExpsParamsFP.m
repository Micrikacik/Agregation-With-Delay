function [expsParams, folderPathFunc, filePostfixFunc] = makeDelayExpsParamsFP(d, stepDelays, rngSeeds)

% d - dimension
% stepDelays - vector of step delays
% delayType - delay type
% nMC - number of Monte Carlo simulations
% fileName - file name

arguments
    d
    stepDelays
    rngSeeds = []
end

stepCount = 1e+6;

baseParams = struct( ...
        ...% No rng seed
        ...% No initial density controll
        ...% Default gridDims
        "d", d, ...% FIXED
        ...% Default intRad
        ...% Default boundConds
        "stepCount", stepCount, ...% FIXED
        "dt", 1e-3, ...% FIXED
        ...% VARIABLE step delay - will be set later to make multiple expParams
        ...% No initial history controll
        ...% Default max fluctuations
        "waitForConf", false, ...% FIXED
        "stepPlotMod", -1, ...% FIXED
        "stepRecMod", ceil(stepCount/min(stepCount, 100)), ...% FIXED - record either all or up to 100 steps
        "recInitStep", true ...% FIXED
        ...% No experiment title
    );

expsParams = repmat(baseParams, numel(stepDelays), 1);

delayCount = numel(stepDelays);
for i = 1:delayCount
    expsParams(i).stepDelay = stepDelays(i);
end

if ~isempty(rngSeeds)
    rngCount = numel(rngSeeds);
    expsParams = repelem(expsParams, rngCount, 1);
    for i = 1:delayCount
        for j = 1:rngCount
            expsParams((i-1) * rngCount + j).rngSeed = rngSeeds(j);
        end
    end
end

folderPathFunc = @(expParams, i_exp) FPFolderPath(expParams.d, expParams.stepDelay);
if isempty(rngSeeds)
    filePostfixFunc = @(expParams, i_exp) FPFilePostfix(expParams.d, expParams.stepDelay);
else
    filePostfixFunc = @(expParams, i_exp) FPFilePostfix(expParams.d, expParams.stepDelay) + sprintf("_rng%i", expParams.rngSeed);
end