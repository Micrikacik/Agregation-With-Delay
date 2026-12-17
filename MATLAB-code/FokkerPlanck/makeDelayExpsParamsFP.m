function [expsParams, folderPathFunc, filePostfixFunc] = makeDelayExpsParamsFP(d, stepDelays, rngSeeds)

% Creates the parameters together with folder and file postfix function
% handles based on input.
%
% INPUT:
%   d (positive integer scalar) - dimension.
%   stepDelays (nonnegative integer vector) - vector of step delays.
%   rngSeeds (nonnegative integer vector) - vector of rngSeeds. Output
%       function handles depend on whether this value is specified or not (is
%       empty)

arguments
    d (1,1) double {mustBeInteger, mustBePositive, mustBeFinite}
    stepDelays double {mustBeInteger, mustBeNonnegative, mustBeFinite, mustBeVector}
    rngSeeds double {mustBeInteger, mustBeNonnegative, mustBeFinite} = []
end

if ~isempty(rngSeeds) && ~isvector(rngSeeds)
    error("'rngSeeds' must be a vector")
end

stepCount = 1e+1;

baseParams = struct( ...
        ...% No rng seed
        ...% No initial density control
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

delayCount = numel(stepDelays);
expsParams = repmat(baseParams, delayCount, 1);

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