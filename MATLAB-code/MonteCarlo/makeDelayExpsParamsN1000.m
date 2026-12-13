function [expsParams, folderPathFunc, filePostfixFunc] = makeDelayExpsParamsN1000(d, stepDelays, delayType)

% d - dimension
% stepDelays - vector of step delays
% delayType - delay type
% nMC - number of Monte Carlo simulations
% fileName - file name

arguments
    d
    stepDelays
    delayType
end

stepCount = 1e+6;

baseParams = struct( ...
        ...% No rng controll
        ...% No random generator settings controll
        ...% Default domainDims (all 1)
        ...% No initial positions controll
        ...% No initial history of positions controll
        "N", 1000, ...% FIXED
        "d", d, ...% FIXED
        "intRad", getIntRad(d), ...% FIXED
        "rd", 1, ... % FIXED
        "boundConds", "Periodic", ...% FIXED
        "dt", 1e-3, ...% FIXED
        "stepCount", stepCount, ...% FIXED
        ...% VARIABLE step delay - will be set later to make multiple expParams
        "delayType", delayType, ...% FIXED
        "waitForConf", false, ...% FIXED
        "stepPlotMod", -1, ...% FIXED
        ...% No agent marking
        ...% No color for agent marking
        "stepRecMod", ceil(stepCount/min(stepCount, 100)), ...% FIXED - record either all or up to 100 steps
        "recInitStep", true, ...% FIXED
        ...% Same rec mod for theta as for x
        ...% Record initial theta if recording initial x
        "thetaOccurMod", 1 ...% FIXED
        ...% No video
        ...% No experiment title
    );

expsParams = repmat(baseParams, numel(stepDelays), 1);

for i = 1:numel(stepDelays)
    expsParams(i).stepDelay = stepDelays(i);
end

folderPathFunc = @(expParams,i_exp) N1000MCFolderPath(expParams.delayType, expParams.d, expParams.stepDelay);
filePostfixFunc = @(expParams,i_exp) N1000MCFilePostfix(expParams.delayType, expParams.d, expParams.stepDelay);

function folderPath =  N1000MCFolderPath(delayType, d, stepDelay)
    folderPath = sprintf("MonteCarlo/delayType%s/%iD/N1000/stepDelay%i", delayType, d, stepDelay);
end

function filePostfix =  N1000MCFilePostfix(delayType, d, stepDelay)
    filePostfix = sprintf("%s_%iD_N1000_%i", delayType, d, stepDelay);
end

end