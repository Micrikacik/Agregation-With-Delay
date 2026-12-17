function [] = MonteCarloManager(expParamsArray, folderPathFunc, filePostfixFunc, startGroup, endGroup, baseGroupSeed, overwrite, fileName)

% expParamsArray (structure array) - contains parameters to the experiments
% folderPathFunc & filePostfixFunc (function handle) - functions with 
%   experiment parameters and experiment index (i_exp = 1:length(expParamsArray)) as
%   input, which returns folderPath to where the results will be saved and filePostfix
% TODOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOO
% startGroup (positive integer)
% endGroup (positive integer)

arguments
    expParamsArray (:,1) struct {mustBeNonempty}
    folderPathFunc function_handle
    filePostfixFunc function_handle
    startGroup double {mustBeInteger, mustBePositive, mustBeFinite, mustBeScalarOrEmpty} = []
    endGroup double {mustBeInteger, mustBePositive, mustBeFinite, mustBeScalarOrEmpty} = []
    baseGroupSeed (1,1) double {mustBePositive, mustBeInteger, mustBeFinite} = 10000
    overwrite (1,1) logical = false
    fileName (1,1) string = "MCData"
end

for i_exp = 1:length(expParamsArray)
    % Disable plotting, if not specified
    if ~isfield(expParamsArray(i_exp), "stepPlotMod") || isempty(expParamsArray(i_exp).stepPlotMod)
        expParamsArray(i_exp).stepPlotMod = -1;
    end
    % Disable waiting for confirmation, if not specified
    if ~isfield(expParamsArray(i_exp), "waitForConf") || isempty(expParamsArray(i_exp).waitForConf)
        expParamsArray(i_exp).waitForConf = false;
    end
    % Disable recording, if not specified
    if ~isfield(expParamsArray(i_exp), "stepRecMod") || isempty(expParamsArray(i_exp).stepRecMod)
        expParamsArray(i_exp).stepRecMod = -1;
    end
    % Disable recording of initial step, if not specified
    if ~isfield(expParamsArray(i_exp), "recInitStep") || isempty(expParamsArray(i_exp).recInitStep)
        expParamsArray(i_exp).recInitStep = false;
    end
end

p = gcp("nocreate"); % Get active parpool
if isempty(p)
    p = parpool; % There is no parpool, so we start the default one
    poolsize = p.NumWorkers;
else
    poolsize = p.NumWorkers;
end

% Set default values for 'startGroup' and 'endGroup'
if isempty(startGroup)
    startGroup = 1;
end
if  isempty(endGroup)    
    remainingSimulations = 100 - poolsize * (startGroup - 1);
    if remainingSimulations <= 0
        error("The default 100-simulation run has already been completed.");
    end
    % Default group count
    groupCount = ceil(remainingSimulations / poolsize);
    % If groupCount==1, then we must have startGroup==endGroup
    endGroup = startGroup + groupCount - 1;
else
    groupCount = endGroup - startGroup + 1;
end

if endGroup < startGroup
    error("'endGroup' must be greater than or equal to 'startGroup'.");
end

if baseGroupSeed < poolsize
    error("'baseGroupSeed' must be greater than or equal to poolsize.");
end

if (endGroup-1)*baseGroupSeed + poolsize > 2^32-1
    error("The resulting RNG seed exceeds the supported range.");
end

fprintf("Experiment parameters (values will be displayed when simulations start):\n")
disp(expParamsArray)
fprintf("Folder path function:\n")
disp(folderPathFunc)
fprintf("File postfix function:\n")
disp(filePostfixFunc)
fprintf("Group count: %i\n\n", groupCount)
fprintf("Pool size: %i\n\n", poolsize)
fprintf("Start group: %i\n\n", startGroup)
fprintf("End group: %i\n\n", endGroup)
fprintf("Number of Monte Carlo simulations in THIS batch\n" + ...
    "   for each experiment parameter: %i\n\n", (endGroup - startGroup + 1) * poolsize)
fprintf("Group seed: %i\n\n", baseGroupSeed)
fprintf("Overwrite: %i\n\n", overwrite)
fprintf("File name: %s\n\n", fileName)

% Prepare folder paths and check for directories
folderPaths = strings(length(expParamsArray), 1);
for i_exp = 1:length(expParamsArray)
    folderPaths(i_exp) = folderPathFunc(expParamsArray(i_exp), i_exp);

    if ~exist(folderPaths(i_exp), "dir")
        mkdir(folderPaths(i_exp));
    end
end

% Divide the run into groups, which have the same size as there is workers,
% to be able to save a part of the results as soon as possible
for group = startGroup:endGroup
    % Run through all of the given experiment parameters
    for i_exp = 1:length(expParamsArray)
        expParams = expParamsArray(i_exp);
        postfix = filePostfixFunc(expParams, i_exp) + "_" + MCGroupFilePostfix(group);
        expParams.expTitle = postfix;

        groupSeed = (group-1) * baseGroupSeed;
        % Run parallel simulations with groupSeed
        [results, time] = MonteCarlo(expParams, poolsize, groupSeed);

        folderPath = folderPaths(i_exp);
        filePath = MCFilePath(folderPath, fileName, postfix);

        d_fileName = fileName;
        while isfile(filePath) && (overwrite == false)
            fprintf("File on path \n%s \nalready exists, and overwriting is not allowed. Saving as 'DUPLICATE'.\n\n", filePath)
            d_fileName = "DUPLICATE_" + d_fileName;
            filePath = MCFilePath(folderPath, d_fileName, postfix);
        end

        tempFilePath = MCFilePath(folderPath, "TEMP_SAVE_" + fileName, postfix);
        save(tempFilePath, 'results', 'expParams', "time");
        [success, msg] = movefile(tempFilePath, filePath, "f");
        if ~success
            error("Could not save the results: %s", msg);
        end
    end
end