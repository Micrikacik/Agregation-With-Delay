function [] = MonteCarloManager(expParamsArray, folderPathFunc, filePostfixFunc, startGroup, endGroup, randStreamSeed, overwrite, fileName)

% expParamsArray (structure array) - contains parameters to the experiments
% folderPathFunc & filePostfixFunc (function handle) - functions with 
%   experiment parameters and experiment index (i_exp = 1:length(expParamsArray)) as
%   input, which returns folderPath to where the results will be saved and filePostfix
% TODOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOOO
% startGroup (positive integer)
% endGroup (positive integer)

arguments
    expParamsArray (:,1) struct
    folderPathFunc function_handle
    filePostfixFunc function_handle
    startGroup double {mustBeInteger, mustBePositive} = []
    endGroup double {mustBeInteger, mustBePositive} = []
    randStreamSeed (1,1) double {mustBePositive, mustBeInteger} = []
    overwrite (1,1) logical = false
    fileName (1,1) string = "MCData"
end

if endGroup < startGroup
    error("endGroup must be greater than or equal to startGroup.");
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
    % Default group count
    % If startGroup==1, then we still need to make 100 simulations
    groupCount = ceil((100 - poolsize * (startGroup - 1)) / poolsize);
    % If groupCount==1, then we must have startGroup==endGroup
    endGroup = startGroup + groupCount - 1;
else
    groupCount = endGroup + 1 - startGroup;
end

% Set default seed
if isempty(randStreamSeed)
    randStreamSeed = 0;
end

fprintf("Experiment parameters (values will be displayed when simulations start):\n")
disp(expParamsArray)
fprintf("Folder path function:\n")
disp(folderPathFunc)
fprintf("File postfix function:\n")
disp(filePostfixFunc)
fprintf("Start group: %i\n\n", startGroup)
fprintf("End group: %i\n\n", endGroup)
fprintf("Group count: %i\n\n", groupCount)
fprintf("Pool size: %i\n\n", poolsize)
fprintf("Number of Monte Carlo simulations in THIS batch for each experiment parameter: %i\n\n", ...
    (endGroup - startGroup + 1) * poolsize)
fprintf("RandStream seed: %i\n\n", randStreamSeed)
fprintf("Overwrite: %i\n\n", overwrite)
fprintf("File name: %s\n\n", fileName)

% Check for directories
for i_exp = 1:length(expParamsArray)
    expParams = expParamsArray(i_exp);
    folderPath = folderPathFunc(expParams, i_exp);

    % Create the directory if it does not exist
    if ~exist(folderPath,"dir")
        mkdir(folderPath);
    end
end

% Create stream for parfor
streamConst = parallel.pool.Constant(@() RandStream("threefry", "Seed", randStreamSeed));

% Divide the run into groups, which have the same size as there is workers,
% to be able to save a part of the results as soon as possible
for group = startGroup:endGroup
    % Run through all of the given experiment parameters
    for i_exp = 1:length(expParamsArray)
        expParams = expParamsArray(i_exp);
        postfix = filePostfixFunc(expParams, i_exp) + "_" + MCGroupFilePostfix(group);
        expParams.expTitle = postfix;

        [results, time] = MonteCarlo(expParams, poolsize, (group - 1) * poolsize, streamConst);

        folderPath = folderPathFunc(expParams, i_exp);
        filePath = MCFilePath(folderPath, fileName, postfix);

        while isfile(filePath) && (overwrite == false)
            fprintf("File on path \n%s \nalready exists, and overwriting is not allowed. Saving as 'DUPLICATE'.\n\n", filePath)
            filePath = MCFilePath(folderPath,"DUPLICATE_" + fileName,postfix);
        end

        save(filePath, 'results', 'expParams', "time");
    end
end