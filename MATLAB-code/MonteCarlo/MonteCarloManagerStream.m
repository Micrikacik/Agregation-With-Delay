function [] = MonteCarloManagerStream(expParamsArray, folderPathFunc, filePostfixFunc, groupCount, randStreamSeed, fileName)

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
    groupCount double {mustBeInteger, mustBePositive} = []
    randStreamSeed (1,1) double {mustBeNonnegative, mustBeInteger} = 0
    fileName (1,1) string = "MCData"
end

nExp = numel(expParamsArray);

if nExp == 0
    error("expParamsArray must contain at least one experiment.");
end

for i_exp = 1:nExp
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

% Create stable experiment folders
folderPaths = cell(nExp, 1);
postfixes = cell(nExp, 1);

for i_exp = 1:nExp
    expParams = expParamsArray(i_exp);
    folderPaths{i_exp} = folderPathFunc(expParams, i_exp);
    postfixes{i_exp} = filePostfixFunc(expParams, i_exp);

    if ~exist(folderPaths{i_exp}, "dir")
        mkdir(folderPaths{i_exp});
    end
end

if numel(unique(string(folderPaths))) ~= nExp
    error("Each experiment must have a unique folder path.");
end

% Create stream for parfor
streamConst = parallel.pool.Constant( ...
    @() RandStream("threefry", "Seed", randStreamSeed));

% Load checkpoints - nextSimBaseIndices, startGroup, randStreamSeed (to check it matches)
nextSimBaseIndices = zeros(nExp, 1);
startGroup = 1;
previousNextGroup = [];
checkpointExists = false(nExp, 1);

for i_exp = 1:nExp
    expParams = expParamsArray(i_exp);
    checkpointFilePath = fullfile(folderPaths{i_exp}, "checkpoint.mat");

    if isfile(checkpointFilePath)
        checkpoint = load(checkpointFilePath);
        
        if ~isfield(checkpoint, "randStreamSeed") || ...
           ~isfield(checkpoint, "nextSimBaseIndex") || ...
           ~isfield(checkpoint, "nextGroup") || ...
           ~isfield(checkpoint, "expParams")
            error("Invalid 'checkpoint.mat' file: %s", checkpointFilePath);
        end
        
        idx = checkpoint.nextSimBaseIndex;
        seed = checkpoint.randStreamSeed;
        ng = checkpoint.nextGroup;
        pars = checkpoint.expParams;
        
        if ~isnumeric(idx) || ~isreal(idx) || ...
           ~isscalar(idx) || ~isfinite(idx) || ...
           idx < 0 || idx ~= floor(idx)
            error("Invalid nextSimBaseIndex in checkpoint: %s", checkpointFilePath);
        end
        
        if ~isnumeric(seed) || ~isreal(seed) || ...
           ~isscalar(seed) || ~isfinite(seed) || ...
           seed < 0 || seed ~= floor(seed)
            error("Invalid randStreamSeed in checkpoint: %s", checkpointFilePath);
        end
        if seed ~= randStreamSeed
            error("Random stream seed mismatch for experiment %i.", i_exp);
        end
        
        if ~isnumeric(ng) || ~isreal(ng) || ...
           ~isscalar(ng) || ~isfinite(ng) || ...
           ng < 1 || ng ~= floor(ng)
            error("Invalid nextGroup in checkpoint: %s", checkpointFilePath);
        end
        if ~isempty(previousNextGroup) && ng ~= previousNextGroup
            error("Next group mismatch for experiment %i.", i_exp);
        end

        if ~isstruct(pars) || ~isscalar(pars) || ~isequal(pars, expParams)
            error("Experiment parameters mismatch for experiment %i.", i_exp);
        end

        startGroup = ng;
        previousNextGroup = ng;

        checkpointExists(i_exp) = true;
        nextSimBaseIndices(i_exp) = checkpoint.nextSimBaseIndex;
    end
end

if any(checkpointExists) && ~all(checkpointExists)
    error("Some experiments have checkpoints while others do not. Check the previous run before continuing.");
end

if any(nextSimBaseIndices ~= nextSimBaseIndices(1))
    error("Experiments have different numbers of completed simulations.");
end

if checkpointExists(1)
    fprintf("SUCCESFULLY LOADED INFO ABOUT PREVIOUS SIMULATIONS.\n" + ...
        "NEW SIMULATIONS WILL BE A CONTINUATION OF THE PREVIOUS ONES.\n" + ...
        "IF THIS IS NOT DESIRED, CHANGE/DELETE THE 'checkpoint.mat' FILE.\n\n")
end

% Set default values for 'startGroup' and 'endGroup'
if  isempty(groupCount)
    % Default group count
    % We have previously done nextSimBaseIndices(1) simulations
    groupCount = ceil((100 - nextSimBaseIndices(1)) / poolsize);
    
    if groupCount <= 0
        error("Already finished 100 simulations. To do more, set manually groupCount.")
    end
end

if ~isscalar(groupCount)
    error("groupCount must be a scalar.");
end
if groupCount <= 0
    error("groupCount must be greater than 0.");
end

% If groupCount==1, then we must have startGroup==endGroup
endGroup = startGroup + groupCount - 1;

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
fprintf("File name: %s\n\n", fileName)

% Divide the run into groups, which have the same size as there is workers,
% to be able to save a part of the results as soon as possible
for group = startGroup:endGroup
    % Run through all of the given experiment parameters
    for i_exp = 1:nExp
        expParams = expParamsArray(i_exp);
        postfix = postfixes{i_exp} + "_" + MCGroupFilePostfix(group);
        expParams.expTitle = postfix;

        [results, time] = MonteCarlo(expParams, poolsize, nextSimBaseIndices(i_exp), streamConst);

        folderPath = folderPaths{i_exp};
        filePath = MCFilePath(folderPath, fileName, postfix);

        d_fileName = fileName;
        while isfile(filePath)
            fprintf("File on path \n%s \nalready exists, and overwriting is not allowed. Saving as 'DUPLICATE'.\n\n", filePath)
            d_fileName = "DUPLICATE_" + d_fileName;
            filePath = MCFilePath(folderPath, d_fileName, postfix);
        end

        save(filePath, 'results', 'expParams', "time");

        nextSimBaseIndices(i_exp) = nextSimBaseIndices(i_exp) + poolsize;
        nextSimBaseIndex = nextSimBaseIndices(i_exp);
        nextGroup = group + 1;
        expParams = expParamsArray(i_exp);

        % save
        tempFilePath = fullfile(folderPath, "checkpoint_temp.mat");
        save(tempFilePath, "nextSimBaseIndex", "randStreamSeed", "nextGroup", "expParams");

        checkpointFilePath = fullfile(folderPath, "checkpoint.mat");
        [success, msg] = movefile(tempFilePath, checkpointFilePath, "f");

        if ~success
            error("Could not update checkpoint: %s", msg);
        end
    end
end