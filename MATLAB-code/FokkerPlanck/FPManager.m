function [] = FPManager(expParamsArray, folderPathFunc, filePostfixFunc, poolsize, overwrite, fileName)

% Runs the FokkerPlanck experiments with parameters from 'expParamsArray'
% in parallel.
%
% INPUT:
%   expParamsArray (struct array) - array of all parameter structs.
%   folderPathFunc (function handle) - function with input 
%       (expParams, i_exp) which returns folder in which the results done
%       for parameters 'expParams' and experiment index 'i_exp' will be
%       saved.
%   filePostfixFunc (function handle) - function with input 
%       (expParams, i_exp) which returns a file postfix which is appended
%       to the file name of the result of experiment for parameters 
%       'expParams' and experiment index 'i_exp'.
%   poolsize (positive integer scalar) - number of parallel workers.
%       If left empty, the default parallel profile is used.
%   overwrite (logical scalar) - if true, then files will be overwriten if
%       saved with the same names.
%   fileName (string) - base filename. Postfix will be appended to it to
%       distinguish between experiments.

arguments
    expParamsArray struct
    folderPathFunc function_handle
    filePostfixFunc function_handle
    poolsize double {mustBeInteger, mustBePositive, mustBeFinite} = [];
    overwrite (1,1) logical = false;
    fileName (1,1) string = "FPData";
end

if ~isempty(poolsize) && ~isscalar(poolsize)
    error("'poolsize' should be a scalar or empty.")
end

nExp = numel(expParamsArray);

if nExp == 0
    return
end

%results = cell(nExp, 1);
%times = zeros(nExp, 1);

if isempty(gcp('nocreate'))
    if isempty(poolsize)
        parpool;
    else
        parpool(poolsize);
    end
end
p = gcp('nocreate');

W = p.NumWorkers;

for startIdx = 1:W:nExp
    endIdx = min(startIdx + W - 1, nExp);

    parfor i_exp = startIdx:endIdx
        expParams = expParamsArray(i_exp);

        tStart = tic;
        res = struct();
        [res.rhoRec, res.rhoHist] = FokkerPlanck(expParams);
        %results{i} = res;
        %times(i) = toc(tStart);
        result = res;
        time = toc(tStart);

        folder = folderPathFunc(expParams, i_exp);
        postfix = filePostfixFunc(expParams, i_exp);
       
        if ~isfolder(folder)
            mkdir(folder);
        end

        %result = results{i};
        %time = times(i);
        name = fileName;
        filePath = FPFilePath(folder, name, postfix);

        while isfile(filePath) && (overwrite == false)
            fprintf("File on path \n%s \nalready exists, and overwriting is not allowed. Saving as 'DUPLICATE'.\n\n", filePath)
            name = "DUPLICATE_" + name;
            filePath = FPFilePath(folder, name, postfix);
        end

        saveStruct = struct("result", result, "expParams", expParams, "time", time);
        tempFilePath = FPFilePath(folder, "TEMP_" + name, postfix);
        save(tempFilePath, "-fromstruct", saveStruct);
        [success, msg] = movefile(tempFilePath, filePath, "f");
        if ~success
            error("Could not save the results: %s", msg);
        end
    end

    % for i = startIdx:endIdx
    %     expParams = expParamsArray(i);
    %     folder = folderPathFunc(expParams, i);
    %     postfix = filePostfixFunc(expParams, i);
    % 
    %     if ~isfolder(folder)
    %         mkdir(folder);
    %     end
    % 
    %     result = results{i};
    %     time = times(i);
    %     name = fileName;
    %     filePath = FPFilePath(folder, name, postfix);
    % 
    %     while isfile(filePath) && (overwrite == false)
    %         fprintf("File on path \n%s \nalready exists, and overwriting is not allowed. Saving as 'DUPLICATE'.\n\n", filePath)
    %         name = "DUPLICATE_" + name;
    %         filePath = FPFilePath(folder, name, postfix);
    %     end
    % 
    %     tempFilePath = FPFilePath(folder, "TEMP_" + name, postfix);
    %     save(tempFilePath, "result", "expParams", "time");
    %     [success, msg] = movefile(tempFilePath, filePath, "f");
    %     if ~success
    %         error("Could not save the results: %s", msg);
    %     end
    % end
end
