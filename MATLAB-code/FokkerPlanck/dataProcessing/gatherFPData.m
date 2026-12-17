function rhoCellArray = gatherFPData(expParamsArray, folderPathFunc, filePostfixFunc, iRec, fileName)

% TODO
% iRec (positive integer or -1) - index of the record to gather

arguments
    expParamsArray (:,1) struct
    folderPathFunc function_handle
    filePostfixFunc function_handle
    iRec (1,1) double {mustBeInteger} = -1
    fileName (1,1) string = "FPData"
end

count = length(expParamsArray);

% Preallocate cell
rhoCellArray = cell(count, 1);
for i = 1:count
    rhoCellArray{i} = cell(0);
end

wString = "Gathering data ...";
wBar = waitbar(0, wString);

for i_exp = 1:count
    expParams = expParamsArray(i_exp);
    folder = folderPathFunc(expParams, i_exp);
    postfix = filePostfixFunc(expParams, i_exp);
    file = FPFilePath(folder, fileName, postfix);

    file

    data = load(file);
    if isfield(data, "results")
        resultArray = data.results;
    else
        resultArray = data.result;
    end

    for j_res = 1:numel(resultArray)

        result = resultArray(j_res);
        rhoRec = result.rhoRec;
        dp1 = ndims(rhoRec);
    
        recStepCount = size(rhoRec, dp1);
        if iRec == -1
            index = recStepCount;
        else
            index = mod(iRec - 1, recStepCount) + 1;
        end
    
        gridDims = size(rhoRec, 1:(dp1-1));
        if isscalar(gridDims)
            gridDims = [gridDims, 1];
        end
        rhoRec = reshape(rhoRec, [prod(gridDims), recStepCount]);
        rhoRec = rhoRec(:, index);
        rhoRec = reshape(rhoRec, gridDims);
    
        rhoCell = rhoCellArray{i_exp};
        rhoCell(end + 1) = {rhoRec};
        rhoCellArray{i_exp} = rhoCell;
        
    end

    waitbar(i_exp / count, wBar, wString)
end

close(wBar)
