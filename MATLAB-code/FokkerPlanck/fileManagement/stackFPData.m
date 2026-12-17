function [] = stackFPData(expParamsArray, folderPathFunc, filePostfixFuncSeparate, filePostfixFuncStacked, fileName)

arguments
    expParamsArray 
    folderPathFunc 
    filePostfixFuncSeparate 
    filePostfixFuncStacked 
    fileName = "FPData"
end

for i_exp = 1:numel(expParamsArray)
    expParams = expParamsArray(i_exp);
    folderPath = folderPathFunc(expParams, i_exp);
    filePostfixStacked = filePostfixFuncStacked(expParams, i_exp);
    filePathStacked = FPFilePath(folderPath, fileName, filePostfixStacked);
    filePostfix = filePostfixFuncSeparate(expParams, i_exp);
    filePath = FPFilePath(folderPath, fileName, filePostfix);
    if ~isfile(filePath)
        continue
    end
    data = load(filePath);
    if ~exist("stacks", "var")
        stacks = dictionary(filePathStacked, {{}});
    end
    if ~isKey(stacks, filePathStacked)
        stacks(filePathStacked) = {{}};
    end
    stackCell = stacks(filePathStacked);
    stackCell{1}{end + 1} = data;
    stacks(filePathStacked) = stackCell;
end

stackedPaths = keys(stacks);
for i_path = 1:numel(stackedPaths)
    filePathStacked = stackedPaths{i_path};
    results = struct([]);
    time = 0;
    expParams = struct([]);
    stackCell = stacks(filePathStacked);
    for j_part = 1:numel(stackCell{1})
        results = [results; stackCell{1}{j_part}.result];
        time = time + stackCell{1}{j_part}.time;
        expParams = [expParams; stackCell{1}{j_part}.expParams];
    end
    save(filePathStacked, "results", "expParams", "time");
end