[~,~,fn2] = makeDelayExpsParams(1,0:30:420,"Transmission");
[par,fn1,fn3] = makeDelayExpsParamsIntRad(1,0:30:420,"Transmission",0.025);

for i = 1:numel(par)
    p = par(i);

    folderPath = fn1(p, i);
    postfix = fn2(p, i) + "_" + MCGroupFilePostfix(1);
    filePathBAD = MCFilePath(folderPath, "DUPLICATE_MCData", postfix)
    postfix = fn3(p, i) + "_" + MCGroupFilePostfix(1);
    filePathGOOD = MCFilePath(folderPath, "MCData", postfix)

    

   movefile(filePathBAD, filePathGOOD);
end