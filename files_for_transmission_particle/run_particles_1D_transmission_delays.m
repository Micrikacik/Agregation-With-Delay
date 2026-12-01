[paramArray, folderFun, postfixFun] = makeDelayExpsParams(1, 0:30:420, "Transmission");

MonteCarloManager(paramArray, folderFun, postfixFun)