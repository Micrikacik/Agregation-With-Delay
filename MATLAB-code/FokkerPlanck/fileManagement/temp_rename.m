d = 2;

for stepDelay = 0:30:420
    if stepDelay < 180
        r = 1;
    else
        r = 2;
    end
    filepath = FPFilePath(FPFolderPath(d, stepDelay), "FPData", FPFilePostfix(d, stepDelay));
    l = load(filepath);
    result = l.result;
    expParams = l.expParams;
    time = l.time;
    new_filepath = FPFilePath(FPFolderPath(d, stepDelay), "FPData", FPFilePostfix(d, stepDelay) + sprintf("_rng%i", expParams.rngSeed));
    save(new_filepath, "result", "expParams", "time")
    delete(filepath)
end