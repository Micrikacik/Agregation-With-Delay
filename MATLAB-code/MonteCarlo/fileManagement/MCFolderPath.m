function folderPath = MCFolderPath(delayType, d, stepDelay, make)

arguments
    delayType
    d
    stepDelay
    make = false
end

folderPath = sprintf("MonteCarlo/delayType%s/%iD/stepDelay%i", delayType, d, stepDelay);
if make && ~exist(folderPath, "dir")
    mkdir(folderPath)
end