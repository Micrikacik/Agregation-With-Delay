function folderPath = FPFolderPath(d, stepDelay, make)

arguments
    d
    stepDelay
    make = false
end     

folderPath = sprintf("FokkerPlanck/%iD/stepDelay%i", d, stepDelay);
if make && ~exist(folderPath,"dir")
    mkdir(folderPath)
end