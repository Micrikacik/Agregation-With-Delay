function folderPath = FPFolderPath(d, stepDelay, make)

% Creates the default folder path for the FokkerPlanck experiment.
%
% INPUT:
%   d (positive integer scalar) - dimension.
%   stepDelay (nonnegative integer scalar) - step delay.
%   make (logical scalar) - if true, then create the directory if it does
%       not exist.
%
% OUTPUT:
%   postfix (string) - "FokkerPlanck/'d'D/stepDelay'stepDelay'".

arguments
    d (1,1) double {mustBeInteger, mustBePositive, mustBeFinite}
    stepDelay (1,1) double {mustBeInteger, mustBeNonnegative, mustBeFinite}
    make (1,1) logical = false
end     

folderPath = sprintf("FokkerPlanck/%iD/stepDelay%i", d, stepDelay);

if make && ~exist(folderPath,"dir")
    mkdir(folderPath)
end