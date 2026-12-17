function postfix = FPFilePostfix(d, stepDelay)

% Creates the default file postfix for the FokkerPlanck experiment.
%
% INPUT:
%   d (positive integer scalar) - dimension.
%   stepDelay (nonnegative integer scalar) - step delay.
%
% OUTPUT:
%   postfix (string) - "'d'D_'stepDelay'".

arguments
    d (1,1) double {mustBeInteger, mustBePositive, mustBeFinite}
    stepDelay (1,1) double {mustBeInteger, mustBeNonnegative, mustBeFinite}
end

postfix = sprintf("%iD_%i", d, stepDelay);
