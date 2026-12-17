function filePath = FPFilePath(folderPath, fileName, postfix)

% Constructs the file path from input.
%
% INPUT:
%   folderPath (string) - path to the folder.
%   fileName (string) - base name of the file.
%   postfix (string) - postfix of the name of the file.
%
% OUTPUT:
%   filePath (string) - "'folderPath'/'fileName'_'postfix'".

arguments
    folderPath (1,1) string
    fileName (1,1) string
    postfix (1,1) string
end

filePath = sprintf("%s/%s_%s.mat", folderPath, fileName, postfix);