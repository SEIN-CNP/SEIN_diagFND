function localDataPath = diagFND_setLocalDataPath(varargin)
%
% input:  
%   diagFND_personalDataPath: optional, set to 1 if adding diagFND_personalDataPath
%
% when adding diagFND_personalDataPath, the following function should be in the
% root of this repo:
%
% function localDataPath = diagFND_personalDataPath()
%     'localDataPath = [/my/path/to/data];
%             
% diagFND_personalDataPath is ignored in .gitignore
%

if ~isempty(varargin)
    % add path to data
    if varargin{1}==1 && exist('diagFND_personalDataPath','file')
        localDataPath = diagFND_personalDataPath();
                
    elseif varargin{1}==1 && ~exist('diagFND_personalDataPath','file')
        sprintf(['add diagFND_personalDataPath function to add your localDataPath:\n'...
            '\n'...
            'function myDataPath = diagFND_personalDataPath()\n'...
            '\n'...
            'myDataPath.proj_dirinput = [/my/path/to/data];\n'...
            'myDataPath.proj_diroutput = [/my/path/to/output];\n'...
            '\n'...
            'this function is ignored in .gitignore'])
        return
    end
    
end

return