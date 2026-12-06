function restoreFSDAWorkspace(originalNames,originalValues)
%restoreFSDAWorkspace removes example variables and restores saved base values.

currentNames=evalin('base','who');
newNames=setdiff(currentNames,originalNames);
for i=1:numel(newNames)
    try
        evalin('base',['clear ' newNames{i}]);
    catch ME
        warning('FSDA:publishFSallFiles:WorkspaceCleanup', ...
            'Could not remove base-workspace variable %s: %s', ...
            newNames{i},ME.message)
    end
end

for i=1:numel(originalNames)
    try
        assignin('base',originalNames{i},originalValues{i});
    catch ME
        warning('FSDA:publishFSallFiles:WorkspaceRestore', ...
            'Could not restore base-workspace variable %s: %s', ...
            originalNames{i},ME.message)
    end
end
end
