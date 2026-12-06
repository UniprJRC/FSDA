function replaceInFile(filePath,oldText,newText)
textIn=fileread(filePath);
if isempty(strfind(textIn,oldText))
    % The page may already contain the web header. In that case the
    % replacement has already been applied and this operation is complete.
    if ~isempty(strfind(textIn,newText))
        return
    end
    error('FSDA:CreateFSDAhelpFiles:TemplateHeader', ...
        'Neither header reference was found in %s: expected "%s" or "%s".', ...
        filePath,oldText,newText)
end
textIn=strrep(textIn,oldText,newText);
fid=fopen(filePath,'w','n','UTF-8');
if fid<0
    error('FSDA:CreateFSDAhelpFiles:TemplateWrite', ...
        'Could not update template %s.',filePath)
end
cleaner=onCleanup(@() fclose(fid));
fprintf(fid,'%s',textIn);
clear cleaner
end
