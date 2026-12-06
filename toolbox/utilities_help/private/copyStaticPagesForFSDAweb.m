function FilesNotFound=copyStaticPagesForFSDAweb(pageNames,localRoot,webRoot)
FilesNotFound=cell(0,1);
for i=1:numel(pageNames)
    source=fullfile(localRoot,pageNames{i});
    target=fullfile(webRoot,pageNames{i});
    if ~isfile(source)
        FilesNotFound{end+1,1}=pageNames{i}; %#ok<AGROW>
        continue
    end
    [status,msg]=copyfile(source,target);
    if ~status
        error('FSDA:CreateFSDAhelpFiles:CopyStaticPage', ...
            'Could not copy static page %s: %s',source,msg)
    end
    replaceInFile(target,'includesFS/headJS.js','includesFS/headJSweb.js');
end
end
