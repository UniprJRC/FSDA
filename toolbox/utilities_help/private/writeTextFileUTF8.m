function writeTextFileUTF8(filePath,textIn)
fid=fopen(filePath,'w','n','UTF-8');
if fid<0
    error('FSDA:CreateFSDAhelpFiles:SearchAssetWrite', ...
        'Could not update FSDA search asset: %s',filePath)
end
cleaner=onCleanup(@() fclose(fid));
fprintf(fid,'%s',textIn);
clear cleaner
end
