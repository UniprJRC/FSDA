function outHELP=CreateFSDApointerFiles(InputCell,OUT)
%CreateFSDApointerFiles creates MATLAB Help pointers to online FSDA pages
%
% For each function in InputCell, this routine creates a compact HTML page
% under (FSDA root)/helpfiles/pointersHTML. MATLAB's release packaging step
% runs builddocsearchdb on that folder so Help search can find the pointers.
% Each pointer redirects to the corresponding page on the FSDA website.
%
% Required input arguments:
%   InputCell : Contents cell returned by makecontentsfileFS.
%   OUT       : Parsed output cell returned by publishFSallFiles.
%
% Output:
%   outHELP   : true when all pointer pages have been written.
%
% Copyright 2008-2026.
% Written by FSDA team

if size(InputCell,1)~=numel(OUT)
    error('FSDA:CreateFSDApointerFiles:WrongInput', ...
        'InputCell and OUT must contain the same number of entries.')
end

FSDAroot=fileparts(which('docsearchFS.m'));
pointerRoot=fullfile(FSDAroot,'helpfiles','pointersHTML');
if ~isfolder(pointerRoot)
    mkdir(pointerRoot)
end

% Remove stale pointers for functions no longer included in the release.
% fsda_product_page.html is not a function pointer and is kept: it is the
% entry page of FSDA in the contents of the MATLAB Help browser (target of
% helptoc.xml).
oldPointers=dir(fullfile(pointerRoot,'*.html'));
oldPointers=oldPointers(~strcmp({oldPointers.name},'fsda_product_page.html'));
for i=1:numel(oldPointers)
    delete(fullfile(pointerRoot,oldPointers(i).name))
end

baseURL='https://rosa.unipr.it/FSDA/';
for i=1:size(InputCell,1)
    name=InputCell{i,6};
    purpose=InputCell{i,7};
    parsed=OUT{i};
    if isempty(parsed)
        error('FSDA:CreateFSDApointerFiles:WrongFile', ...
            'Input file %s was not parsed by publishFS.',name)
    end

    target=[baseURL name '.html'];
    page=stringHTMLpointer(name,purpose,target);
    filePath=fullfile(pointerRoot,[name '.html']);
    [fid,errMsg]=fopen(filePath,'w','n','UTF-8');
    if fid<0
        error('FSDA:CreateFSDApointerFiles:OpenError', ...
            'Could not create pointer file %s: %s',filePath,errMsg)
    end
    cleaner=onCleanup(@() fclose(fid));
    fprintf(fid,'%s',page);
    clear cleaner
end
outHELP=true;
end

function page=stringHTMLpointer(name,purpose,target)
nameHTML=htmlEscape(name);
purposeHTML=htmlEscape(purpose);
targetHTML=htmlEscape(target);
targetJS=jsonencode(target);
page=sprintf([ ...
    '<!DOCTYPE html>\n' ...
    '<html itemscope="" xmlns="http://www.w3.org/1999/xhtml">\n' ...
    '<head>\n' ...
    '<meta charset="UTF-8">\n' ...
    '<title>%s</title>\n' ...
    '<meta content="refpage" name="chunktype">\n' ...
    '<meta content="function:%s" itemprop="refentity" name="refentity">\n' ...
    '<meta content="fcn" itemprop="pagetype" name="toctype">\n' ...
    '<meta content="ref/function" itemprop="infotype" name="infotype">\n' ...
    '<meta content="%s %s" itemprop="description" name="description">\n' ...
    '<meta http-equiv="refresh" content="0; URL=%s">\n' ...
    '<script>window.location.replace(%s);</script>\n' ...
    '</head>\n' ...
    '<body>\n' ...
    '<h1 itemprop="title">%s</h1>\n' ...
    '<p>%s</p>\n' ...
    '<p><a href="%s">Open the FSDA online documentation</a></p>\n' ...
    '</body>\n' ...
    '</html>\n'], ...
    nameHTML,nameHTML,nameHTML,purposeHTML,targetHTML,targetJS, ...
    nameHTML,purposeHTML,targetHTML);
end

function s=htmlEscape(s)
if isstring(s)
    s=char(s);
end
s=strrep(s,'&','&amp;');
s=strrep(s,'<','&lt;');
s=strrep(s,'>','&gt;');
s=strrep(s,'"','&quot;');
s=strrep(s,'''','&#39;');
end
