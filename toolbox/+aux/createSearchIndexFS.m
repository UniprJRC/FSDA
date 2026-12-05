function nPages=createSearchIndexFS(inputDir,outputFile)
%createSearchIndexFS creates the index used by the local search of the web documentation
%
% Required input arguments:
%
%   inputDir : folder containing the HTML files of the web documentation.
%              Character vector or string. Typically
%              (FSDAroot)\helpfiles\FSDAweb.
%
% Optional input arguments:
%
%  outputFile : full path of the JavaScript file to create. Character
%               vector or string. The default is
%               (FSDAroot)\helpfiles\FSDAweb\includesFS\fsdasearch_index.js,
%               the file loaded by includesFS/fsdasearch.js.
%               Example - 'C:\tmp\fsdasearch_index.js'
%               Data Types - char | string
%
% Output:
%
%    nPages : number of HTML pages written in the index. Scalar.
%
% More About:
%
% The web documentation (published in rosa.unipr.it/FSDA) uses a search
% box which runs entirely in the browser (includesFS/fsdasearch.js), so
% that no data of the visitors are sent to external search engines.
% This function scans all the HTML files inside inputDir and writes, for
% each of them, the file name, the title and the description (the content
% of meta name="description", which publishFS fills with the purpose of
% the function) in the variable FSDA_SEARCH_INDEX.
%
% See also: publishFS, CreateFSDAhelpFiles
%
% Copyright 2008-2026.
% Written by FSDA team
%
% $LastChangedDate::                      $: Date of the last commit

%{
    % Create the index for the web documentation.
    FSDAroot=fileparts(which('addFSDA2path'));
    inputDir=[FSDAroot filesep 'helpfiles' filesep 'FSDAweb'];
    nPages=aux.createSearchIndexFS(inputDir);
%}

%% Beginning of code
if nargin<2 || isempty(outputFile)
    FSDAroot=fileparts(which('addFSDA2path'));
    outputFile=fullfile(FSDAroot,'helpfiles','FSDAweb','includesFS','fsdasearch_index.js');
end
inputDir=char(inputDir);
outputFile=char(outputFile);

d=dir(fullfile(inputDir,'*.html'));
entries=cell(length(d),1);
ij=0;
for i=1:length(d)
    txt=fileread(fullfile(inputDir,d(i).name));

    tit=regexp(txt,'<title>(.*?)</title>','tokens','once','ignorecase');
    if isempty(tit)
        continue
    end
    tit=cleanText(tit{1});
    if isempty(tit)
        continue
    end

    desc='';
    metaTag=regexp(txt,'<meta[^>]*name="description"[^>]*>','match','once','ignorecase');
    if ~isempty(metaTag)
        cont=regexp(metaTag,'content="([^"]*)"','tokens','once');
        if ~isempty(cont)
            desc=cleanText(cont{1});
        end
    end
    if isempty(desc)
        % Static pages often have no meta description. Use their visible
        % opening text so the shared search can find them as well.
        body=regexp(txt,'<body[^>]*>([\s\S]*?)</body>', ...
            'tokens','once','ignorecase');
        if ~isempty(body)
            bodyText=regexprep(body{1}, ...
                '<script[^>]*>[\s\S]*?</script>',' ','ignorecase');
            bodyText=regexprep(bodyText, ...
                '<style[^>]*>[\s\S]*?</style>',' ','ignorecase');
            desc=cleanText(bodyText);
        end
    end
    if length(desc)>220
        desc=desc(1:220);
    end

    ij=ij+1;
    entries{ij}={d(i).name, tit, desc};
end
entries=entries(1:ij);

fid=fopen(outputFile,'w','n','UTF-8');
if fid==-1
    error('FSDA:createSearchIndexFS:WrngOutFile',['Output file ' outputFile ' is not writable'])
end
fprintf(fid,'%s',['window.FSDA_SEARCH_INDEX=' jsonencode(entries) ';']);
fprintf(fid,'\n');
fclose(fid);

nPages=ij;
disp(['Search index with ' num2str(nPages) ' pages written in ' outputFile])
end

function s=cleanText(s)
% Remove tags, decode the most common HTML entities and collapse spaces
s=regexprep(s,'<[^>]*>','');
s=strrep(s,'&nbsp;',' ');
s=strrep(s,'&lt;','<');
s=strrep(s,'&gt;','>');
s=strrep(s,'&quot;','"');
s=strrep(s,'&#39;','''');
s=strrep(s,'&amp;','&');
s=strtrim(regexprep(s,'\s+',' '));
end
