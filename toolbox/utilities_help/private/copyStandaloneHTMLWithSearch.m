function copyStandaloneHTMLWithSearch(source,target)
if ~isfile(source)
    error('FSDA:CreateFSDAhelpFiles:MissingStaticPage', ...
        'Static page was not found: %s',source)
end
page=fileread(source);
headEnd=regexp(page,'</head\s*>','start','once','ignorecase');
bodyTag=regexp(page,'<body[^>]*>','match','once','ignorecase');
if isempty(headEnd) || isempty(bodyTag)
    error('FSDA:CreateFSDAhelpFiles:StaticPageMarkup', ...
        'Expected head and body tags in static page %s.',source)
end
scripts=sprintf([ ...
    '\n<script src="includesFS/fsdasearch_index.js"></script>' ...
    '\n<script src="includesFS/fsdasearch.js"></script>\n']);
page=[page(1:headEnd-1) scripts page(headEnd:end)];
bodyMatch=regexp(page,'<body[^>]*>','match','once','ignorecase');
bodyStart=regexp(page,'<body[^>]*>','start','once','ignorecase');
bodyInsert=bodyStart+length(bodyMatch);
searchBox=sprintf(['\n<div style="font-family:Arial,Helvetica,sans-serif;' ...
    ' text-align:right; margin:8px;">' ...
    '<div class="fsda-search"></div></div>\n']);
page=[page(1:bodyInsert) searchBox page(bodyInsert+1:end)];
fid=fopen(target,'w','n','UTF-8');
if fid<0
    error('FSDA:CreateFSDAhelpFiles:StaticPageWrite', ...
        'Could not write static page %s.',target)
end
cleaner=onCleanup(@() fclose(fid));
fprintf(fid,'%s',page);
clear cleaner
end
