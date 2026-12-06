function [fstring,citsCell,duplicateReport]=publishBibliography(InputCell,OUT, varargin)
%publishBibliography enables to create web page which contains the references inside the input .m files
%
%<a href="matlab: docsearchFS('publishBibliography')">Link to the help function</a>
%
% This routine uses as input the cell which is created with routine
% makecontentsfileFS.m and the cell created by publishFSallFiles.m and uses
% template file bibliographyEmpty.html
% which is contained inside:
% (main root of FSDA) filesep 'helpfiles' filesep 'FSDA;
% to create in a fully automatic way the bibliography file containing all
% the references.
% The output file (if the path is not specified in input option outputDir)
% will be created inside:
% (main root of FSDA) filesep 'helpfiles' filesep 'FSDA;
% and will have name bibliography.html
%
%
% Required input arguments:
%
%   InputCell: Cell created by function makecontentsfileFS.m. Cell. Cell
%              containing the names of all files which have to be
%              processed to produce the HTML file contanining the bibliography.
%  OUT       : Cell created by function publishFSallFiles.m. Cell.
%              Cell of length size(InputCell,1). OUT{i} contains
%              the output of the application of routine publishFS.m
%              to i-th file, i=1, 2, ..., lengthInputCell.
%
% Optional input arguments:
%
% webhelp :   Option which specifies the default path to create html file
%             containing the categorical list of functions.
%             Logical.
%             If webhelp is true, the output is produced in the path
%             (FSDA root)\helpfiles\FSDAweb.
%             If webhelp is false (default), the output is produced in the path
%             (FSDA root)\helpfiles\FSDA.
%             Note that this option is valid just if outpuDir option below
%             is omitted.
%             Example - 'webhelp',true
%             Data Types - logical
%
% outputDir : Output folder. String.
%             Output folder to which the HTML document is saved and where
%             template file function-cateEmpty.html is located, specified
%             as the comma-separated pair consisting of 'outputDir' and the
%             full path. You must specify the full path as a string, for
%             example 'C:\PublishedOutput'. Note that inside outputDir
%             there must be a file named "function-cateEmpty.html" which
%             contains the template to create the categorical list of
%             functions. The defaults of 'outputDir' are as follows:
%             if input option webhelp is false  outputDir is
%             (FSDA root)\helpfiles\FSDA path,
%             else if input option webhelp is true  outputDir is
%             (FSDA root)\helpfiles\FSDAweb path.
%             Remark - outputDir must be a valid path.
%             Example - 'outputDir','C:'
%             Data Types - string
%
% write2file: Option to write HTML file. Logical. Option which specifies
%             whether HTML file must be created or if just HTML string
%             fstring must be created. The default value of write2file is
%             true, that is html file is created
%             Example - 'write2file',false
%             Data Types - logical
%
%
% Output:
%
%       fstring: HTML string with all the references. Character.
%                The HTML file bibliography.html is also produced inside
%                folder specified by input option "outputDir" .
%                Each reference in the HTML page has an expandable list of
%                the functions that cite it, with links to their References
%                sections.
%     citsCell : References, associated file and path. Cell.
%                Cell with three columns.
%                First column = cleaned citation text.
%                Second column = FileName of associated file where citation
%                was found.
%                Third column = Path of associated file.
% duplicateReport : Potential duplicate pairs not automatically merged. Cell.
%                Seven columns: two references, source files and paths for
%                each reference, and the reason for review. The source-file
%                columns contain full paths. These pairs remain separate in
%                the bibliography.
%
% More About:
%
% Guidelines to create the references.
% [1] Example of book citation (note that the publisher town is not given and
% that the title of the book must be written in ""):
% Atkinson, A.C. and Riani, M. (2000), "Robust Diagnostic Regression
% Analysis", Springer Verlag.
% [2] Example of article citation (note that just the volume is given and that
% the name of the Journal is inside ""):
% Wong, C.K. and Easton, M.C. (1980), An Efficient Method for Weighted
% Sampling Without Replacement, "SIAM Journal of Computing", Vol. 9, pp.
% 111-113.
% [3] Example of InCollection (note that just the volume is given and that
% the name of the Journal is inside""):
% Riani, M., Cerioli, A., Atkinson, A.C., Perrotta, D. and Torti, F. (2008),
% Fitting Mixtures of Regression Lines with the Forward Search, in:
% "Mining Massive Data Sets for Security", Fogelman-Soulie F. et al. Eds.,
% pp. 271-286, IOS Press.
% [4] IMPORTANT.
% Extra information which is attached to a citation inside the MATLAB .m
% file but does not have to appear in the output file bibliography.html
% must be inserted inside square parenthesis.
% For example in the citation below inside the .m file:
%
% Rousseeuw, P.J., Perrotta D., Riani M. and Hubert, M. (2018), Robust
% Monitoring of Many Time Series with Application to Fraud Detection,
% "Econometrics and Statistics". [quoted below as RPRH].
%
% The string [quoted below as RPRH] does not appear in the bibliography.
% A trailing explanatory note in parentheses after the final citation period
% is also omitted from the bibliography.
%
%
% See also:    publishfunctionAlpha.m, publishfunctionCate.m, publishFS.m
%
%
% References:
%
% Copyright 2008-2025.
% Written by FSDA team
%
%
%<a href="matlab: docsearchFS('publishBibliography')">Link to the help function</a>
%
%$LastChangedDate:: 2018-06-12 19:18:50 #$: Date of the last commit
%
% Examples:
%
%

%{
    % Skip_example
    % publishBibliography with all the default options (and write2file false).
    % Create the requested input arguments.
    FileName='addFSDA2path';
    FullPath=which(FileName);
    %Navigate to the main folder of FSDA
    FSDAroot=fileparts(FullPath);
    cd(FSDAroot)
    % Specify subfolders of main folders for which contents file has to be
    % created
    InclDir={'graphics' 'regression' 'multivariate' 'clustering' 'combinatorial' ...
        'examples' 'utilities' 'utilities_stat' 'utilities_help'};
    ExclDir={'privateFS'  'datasets'};
    % Create list of folders which must have the personalized contents file
    list = findDir(FSDAroot,'InclDir',InclDir,'ExclDir',ExclDir);
    % Crete personalized contents file for main folder of FSDA
    % and required subfolders.
    force=false;
    warning('off')
    [FilesIncluded,FilesExcluded]=makecontentsfileFS('dirpath',list,'FilterFileContent','%FScategory:','force',force,...
            'printOutputCell','Contents.m');
    [~,OUT]=publishFSallFiles(FilesIncluded, 'evalCode','false',...
            'write2file',false,'ErrWrngSeeAlso',false,'msg',false);
    warning('on')
    % Create HTML file containing all the items which make up the bibliography
    fileBiblio=publishBibliography(FilesIncluded,OUT,'write2file',false);
    
%}

%{
    % Example of use of option outputDir.
    % Create bibliography.html in the main root of FSDA.
    FileName='addFSDA2path';
    FullPath=which(FileName);
    %Navigate to the main folder of FSDA
    FSDAroot=fileparts(FullPath);
    cd(FSDAroot)
    % Specify file path where bibliography file has to be created.
    outputPath=pwd;
    % Specify subfolders of main folders for which contents file has to be
    % created
    InclDir={'graphics' 'regression' 'multivariate' 'clustering' 'combinatorial' ...
        'examples' 'utilities' 'utilities_stat' 'utilities_help'};
    ExclDir={'privateFS'  'datasets'};
    % Create list of folders which must have the personalized contents file
    list = findDir(FSDAroot,'InclDir',InclDir,'ExclDir',ExclDir);
    % Create personalized contents file for main folder of FSDA
    % and required subfolders.
    force=false;
    warning('off')
    [FilesIncluded,FilesExcluded]=makecontentsfileFS('dirpath',list,'FilterFileContent','%FScategory:','force',force,'printOutputCell','Contents.m');
    [~,OUT]=publishFSallFiles(FilesIncluded, 'evalCode','false','write2file',false,'ErrWrngSeeAlso',false,'msg',false);
    warning('on')
    % Finally create bibliography file and put its content inside variable fileBiblio
    fileBiblio=publishBibliography(FilesIncluded,OUT,'outputDir',outputPath,'write2file',true);
%}

%{
    % Example where second output is returned.
    % Skip_example
    % In this case output Citations contains the list of the citations
    % which have been found.
    FileName='addFSDA2path';
    FullPath=which(FileName);
    %Navigate to the main folder of FSDA
    FSDAroot=fileparts(FullPath);
    cd(FSDAroot)
    % Specify subfolders of main folders for which contents file has to be
    % created
    InclDir={'graphics' 'regression' 'multivariate' 'clustering' 'combinatorial' ...
        'examples' 'utilities' 'utilities_stat' 'utilities_help'};
    ExclDir={'privateFS'  'datasets'};
    % Create list of folders which must have the personalized contents file
    list = findDir(FSDAroot,'InclDir',InclDir,'ExclDir',ExclDir);
    % Create personalized contents file for main folder of FSDA
    % and required subfolders.
    force=false;
    warning('off')
    [FilesIncluded,FilesExcluded]=makecontentsfileFS('dirpath',list,'FilterFileContent','%FScategory:','force',force,'printOutputCell','Contents.m');
    [~,OUT]=publishFSallFiles(FilesIncluded, 'evalCode','false','write2file',false,'ErrWrngSeeAlso',false,'msg',false);
    warning('on')
    % Finally create bibliography file and put its content inside variable fileBiblio
    % output variable Citations shows where each refernce has been found.
   [fileBiblio,Citations]=publishBibliography(FilesIncluded,OUT,'write2file',false);
   %  disp(Citations)
%}


%% Beginning of code


% % Use file separator of current operating system
% % \ = Windows
% % / = Unix
fsep=filesep;
write2file=true;

if nargin>1
    [varargin{:}] = convertStringsToChars(varargin{:});
    UserOptions=varargin(1:2:length(varargin));
    checklms2 = strcmp(UserOptions,'webhelp');
    if sum(checklms2)
        webhelp = varargin{2*find(checklms2)};
    else
        webhelp=false;
    end
else
    webhelp=false;
end

FileWithFullPath=which('docsearchFS.m');
[pathFSDAstr]=fileparts(FileWithFullPath);

inputDir=[pathFSDAstr fsep 'helpfiles' fsep 'FSDA'];

if webhelp == false
    outputDir=inputDir;
else
    outputDir=[pathFSDAstr fsep 'helpfiles' fsep 'FSDAweb'];
end

if nargin>3
    options=struct('outputDir',outputDir,'webhelp',webhelp,'write2file',write2file);
    
    [varargin{:}] = convertStringsToChars(varargin{:});
    UserOptions=varargin(1:2:length(varargin));
    % Check if number of supplied options is valid
    if length(varargin) ~= 2*length(UserOptions)
        error('FSDA:publishBilbiography:WrongInputOpt','Number of supplied options is invalid. Probably values for some parameters are missing.');
    end
    % Check if user options are valid options
    aux.chkoptions(options,UserOptions)
    
    % Write in structure 'options' the options chosen by the user
    for i=1:2:length(varargin)
        options.(varargin{i})=varargin{i+1};
    end
    
    outputDir=options.outputDir;
    write2file=options.write2file;
end


citsCell=extractRefs(OUT, InputCell);
% Remove annotations from the citation text while retaining each source row.
for i=1:size(citsCell,1)
    citsCell{i,1}=removeReferenceAnnotations(citsCell{i,1});
end
citsCell=sortrows(citsCell,1);

% Build one canonical display entry per confidently matched reference.
% Keep possible same-author/year matches separate and return them for review.
[uniqueReferences,duplicateReport,referenceSources]= ...
    deduplicateReferences(citsCell);

% Create 'bibliography.html' file for all unique references inside all
% MATLAB source files.

% strInsert is the string which will contain all the citations in HTML format
strInsert='';

for ii = 1:numel(uniqueReferences)
    refEntry=uniqueReferences{ii};
    refText=refEntry;
    
    % write in italic what is inside double quotes
    dbquotesVect=regexp(refText,'\"');
    if (~isempty(dbquotesVect))
        try
            tmpText=[ refText(1:dbquotesVect(1)-1) '<i>' ...
                refText(dbquotesVect(1)+1:dbquotesVect(2)-1) '</i>' ...
                refText(dbquotesVect(2)+1:end)];
        catch
            disp('-------------------------------------')
            disp('Missing qutotation mark in reference')
            disp(refText)
            error('FSDA:publishBilbiography:WrongInput','Missing symbol ''"'' in the above reference');
        end
        refText=tmpText;
    end

    sourceHTML=referenceSourcesHTML(referenceSources{ii},refText);
    strInsert=[strInsert sourceHTML newline]; %#ok<AGROW>
end

% Insert hypertextual link to all http or https references
strInsert=regexprep(strInsert,'(https?://(?:\w*[\.-]*/*)*)','<a href="$1">$1</a>');

strInsert = [strInsert '<p><hr /> <center><i>This page has been automatically generated' ...
    ' by our routine <a href="publishBibliography.html">publishBibliography</a></i> </center></p>' newline];


%% Open input bibliographyEmpty.html file put it in a string and do a series of preliminary operations
% bibliographyEmpty.html is in (FSDAroot) filesep helpfiles filesep FSDA
FileWithFullPath=[inputDir fsep 'bibliographyEmpty.html'];

fileID = fopen(char(FileWithFullPath), 'r');

if fileID==-1
    disp(['Path: '''  inputDir ''' must  contain a file named  ''bibliographyEmpty.html'''])
    error('FSDA:publishBibliography:WrongPath','Input  template file not found')
end

% Insert the file into fstring
fstring=fscanf(fileID,'%c');

[~,finHTMLTEXT] =regexp(fstring,'BEGINNING OF FSDA TEXT');

% Insert inside fstring all the citations
fstring=[fstring(1:finHTMLTEXT+3) strInsert fstring(finHTMLTEXT+4:end)];

name='bibliography';
if write2file == true
    file1ID=fopen([outputDir fsep name '.html'],'w');
    
    if file1ID==-1
        
        if ismac || isunix
            errmsg= [' Path ' outputDir '/' name '.html does not exist or output file '  name '.html is not writable'];
        elseif ispc
            outputDir=strrep(outputDir,'\','\\');
            errmsg= [' Path ' outputDir '\\' name '.html does not exist or output file '  name '.html is not writable'];
        else
            errmsg= [' Path ' outputDir '/' name '.html does not exist or output file '  name '.html is not writable'];
        end
        
        error('FSDA:publishBibliography:WrngOutFolder',errmsg);
    end
    
    fprintf(file1ID,'%s',fstring);
end
fclose('all');

end

function References=extractRefs(OUT, FilesIncluded)
% Creates a table of references from input struct OUT and list of files
% FilesIncluded

% Make sure that empty elements of OUT are removed
boo=cellfun(@isempty,OUT);
OUT=OUT(~boo);
FilesIncluded=FilesIncluded(~boo,:);

ri=size(OUT,1);
% References is a cell with three columns
% First column = citation
% Second column = FileName of associated file
% Third column = Path of associated file
References=cell(5000,3);
j=1;
for ii=1:ri
    
    fileRefs=OUT{ii,1}.References;
    refsRows=size(fileRefs,1);
    for jj=1:refsRows
        References{j,1}=removeExtraSpacesLF(fileRefs{jj});
        References(j,2)=FilesIncluded(ii,1);
        References(j,3)=FilesIncluded(ii,9);
        j=j+1;
    end
end
References=References(1:j-1,:);
end

function reference=removeReferenceAnnotations(reference)
% Remove explicitly marked trailing notes and standalone trailing comments.
reference=strtrim(reference);
annotationPattern=['\s*\[[^\]]*\]\s*[\.,;]*\s*' char(39) '*\s*$'];
reference=regexprep(reference,annotationPattern,'');
reference=strtrim(reference);

% Remove a final parenthetical note only when it follows a sentence-ending
% period. The scan supports nested parentheses, as in C_p(kappa).
if isempty(reference) || reference(end)~=')'
    return
end

depth=0;
openParenthesis=[];
for i=length(reference):-1:1
    if reference(i)==')'
        depth=depth+1;
    elseif reference(i)=='('
        depth=depth-1;
        if depth==0
            openParenthesis=i;
            break
        end
    end
end
if isempty(openParenthesis)
    return
end
prefix=reference(1:openParenthesis-1);
if ~isempty(regexp(prefix,'\.\s+$','once'))
    reference=strtrim(prefix);
end
end

function [uniqueReferences,duplicateReport,referenceSources]= ...
        deduplicateReferences(citsCell)
% Match exact identifiers first, then compare normalized citation tokens.
% Fuzzy matching is restricted to the same author list and year. Possible
% cross-year matches are reported but are never merged automatically.

n=size(citsCell,1);
parent=(1:n)';
textMap=containers.Map('KeyType','char','ValueType','double');
doiMap=containers.Map('KeyType','char','ValueType','double');
isbnMap=containers.Map('KeyType','char','ValueType','double');
info=cell(n,1);
authorYearMap=containers.Map('KeyType','char','ValueType','any');
reportMap=containers.Map('KeyType','char','ValueType','any');

for i=1:n
    reference=citsCell{i,1};
    info{i}=referenceComparisonInfo(reference);

    key=info{i}.textKey;
    if ~isempty(key)
        mapKey=['text:' key];
        if isKey(textMap,mapKey)
            parent=mergeReferenceRows(parent,i,textMap(mapKey));
        else
            textMap(mapKey)=i;
        end
    end

    identifiers=extractReferenceDOIs(reference);
    for j=1:numel(identifiers)
        mapKey=['doi:' identifiers{j}];
        if isKey(doiMap,mapKey)
            parent=mergeReferenceRows(parent,i,doiMap(mapKey));
        else
            doiMap(mapKey)=i;
        end
    end

    identifiers=extractReferenceISBNs(reference);
    for j=1:numel(identifiers)
        mapKey=['isbn:' identifiers{j}];
        if isKey(isbnMap,mapKey)
            parent=mergeReferenceRows(parent,i,isbnMap(mapKey));
        else
            isbnMap(mapKey)=i;
        end
    end

    % A numbered institutional report can identify the same work even when
    % its citations show different years. Require matching authors, report
    % number, institution, and substantial citation-text agreement.
    if ~isempty(info{i}.reportID) && info{i}.hasStanford && ...
            ~isempty(info{i}.authorKey)
        reportKey=[info{i}.authorKey '|stanford|' info{i}.reportID];
        if isKey(reportMap,reportKey)
            rows=reportMap(reportKey);
            for j=1:numel(rows)
                other=rows(j);
                similarity=referenceTokenSimilarity(info{i}.tokens, ...
                    info{other}.tokens,info{i}.year,info{other}.year);
                if similarity>=0.65
                    parent=mergeReferenceRows(parent,i,other);
                end
            end
            reportMap(reportKey)=[rows i];
        else
            reportMap(reportKey)=i;
        end
    end

    if ~isempty(info{i}.authorYearKey)
        if isKey(authorYearMap,info{i}.authorYearKey)
            rows=authorYearMap(info{i}.authorYearKey);
            for j=1:numel(rows)
                other=rows(j);
                similarity=referenceTokenSimilarity(info{i}.tokens, ...
                    info{other}.tokens,info{i}.year,info{other}.year);
                sameReport=~isempty(info{i}.reportID) && ...
                    strcmp(info{i}.reportID,info{other}.reportID) && ...
                    hasSharedReportInstitution(info{i},info{other});
                if (similarity>=0.88 && min(numel(info{i}.tokens), ...
                        numel(info{other}.tokens))>=9) || ...
                        (sameReport && similarity>=0.65)
                    parent=mergeReferenceRows(parent,i,other);
                end
            end
            authorYearMap(info{i}.authorYearKey)=[rows i];
        else
            authorYearMap(info{i}.authorYearKey)=i;
        end
    end
end

roots=zeros(n,1);
for i=1:n
    roots(i)=findReferenceRoot(parent,i);
end

groupRoots=unique(roots);
uniqueReferences=cell(0,1);
groupMembers=cell(0,1);
groupInfo=cell(0,1);
groupSourcePages=cell(0,1);
for i=1:numel(groupRoots)
    members=find(roots==groupRoots(i));
    references=citsCell(members,1);
    if all(cellfun(@isempty,references))
        continue
    end
    [canonicalReference,coreReference]=mergeReferenceVariants(references);
    if isempty(canonicalReference)
        continue
    end
    uniqueReferences{end+1,1}=canonicalReference; %#ok<AGROW>
    groupMembers{end+1,1}=members; %#ok<AGROW>
    groupInfo{end+1,1}=referenceComparisonInfo(coreReference); %#ok<AGROW>
    groupSourcePages{end+1,1}=referenceSourcePageNames(citsCell,members); %#ok<AGROW>
end

% Preserve alphabetical display order and keep the source groups aligned.
[uniqueReferences,sortOrder]=sort(uniqueReferences);
groupMembers=groupMembers(sortOrder);
groupInfo=groupInfo(sortOrder);
referenceSources=groupSourcePages(sortOrder);

duplicateReport={'Reference 1','Reference 2', ...
    'Source file paths for reference 1','Source file paths for reference 2', ...
    'Paths for reference 1','Paths for reference 2','Reason for review'};
authorMap=containers.Map('KeyType','char','ValueType','any');
for i=1:numel(groupInfo)
    key=groupInfo{i}.authorKey;
    if isempty(key)
        continue
    end
    if isKey(authorMap,key)
        indices=authorMap(key);
        authorMap(key)=[indices i];
    else
        authorMap(key)=i;
    end
end
authorKeys=keys(authorMap);
for k=1:numel(authorKeys)
    indices=authorMap(authorKeys{k});
    for i=1:numel(indices)-1
        for j=i+1:numel(indices)
            group1=indices(i);
            group2=indices(j);
            first=groupInfo{group1};
            second=groupInfo{group2};
            sameYear=~isempty(first.year) && strcmp(first.year,second.year);
            if sameYear
                similarity=referenceTokenSimilarity(first.tokens,second.tokens, ...
                    first.year,second.year);
                % High similarity pairs should already have been merged. Report
                % only plausible remaining variants for manual inspection.
                if similarity<0.55 || min(numel(first.tokens), ...
                        numel(second.tokens))<8
                    continue
                end
                reason=sprintf('Same authors and year; token overlap %.2f', ...
                    similarity);
            else
                if isempty(first.year) || isempty(second.year)
                    continue
                end
                similarity=referenceTokenSimilarity(first.tokens,second.tokens, ...
                    first.year,second.year);
                if similarity<0.85 || min(numel(first.tokens), ...
                        numel(second.tokens))<9
                    continue
                end
                reason=sprintf(['Same authors and highly similar citation, ' ...
                    'but years differ (%s vs %s); review before merging'], ...
                    first.year,second.year);
            end

            members1=groupMembers{group1};
            members2=groupMembers{group2};
            files1=referenceSourceFilePaths(citsCell,members1);
            files2=referenceSourceFilePaths(citsCell,members2);
            paths1=unique(citsCell(members1,3));
            paths2=unique(citsCell(members2,3));
            duplicateReport(end+1,:)={uniqueReferences{group1}, ...
                uniqueReferences{group2},joinReferenceValues(files1), ...
                joinReferenceValues(files2),joinReferenceValues(paths1), ...
                joinReferenceValues(paths2),reason}; %#ok<AGROW>
        end
    end
end
end

function info=referenceComparisonInfo(reference)
% Extract normalized tokens and the identifiers used by the matcher.
core=stripReferenceLinksAndDOI(removeReferenceAnnotations(reference));
core=regexprep(core,'<[^>]*>',' ');
core=strrep(core,'*','');
core=strrep(core,'&',' and ');
core=strrep(core,char(8211),'-');
core=strrep(core,char(8212),'-');
core=strrep(core,char(8217),char(39));
core=regexprep(core,'(?i)\bj\.?\s+machine learning research\b', ...
    'journal of machine learning research');
core=regexprep(core,'(?i)\bj\.?\s+computational and graphical statistics\b', ...
    'journal of computational and graphical statistics');
core=regexprep(core,'(?i)\btech\.?\s+rep\.?\s*','technical report ');
core=regexprep(core,'(?i)\bvol(?:ume)?\.?\s*(?=\d)',' ');
core=regexprep(core,'(?i)\bpp?\.?\s*(?=\d)',' ');
core=regexprep(core,'(?i)\b(?:no\.?|number)\s*(?=\d)',' ');
core=lower(core);
yearStart=regexp(core,'\(\s*\d{4}[a-z]?\s*\)','once');
if isempty(yearStart)
    tokens=regexp(core,'[a-z]+|\d+','match');
else
    authorTokens=regexp(core(1:yearStart-1),'[a-z]+|\d+','match');
    % One-letter tokens in the author block are initials. Keep one-letter
    % terms after the year because they can distinguish titles (for example,
    % software or variable names).
    authorTokens=authorTokens(cellfun(@numel,authorTokens)>1);
    remainingTokens=regexp(core(yearStart:end),'[a-z]+|\d+','match');
    tokens=[authorTokens remainingTokens];
end
textKey=strjoin(tokens,' ');

yearMatch=regexpi(reference,'\((\d{4}[a-z]?)\)','tokens','once');
year='';
if ~isempty(yearMatch)
    year=lower(yearMatch{1});
end
authorKey=referenceAuthorKey(reference);
authorYearKey='';
if ~isempty(authorKey) && ~isempty(year)
    authorYearKey=[authorKey '|' year];
end

reportMatch=regexpi(core,'(?:technical\s+report)\s+(?:no\.?\s*)?(\d+)', ...
    'tokens','once');
reportID='';
if ~isempty(reportMatch)
    reportID=reportMatch{1};
end

info=struct('tokens',{tokens},'textKey',textKey,'authorKey',authorKey, ...
    'authorYearKey',authorYearKey,'year',year,'reportID',reportID, ...
    'hasStanford',~isempty(regexpi(core,'\bstanford\b','once')));
end

function key=referenceAuthorKey(reference)
% Use surnames before the year and ignore initials and name punctuation.
yearStart=regexp(reference,'\(\s*\d{4}[a-z]?\s*\)','once');
if isempty(yearStart)
    key='';
    return
end
authorText=reference(1:yearStart-1);
names=regexpi(authorText,'[a-z]+','match');
keep=cellfun(@numel,names)>1;
names=names(keep);
names=cellfun(@lower,names,'UniformOutput',false);
names=names(~ismember(names,{'and','et'}));
key=strjoin(names,'');
end

function similarity=referenceTokenSimilarity(tokens1,tokens2,year1,year2)
% Use token containment to tolerate citations that omit some metadata.
tokens1=unique(tokens1);
tokens2=unique(tokens2);
if ~isempty(year1)
    tokens1(strcmp(tokens1,year1))=[];
end
if ~isempty(year2)
    tokens2(strcmp(tokens2,year2))=[];
end
if isempty(tokens1) || isempty(tokens2)
    similarity=0;
else
    similarity=numel(intersect(tokens1,tokens2))/min(numel(tokens1),numel(tokens2));
end
end

function yes=hasSharedReportInstitution(info1,info2)
yes=info1.hasStanford && info2.hasStanford;
end

function core=stripReferenceLinksAndDOI(reference)
core=regexprep(reference,'https?://[^\s<>]+','');
core=regexprep(core,'(?i)doi\s*:?\s*10\.\d{4,9}/[^\s,;<>]+','');
core=regexprep(core,'10\.\d{4,9}/[^\s,;<>]+','');
core=regexprep(core,'[,;\s]+$','');
core=strtrim(core);
end

function [canonicalReference,coreReference]=mergeReferenceVariants(references)
% Select the cleanest citation and append the union of available links.
cores=cell(size(references));
scores=zeros(size(references));
allURLs=cell(0,1);
allDOIs=cell(0,1);
for i=1:numel(references)
    reference=references{i};
    cores{i}=stripReferenceLinksAndDOI(reference);
    scores(i)=length(cores{i});
    if ~isempty(cores{i}) && any(cores{i}(end)=='.!?')
        scores(i)=scores(i)+2;
    end
    % Prefer the singular page marker when a citation gives one page only.
    % This prevents a less careful "pp. 140" variant from winning solely
    % because it contains one additional character.
    if ~isempty(regexpi(cores{i},'\bpp\.?\s*\d+\s*[.,;]?\s*$','once'))
        scores(i)=scores(i)-2;
    end
    urls=extractReferenceURLs(reference);
    allURLs=appendUniqueText(allURLs,urls);
    dois=extractReferenceDOIs(reference);
    allDOIs=appendUniqueText(allDOIs,dois);
end
[~,best]=max(scores);
coreReference=cores{best};
canonicalReference=coreReference;

% Retain all distinct source URLs. Add a DOI link when the DOI was supplied
% without a URL that already contains it.
for i=1:numel(allDOIs)
    doi=allDOIs{i};
    doiAlreadyLinked=false;
    for j=1:numel(allURLs)
        if ~isempty(strfind(lower(allURLs{j}),lower(doi))) %#ok<STREMP>
            doiAlreadyLinked=true;
            break
        end
    end
    if ~doiAlreadyLinked
        allURLs{end+1,1}=['https://doi.org/' doi]; %#ok<AGROW>
    end
end

if ~isempty(allURLs)
    % Keep terminal punctuation before the appended URLs, if present, so it
    % is not captured as part of the hyperlink.
    if ~isempty(canonicalReference) && canonicalReference(end)=='.'
        canonicalReference=canonicalReference(1:end-1);
    end
    canonicalReference=[strtrim(canonicalReference) ', ' ...
        joinReferenceValues(allURLs)];
end
end

function urls=extractReferenceURLs(reference)
urls=regexp(reference,'https?://[^\s<>]+','match');
for i=1:numel(urls)
    urls{i}=regexprep(urls{i},'[.,;]+$','');
end
urls=appendUniqueText(cell(0,1),urls);
end

function dois=extractReferenceDOIs(reference)
dois=regexpi(reference,'10\.\d{4,9}/[^\s,;<>]+','match');
for i=1:numel(dois)
    dois{i}=regexprep(dois{i},'[.,;:]+$','');
    dois{i}=lower(dois{i});
end
dois=appendUniqueText(cell(0,1),dois);
end

function isbns=extractReferenceISBNs(reference)
% Extract ISBN values only when the citation explicitly labels an ISBN.
matches=regexpi(reference,'ISBN(?:-1[03])?\s*:?\s*([0-9Xx-]{10,17})', ...
    'tokens');
isbns=cell(0,1);
for i=1:numel(matches)
    isbn=upper(regexprep(matches{i}{1},'-',''));
    if ~any(strcmp(isbns,isbn))
        isbns{end+1,1}=isbn; %#ok<AGROW>
    end
end
end

function values=appendUniqueText(values,items)
for i=1:numel(items)
    item=items{i};
    if isempty(item)
        continue
    end
    if ~any(strcmpi(values,item))
        values{end+1,1}=item; %#ok<AGROW>
    end
end
end

function parent=mergeReferenceRows(parent,row1,row2)
root1=findReferenceRoot(parent,row1);
root2=findReferenceRoot(parent,row2);
if root1~=root2
    parent(root2)=root1;
end
end

function root=findReferenceRoot(parent,row)
while parent(row)~=row
    row=parent(row);
end
root=row;
end

function filePaths=referenceSourceFilePaths(citsCell,members)
% Return unique full paths while preserving each filename-directory pairing.
filePaths=cell(numel(members),1);
for i=1:numel(members)
    row=members(i);
    filePaths{i}=fullfile(citsCell{row,3},citsCell{row,2});
end
filePaths=unique(filePaths);
end

function pageNames=referenceSourcePageNames(citsCell,members)
% Return the unique function page names that cite a reference.
pageNames=cell(0,1);
for i=1:numel(members)
    sourceFile=citsCell{members(i),2};
    if isstring(sourceFile) && isscalar(sourceFile)
        sourceFile=char(sourceFile);
    end
    if ~ischar(sourceFile) || isempty(sourceFile)
        continue
    end
    [~,pageName]=fileparts(sourceFile);
    if ~isempty(pageName)
        pageNames{end+1,1}=pageName; %#ok<AGROW>
    end
end
pageNames=unique(pageNames,'stable');
end

function sourceHTML=referenceSourcesHTML(pageNames,referenceText)
% Create an expandable reference row with links to its citing function pages.
if isempty(pageNames)
    sourceHTML=['<div class="bibliography-entry" ' ...
        'style="margin:0 0 10px 0;">' referenceText '</div>'];
    return
end

numberOfPages=numel(pageNames);
if numberOfPages==1
    functionWord='function';
else
    functionWord='functions';
end
sourceHTML=['<details class="bibliography-entry citation-sources" ' ...
    'style="margin:0 0 10px 0;">' ...
    '<summary title="Show or hide the functions that cite this reference" ' ...
    'style="display:block; list-style:none; cursor:pointer;">' ...
    '<span class="reference-text">'];
sourceHTML=[sourceHTML referenceText ...
    '<span class="citation-toggle" style="display:inline-block; ' ...
    'vertical-align:baseline; margin-left:6px; padding:3px 8px; ' ...
    'border:1px solid #0b789f; border-radius:4px; ' ...
    'background:#eaf6fa; color:#006b8f; font-weight:600; ' ...
    'cursor:pointer; text-decoration:underline;">' ...
    sprintf('Cited in %d %s &#9662;',numberOfPages,functionWord) ...
    '</span></span></summary>' ...
    '<div class="citation-source-list" style="margin:5px 0 0 0; ' ...
    'padding:8px 10px; background:#f7fbfc; ' ...
    'border:1px solid #c5dfe8; border-radius:4px; ' ...
    'overflow-wrap:anywhere;">'];
for i=1:numberOfPages
    pageName=pageNames{i};
    href=escapeBibliographyHTMLAttribute([pageName '.html#References']);
    label=escapeBibliographyHTMLText(pageName);
    sourceHTML=[sourceHTML '<a href="' href '">' label '</a>']; %#ok<AGROW>
    if i<numberOfPages
        sourceHTML=[sourceHTML ', ']; %#ok<AGROW>
    end
end
sourceHTML=[sourceHTML '</div></details>'];
end

function text=escapeBibliographyHTMLText(text)
% Escape HTML text while preserving entities already present.
text=regexprep(text, ...
    '&(?!(?:[A-Za-z][A-Za-z0-9]*|#\d+|#x[0-9A-Fa-f]+);)','&amp;');
text=strrep(text,'<','&lt;');
text=strrep(text,'>','&gt;');
end

function attribute=escapeBibliographyHTMLAttribute(attribute)
% Escape text for insertion into a quoted HTML attribute.
attribute=escapeBibliographyHTMLText(attribute);
attribute=strrep(attribute,char(34),'&quot;');
attribute=strrep(attribute,char(39),'&#39;');
end

function text=joinReferenceValues(values)
if isempty(values)
    text='';
    return
end
text=values{1};
for i=2:numel(values)
    text=[text '; ' values{i}]; %#ok<AGROW>
end
end

%FScategory:UTIHELP
