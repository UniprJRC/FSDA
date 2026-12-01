function setToolboxStartEnd(toolboxFile, varargin)
%setToolboxStartEnd sets release compatibility in ToolboxPackagingConfiguration.prj file
%
%<a href="matlab: docsearchFS('setToolboxStartEnd')">Link to the help function</a>
%
% Required input arguments:
%
%    toolboxFile:  Toolbox packaging configuration file. Character or String.
%                  Absolute or relative path of the MATLAB file which
%                  contains the Toolbox Packaging Project. Note that this
%                  file must have a .prj extension.
%                  Example - ['tmp' filesep 'ToolboxPackagingConfiguration.prj']
%                  Data Types - Character or string scalar.
%
% Optional input arguments:
%
%   startVersion: Oldest release. Character or String or empty value (default).
%                 Oldest release for which compatibility is ensured in the
%                 format R[4digitsyear][a|b].
%                 For example if startVersion is 'R2017b' it means that
%                 compatibility is ensured from MATLAB 2017b. If this
%                 option is empty older release is automatically set to
%                 that of five years older than the currect release. For
%                 example if current release is R2021b startVersion is
%                 automatically set to 'R2016b'.
%               Example - 'startVersion','R2018a'
%               Data Types - Character or string scalar.
%
%   endVersion:   Newest releases. Character or String or empty value (default).
%                 Newest release for which compatibility is ensured in the
%                 format R[4digitsyear][a|b].
%                 For example if Newest is 'R2021b' it means that
%                 compatibility is ensured up to MATLAB 2021b. If this
%                 option is empty newest release is automatically set to
%                 currect release. For example if current release is R2021b endVersion is
%                 automatically set to 'R2021b'.
%               Example - 'endVersion','R2021b'
%               Data Types - Character or string scalar.
%
%
%
% Output:
%
%
% See also:  CreateFSDAtoolboxFile.m, CreateFSDAhelpFiles.m
%
% References:
%
% Acknowledgements:
%
% We would like to thank Jos Martin and the packaging team of Mathworks.
% This routine edits the two release-compatibility values in the project
% file directly and does not require Java.
%
%
% Copyright 2008-2026.
% Written by FSDA team
%
%
%
%<a href="matlab: docsearchFS('setToolboxStartEnd')">Link to the help page for this function</a>
%
%$LastChangedDate::                      $: Date of the last commit

% Examples:

%{
    %%  Call of setToolboxStartEnd with all the default options.
    FullPath=which('addFSDA2path');
    FSDAroot=fileparts(FullPath);
    fsep=filesep;
    fname='ToolboxPackagingConfiguration.prj';
    copyfile([FSDAroot fsep 'utilities_help' fsep 'private' fsep fname],pwd)
    disp('Show release start and release end before calling setToolboxStartEnd')
    fileID = fopen(fname, 'r+');
    % Insert the file into fstring
    fstring=fscanf(fileID,'%c');
    disp(regexp(fstring,'<param.release.start>.*</param.release.start>','match'));
    disp(regexp(fstring,'<param.release.end>.*</param.release.end>','match'));
    fclose(fileID);
    % Set oldest and newest version inside ToolboxPackagingConfiguration.prj
    % In the case the oldest version is 5 years before the currect version and
    % end version is the current version on which MATLAB is running.
    setToolboxStartEnd(fname)
    disp('Show release start and release end after calling setToolboxStartEnd')
    fileID = fopen(fname, 'r+');
    % Insert the file into fstring
    fstring=fscanf(fileID,'%c');
    disp(regexp(fstring,'<param.release.start>.*</param.release.start>','match'));
    disp(regexp(fstring,'<param.release.end>.*</param.release.end>','match'));
    fclose(fileID);
%}

%{
    %% Call of setToolboxStartEnd with name/pairs.
    FullPath=which('addFSDA2path');
    FSDAroot=fileparts(FullPath);
    fsep=filesep;
    fname='ToolboxPackagingConfiguration.prj';
    copyfile([FSDAroot fsep 'utilities_help' fsep 'private' fsep fname],pwd)
    % Set oldest and newest version inside ToolboxPackagingConfiguration.prj
    startVersion='R2012b';
    endVersion='R2020a';
    
    disp('Show release start and release end before calling setToolboxStartEnd')
    fileID = fopen(fname, 'r+');
    % Insert the file into fstring
    fstring=fscanf(fileID,'%c');
    disp(regexp(fstring,'<param.release.start>.*</param.release.start>','match'));
    disp(regexp(fstring,'<param.release.end>.*</param.release.end>','match'));
    fclose(fileID);
    % Set oldest and newest version inside ToolboxPackagingConfiguration.prj
    setToolboxStartEnd(fname, 'startVersion',startVersion,'endVersion',endVersion)
    disp('Show release start and release end after calling setToolboxStartEnd')
    fileID = fopen(fname, 'r+');
    % Insert the file into fstring
    fstring=fscanf(fileID,'%c');
    disp(regexp(fstring,'<param.release.start>.*</param.release.start>','match'));
    disp(regexp(fstring,'<param.release.end>.*</param.release.end>','match'));
    fclose(fileID);
%}

%% Beginning of code

% Validate and resolve the project file path.
validateattributes(toolboxFile,{'char','string'},{'scalartext'}, ...
    'matlab.addons.toolbox.toolboxStartEnd','ToolboxFile',1)
toolboxFile = char(toolboxFile);
if ~local_is_absolute_path(toolboxFile)
    toolboxFile = fullfile(pwd,toolboxFile);
end
if exist(toolboxFile, 'file') ~= 2
    error(message('FSDA:setToolboxStartEnd:ToolboxFileNotFound',toolboxFile));
end

startVersion='';
endVersion='';
if nargin>1
    options=struct('startVersion',startVersion,'endVersion',endVersion);

    [varargin{:}] = convertStringsToChars(varargin{:});
    UserOptions=varargin(1:2:length(varargin));
    if ~isempty(UserOptions)
        % Check if number of supplied options is valid
        if length(varargin) ~= 2*length(UserOptions)
            error('FSDA:setToolboxStartEnd:WrongInputOpt','Number of supplied options is invalid. Probably values for some parameters are missing.');
        end
        % Check if user options are valid options
        aux.chkoptions(options,UserOptions)

        % Write in structure 'options' the options chosen by the user
        for i=1:2:length(varargin)
            options.(varargin{i})=varargin{i+1};
        end

    end
    % set the options chosen by the user
    startVersion=options.startVersion;
    endVersion=options.endVersion;
end

if isempty(endVersion)
    endVersion=['R' version('-release')];
end

validateattributes(endVersion,{'char','string'},{'scalartext'}, ...
    'endVersion','Version')
cendVersion=char(endVersion);

if isempty(regexp(cendVersion,'^R[0-9]{4}[ab]$','once'))
    error('FSDA:setToolboxStartEnd:WrongInputOpt', ...
        ['endVersion must be in the format R[4digitsyear][a|b]...' ...
        ' For example ''R2020a''']);
end

if isempty(startVersion)
    oldestYear = str2double(cendVersion(2:5))-5;
    cstartVersion = [cendVersion(1) sprintf('%04d',oldestYear) ...
        cendVersion(6)];
else
    validateattributes(startVersion,{'char','string'},{'scalartext'}, ...
        'startVersion','Version')
    cstartVersion = char(startVersion);
end

if isempty(regexp(cstartVersion,'^R[0-9]{4}[ab]$','once'))
    error('FSDA:setToolboxStartEnd:WrongInputOpt',['startVersion must be in the format R[4digitsyear][a|b]...' ...
        ' For example ''R2020a''']);
end

[~,~,ext] = fileparts(toolboxFile);
if ~strcmpi(ext,'.prj')
    error(message('MATLAB:toolbox_packaging:packaging:InvalidFile',toolboxFile));
end

% Read the project as bytes. The tags and release strings are ASCII, so this
% preserves all other bytes, including any non-ASCII metadata and line endings.
fid = fopen(toolboxFile,'rb');
if fid == -1
    error('FSDA:setToolboxStartEnd:ReadFailed', ...
        'Unable to open the toolbox project file for reading: %s',toolboxFile);
end
fileCleanup = onCleanup(@() fclose(fid));
projectBytes = fread(fid,inf,'*uint8')';
clear fileCleanup

projectText = char(projectBytes);
projectText = local_replace_xml_value(projectText, ...
    'param.release.start',cstartVersion);
projectText = local_replace_xml_value(projectText, ...
    'param.release.end',cendVersion);
updatedBytes = uint8(projectText);

if ~isequal(projectBytes,updatedBytes)
    local_write_bytes_atomically(toolboxFile,updatedBytes);
end

end

% -------------------------------------------------------------------------
function tf = local_is_absolute_path(pathName)
%local_is_absolute_path determines whether a path is absolute.

if ispc
    tf = ~isempty(regexp(pathName, ...
        '^(?:[A-Za-z]:[\\/]|\\\\|/)','once'));
else
    tf = pathName(1) == filesep;
end
end

% -------------------------------------------------------------------------
function text = local_replace_xml_value(text,tag,value)
%local_replace_xml_value replaces the text of one uniquely named XML element.

escapedTag = regexptranslate('escape',tag);
pattern = ['(<',escapedTag,'>)[^<]*(</',escapedTag,'>)'];
[startIndex,endIndex,tokens] = regexp(text,pattern, ...
    'start','end','tokens');

if numel(startIndex) ~= 1
    error('FSDA:setToolboxStartEnd:InvalidToolboxProjectFile', ...
        ['Expected exactly one <%s> element in the toolbox project ' ...
        'file; found %d.'],tag,numel(startIndex));
end

element = [tokens{1}{1} value tokens{1}{2}];
text = [text(1:startIndex-1) element text(endIndex+1:end)];
end

% -------------------------------------------------------------------------
function local_write_bytes_atomically(fileName,bytes)
%local_write_bytes_atomically writes bytes to a temporary file before replacing.

folderName = fileparts(fileName);
temporaryFile = [tempname(folderName) '.tmp'];
fid = fopen(temporaryFile,'wb');
if fid == -1
    error('FSDA:setToolboxStartEnd:WriteFailed', ...
        'Unable to create a temporary file beside %s.',fileName);
end

numberWritten = fwrite(fid,bytes,'uint8');
closeStatus = fclose(fid);
if numberWritten ~= numel(bytes) || closeStatus ~= 0
    if exist(temporaryFile,'file') == 2
        delete(temporaryFile);
    end
    error('FSDA:setToolboxStartEnd:WriteFailed', ...
        'Unable to write the updated toolbox project file.');
end

[ok,messageText] = movefile(temporaryFile,fileName,'f');
if ~ok
    if exist(temporaryFile,'file') == 2
        delete(temporaryFile);
    end
    error('FSDA:setToolboxStartEnd:WriteFailed', ...
        'Unable to replace the toolbox project file: %s',messageText);
end
end

%FScategory:UTIHELP
