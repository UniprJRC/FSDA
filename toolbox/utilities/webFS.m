function webFS(varargin)
% We check whether the user has chosen as
% Documentation Location "web" or "locally", depending on that we show the
% FSDA documentation on rosa.unipr.it/FSDA or locally.
% The toolbox installed from FSDA.mltbx does not contain the HTML help
% files (folder helpfiles/FSDA): in that case the online page is shown.

%% Beginning of code

[~,nameFile,ext]=fileparts(varargin{:});
onlinePage=['https://rosa.unipr.it/FSDA/' nameFile ext];
FSDAroot=fileparts(which('docsearchFS.m'));
if ~isfolder(fullfile(FSDAroot,'helpfiles','FSDA'))
    web(onlinePage);
    return
end

s=settings;

if verLessThanFS([9 10]) % < R2021a
    web(varargin{:});
elseif verLessThanFS([9 14]) % From R2021a to R2022b
    try
        PersonalvalueDOC=s.matlab.help.DocCenterLocation21a.PersonalValue;
    catch
        PersonalvalueDOC='WEB';
    end

else % From 2023a
    try
        PersonalvalueDOC=s.matlab.help.DocLocation.PersonalValue;
    catch
        PersonalvalueDOC='WEB';
    end
end

if strcmp(PersonalvalueDOC,'WEB')
    disp('In order to be able to see the FSDA documentation locally,')
    disp('it is necessary in ''Home|Preferences (Settings)'' to set ''Documentation Location''')
    disp('to ''Installed Locally''')
    varargin{:}=onlinePage;
else
    % Make sure that the file exists in the destination path
    % If the destination file does not exist, call routine installHelpFiles
    if exist(varargin{:},'file') ==0
        status=installHelpFiles;
        if status==0
            % If routine installHelpFiles failed than redirect to rosa
            % website for the documentation
            varargin{:}=onlinePage;
        end
    end
end

web(varargin{:});
end


