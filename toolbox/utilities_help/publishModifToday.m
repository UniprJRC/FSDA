function publishModifToday(rootFolder,varargin)
%publishModifToday publishes HTML documentation for recently modified .m files
%
%<a href="matlab: docsearchFS('publishModifToday')">Link to the help page for this function</a>
%
%   publishModifToday scans rootFolder for .m files whose file-system
%   modification date falls within the last ndays calendar days (counting
%   today as day 1), optionally recurses into subfolders, optionally
%   restricts to filenames matching a regexp pattern, filters by file
%   owner so that each developer only republishes their own work, and
%   calls publishFS on each qualifying file.
%
%   This is a convenience wrapper for the common workflow of editing one or
%   more FSDA functions during a session and then regenerating their HTML
%   help pages in a single call. Output is always at verbosity level 2: a
%   header line reports the scan parameters, each published file is named,
%   and a summary line closes the output.
%
%  Required input arguments:
%
%  rootFolder: Folder to scan. String or char. Full path of the folder
%              that contains (or is the root of) the .m files to consider.
%              If omitted or empty (default) the current working directory
%              (pwd) is used.
%
%  Optional input arguments:
%
%     ndays : Number of past calendar days to look back. Scalar integer
%             >=1. Default 1 (today only). ndays=2 also includes
%             yesterday; ndays=7 covers the last week.
%               Example - 'ndays',3
%               Data Types - double
%  subfolder: Recurse into subfolders of rootFolder. Logical. Default
%             false (only the top-level folder is scanned). When true,
%             dir is called with the '**' wildcard (requires MATLAB R2016b
%             or later), which walks the entire subtree.
%               Example - 'subfolder',true
%               Data Types - logical
%    dryrun : Preview mode. Logical. Default false. When true, qualifying
%             files are listed but publishFS is not called. Use this to
%             verify that the date filter, name filter, owner filter, and
%             folder scope select the intended files before committing to
%             a full republication run.
%               Example - 'dryrun',true
%               Data Types - logical
%    filter : Regexp pattern applied to file names (not full paths).
%             String or char. Default '' (empty, all .m files pass).
%             Only files whose name matches the pattern (via regexp with
%             the 'once' option) are published. The pattern is
%             case-sensitive and anchored nowhere by default, so 'tclust'
%             matches any filename containing the substring 'tclust';
%             use '^tclust' to match only files whose name starts with it.
%               Example - 'filter','^tclust'
%               Data Types - char|string
%     owner : File-owner filter. String or char. Default '' (auto-detect
%             the current OS user and accept only files owned by that
%             user). Set to '*' to disable the ownership check and accept
%             files regardless of owner (useful for a maintainer who needs
%             to republish files touched by several developers). Set to an
%             explicit user name (e.g. 'alice') to filter by that name
%             instead of the auto-detected current user. Owner names are
%             compared case-sensitively. File ownership is obtained via a
%             system() call appropriate for the platform (stat on
%             Linux/macOS, Get-Acl via PowerShell on Windows); no Java or
%             JVM is required.
%               Example - 'owner','*'
%               Data Types - char|string
%
%  Output:
%
%   publishModifToday produces no output arguments. For each qualifying
%   file it prints the action to the command window and (unless dryrun is
%   true) calls publishFS, which writes the HTML file to the location
%   configured in publishFS. A summary line is printed at the end showing
%   the number of files published (or would-publish), the total scanned,
%   and the counts skipped by each filter.
%
% More About:
%
% DATE FILTER
%
% The cutoff is computed once at the start of the call as:
%
%   cutoff = dateshift(datetime('today'),'start','day') - days(ndays-1)
%
% A file qualifies if its truncated modification day is >= cutoff, i.e.
% if it was last written on today, yesterday, ..., or (ndays-1) days ago.
% datetime('today') uses the system clock and locale, so "today" refers
% to the caller's local calendar day.
%
% NAME FILTER
%
% When filter is non-empty, regexp(filename,filter,'once') is called on
% each .m file name (not the full path). Files for which regexp returns
% empty are skipped. The pattern is a standard MATLAB regular expression.
%
% OWNER FILTER
%
% The current user is detected once at startup via environment variables:
%
%   whoami = getenv('USER');              % Linux / macOS
%   if isempty(whoami)
%       whoami = getenv('USERNAME');      % Windows fallback
%   end
%
% The owner of each candidate file is obtained with a lightweight
% system() call chosen by platform:
%
%   Linux:   [~,out] = system(['stat --format=%U "' filePath '"']);
%   macOS:   [~,out] = system(['stat -f "%Su" "' filePath '"']);
%   Windows: [~,out] = system(['powershell -NoProfile -Command ' ...
%                '"(Get-Acl \"' filePath '\").Owner"']);
%
% On Linux the function first tries the GNU stat --format=%U form; if
% that returns an error code (e.g. on macOS, which ships BSD stat), it
% falls back automatically to the -f "%Su" form. No Java or JVM is
% required: the owner query works in any MATLAB environment, including
% compiled deployments without the JVM.
%
% On Windows, Get-Acl returns 'DOMAIN\username'; the domain prefix is
% stripped before comparison so the result matches the bare USERNAME.
%
% ERROR HANDLING
%
% If publishFS throws an error on a particular file, the error propagates
% and the loop stops. Fix the offending file's documentation and re-run,
% or use dryrun=true first to confirm which files will be attempted.
%
% References:
%
%   For the HTML generation performed on each qualifying file see the
%   documentation of publishFS.
%
% See also: publishFS
%
% Copyright 2008-2026.
% Written by FSDA team
%
%<a href="matlab: docsearchFS('publishModifToday')">Link to the help page for this function</a>
%
%$LastChangedDate::                      $: Date of the last commit
%
% Examples:
%
%{
    % Dry run on the current folder: list files the current user modified today.
    % No publishFS call is made; this is safe to run as a preview.
    publishModifToday(pwd,'dryrun',true)
%}
%
%{
    % Look back 5 days and restrict to files owned by the current user.
    % Useful after a holiday; the owner filter (default) keeps other
    % developers' files out of scope even if they fall within the window.
    publishModifToday(pwd,'ndays',5,'dryrun',true)
%}
%
%{
    % Maintainer mode: republish all tclust* files modified in the last 3
    % days regardless of owner. Use owner='*' to bypass the ownership check.
    % The filter '^tclust' selects files whose name begins with that prefix. 
    publishModifToday(pwd,'ndays',3,'filter','^tclust','owner','*','dryrun',true)
%}
%
%{
    % Recursive scan of the whole FSDA tree, dry run, current user only.
    % Replace the path with the actual FSDA root on your machine.
    fsda_root = fileparts(which('tclust'));
    publishModifToday(fsda_root,'subfolder',true,'dryrun',true)
%}

%% Beginning of code

% ── Default argument ──────────────────────────────────────────────────────
if nargin < 1 || isempty(rootFolder)
    rootFolder = pwd;
end

% ── Options ───────────────────────────────────────────────────────────────
options = struct('ndays',1,'subfolder',false,'dryrun',false,'filter','','owner','');

[varargin{:}] = convertStringsToChars(varargin{:});
UserOptions = varargin(1:2:end);
if ~isempty(UserOptions)
    if numel(varargin) ~= 2*numel(UserOptions)
        error('FSDA:publishModifToday:WrongInputOpt', ...
            'Number of supplied options is invalid. Probably values for some parameters are missing.');
    end
    inpchk = isfield(options, UserOptions);
    WrongOptions = UserOptions(~inpchk);
    if ~isempty(WrongOptions)
        error('FSDA:publishModifToday:NonExistInputOpt', ...
            'Non-existent option(s): %s', strjoin(WrongOptions, ', '));
    end
    for i = 1:2:numel(varargin)
        options.(varargin{i}) = varargin{i+1};
    end
end

ndays     = options.ndays;
doSubfold = logical(options.subfolder);
dryrun    = logical(options.dryrun);
filterPat = options.filter;
ownerOpt  = options.owner;

% ── Validate ndays ────────────────────────────────────────────────────────
if ~isscalar(ndays) || ~isfinite(ndays) || ndays < 1 || ndays ~= floor(ndays)
    error('FSDA:publishModifToday:WrongNdays', ...
        'ndays must be a positive integer scalar.');
end

% ── Resolve current user and decide whether to filter by owner ────────────
skipOwnerCheck = strcmp(ownerOpt,'*');

if ~skipOwnerCheck
    if isempty(ownerOpt)
        % Auto-detect the OS login name (Linux/macOS: USER, Windows: USERNAME)
        whoami = getenv('USER');
        if isempty(whoami)
            whoami = getenv('USERNAME');
        end
        if isempty(whoami)
            warning('FSDA:publishModifToday:NoUser', ...
                'Cannot determine current user from environment; owner check disabled.');
            skipOwnerCheck = true;
            whoami = '';
        end
    else
        whoami = ownerOpt;
    end
end

% Detect platform once (used in the per-file owner query inside the loop)
if ~skipOwnerCheck
    platformIsPC  = ispc();
    platformIsMac = ismac();   % true only on macOS (isunix is true on both)
end

% ── Collect .m files ──────────────────────────────────────────────────────
if doSubfold
    files = dir(fullfile(rootFolder,'**','*.m'));
else
    files = dir(fullfile(rootFolder,'*.m'));
end

% ── Date cutoff ───────────────────────────────────────────────────────────
today0 = dateshift(datetime('today'),'start','day');
cutoff = today0 - days(ndays - 1);

% ── Header ────────────────────────────────────────────────────────────────
dryTag = '';
if dryrun, dryTag = '  [DRY RUN]'; end
ownerLabel = 'any (check disabled)';
if ~skipOwnerCheck, ownerLabel = whoami; end
fprintf('Scanning: %s\n', rootFolder);
fprintf('  ndays=%d  subfolder=%d  filter=''%s''  owner=''%s''%s\n', ...
    ndays, doSubfold, filterPat, ownerLabel, dryTag);
fprintf('  Cutoff: %s\n\n', char(cutoff,'yyyy-MM-dd'));

% ── Main loop ─────────────────────────────────────────────────────────────
nPublished  = 0;
nSkipDate   = 0;
nSkipFilter = 0;
nSkipOwner  = 0;

for k = 1:numel(files)
    fname = files(k).name;

    % 1) Date filter
    fileDay = dateshift(datetime(files(k).datenum,'ConvertFrom','datenum'), ...
        'start','day');
    if fileDay < cutoff
        nSkipDate = nSkipDate + 1;
        continue
    end

    % 2) Name filter
    if ~isempty(filterPat) && isempty(regexp(fname, filterPat, 'once'))
        nSkipFilter = nSkipFilter + 1;
        continue
    end

    % 3) Owner filter
    if doSubfold
        filePath = fullfile(files(k).folder, fname);
    else
        filePath = fullfile(rootFolder, fname);
    end

    if ~skipOwnerCheck
        try
            if platformIsPC
                % Windows: PowerShell Get-Acl returns 'DOMAIN\username'
                [rc, out] = system(['powershell -NoProfile -Command ' ...
                    '"(Get-Acl \"' filePath '\").Owner"']);
                fileOwner = strtrim(out);
                % Strip domain prefix if present (e.g. 'CORP\alice' -> 'alice')
                slashPos = strfind(fileOwner,'\');
                if ~isempty(slashPos)
                    fileOwner = fileOwner(slashPos(end)+1:end);
                end
            elseif platformIsMac
                % macOS ships BSD stat; use -f "%Su" for the owner name
                [rc, out] = system(['stat -f "%Su" "' filePath '"']);
                fileOwner = strtrim(out);
            else
                % Linux: try GNU stat --format=%U; fall back to BSD stat on
                % systems that ship an alternative (e.g. some BSDs with MATLAB)
                [rc, out] = system(['stat --format=%U "' filePath '" 2>/dev/null']);
                if rc ~= 0
                    [rc, out] = system(['stat -f "%Su" "' filePath '"']);
                end
                fileOwner = strtrim(out);
            end
            if rc ~= 0 || isempty(fileOwner)
                error('stat returned exit code %d', rc);
            end
        catch ME
            warning('FSDA:publishModifToday:OwnerQueryFailed', ...
                'Cannot determine owner of %s (%s); skipping.', fname, ME.message);
            nSkipOwner = nSkipOwner + 1;
            continue
        end
        if ~strcmp(fileOwner, whoami)
            nSkipOwner = nSkipOwner + 1;
            continue
        end
    end

    % 4) Publish (or preview)
    if dryrun
        fprintf('  Would publish: %s\n', filePath);
    else
        fprintf('  Publishing:    %s\n', filePath);
        publishFS(filePath);
    end
    nPublished = nPublished + 1;
end

% ── Summary ───────────────────────────────────────────────────────────────
verb = 'published';
if dryrun, verb = 'would publish'; end
fprintf(['\n--- %d file(s) %s | %d scanned | ' ...
    '%d skipped (date) | %d skipped (filter) | %d skipped (owner) ---\n'], ...
    nPublished, verb, numel(files), nSkipDate, nSkipFilter, nSkipOwner);

end
%FScategory:UTIHELP
