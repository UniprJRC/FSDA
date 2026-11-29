function publishModifToday(rootFolder,varargin)
%publishModifToday publishes HTML documentation for recently modified .m files
%
%<a href="matlab: docsearchFS('publishModifToday')">Link to the help page for this function</a>
%
%   publishModifToday scans rootFolder for .m files whose file-system
%   modification date falls within the last ndays calendar days (counting
%   today as day 1), optionally recurses into subfolders, optionally
%   restricts to filenames matching a regexp pattern, and calls publishFS
%   on each qualifying file.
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
%             >=1. Default 2 (today and yesterday, matching the original
%             two-day window). ndays=1 covers today only; ndays=7 covers
%             the last week.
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
%             verify that the date filter, name filter, and folder scope
%             select the intended files before committing to a full
%             republication run.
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
    % Publish all files modified today or yesterday in the current folder.
    % The default call with no arguments scans pwd with a two-day window.
    publishModifToday
%}
%
%{
    % Dry run: preview which files would be published without calling publishFS.
    % Use dryrun=true to verify the selection before committing to a full run.
    publishModifToday(pwd,'dryrun',true)
%}
%
%{
    % Extend the look-back window to the last 5 days.
    % Useful after a long weekend or a period without republication.
    % The cutoff moves back ndays-1 calendar days from today. 
    publishModifToday(pwd,'ndays',5)
%}
%
%{
    % Republish only files whose name starts with 'tclust', recursively.
    % Combines the name filter with subfolder recursion to target a family
    % of related functions spread across the FSDA tree.
    fsda_root = fileparts(which('tclust'));
    publishModifToday(fsda_root,'subfolder',true,'filter','^tclust','ndays',3)
%}

%% Beginning of code

% ── Default argument ─────────────────────────────────────────────────────
if nargin < 1 || isempty(rootFolder)
    rootFolder = pwd;
end

% ── Options ──────────────────────────────────────────────────────────────
options = struct('ndays', 1, 'subfolder', false, 'dryrun', false, 'filter', '');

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

% ── Validate ndays ───────────────────────────────────────────────────────
if ~isscalar(ndays) || ~isfinite(ndays) || ndays < 1 || ndays ~= floor(ndays)
    error('FSDA:publishModifToday:WrongNdays', ...
        'ndays must be a positive integer scalar.');
end

% ── Collect .m files ─────────────────────────────────────────────────────
if doSubfold
    files = dir(fullfile(rootFolder, '**', '*.m'));
else
    files = dir(fullfile(rootFolder, '*.m'));
end

% ── Date cutoff ──────────────────────────────────────────────────────────
today0  = dateshift(datetime('today'), 'start', 'day');
cutoff  = today0 - days(ndays - 1);

% ── Header ───────────────────────────────────────────────────────────────
dryTag = '';
if dryrun, dryTag = '  [DRY RUN]'; end
fprintf('Scanning: %s\n', rootFolder);
fprintf('  ndays=%d  subfolder=%d  filter=''%s''%s\n', ...
    ndays, doSubfold, filterPat, dryTag);
fprintf('  Cutoff: %s\n\n', char(cutoff, 'yyyy-MM-dd'));

% ── Main loop ────────────────────────────────────────────────────────────
nPublished  = 0;
nSkipDate   = 0;
nSkipFilter = 0;

for k = 1:numel(files)
    fname = files(k).name;

    % Date filter
    fileDay = dateshift(datetime(files(k).datenum, 'ConvertFrom', 'datenum'), ...
        'start', 'day');
    if fileDay < cutoff
        nSkipDate = nSkipDate + 1;
        continue
    end

    % Name filter
    if ~isempty(filterPat) && isempty(regexp(fname, filterPat, 'once'))
        nSkipFilter = nSkipFilter + 1;
        continue
    end

    % Publish (or preview)
    if doSubfold
        filePath = fullfile(files(k).folder, fname);
    else
        filePath = fullfile(rootFolder, fname);
    end

    if dryrun
        fprintf('  Would publish: %s\n', filePath);
    else
        fprintf('  Publishing:    %s\n', filePath);
        publishFS(filePath);
    end
    nPublished = nPublished + 1;
end

% ── Summary ──────────────────────────────────────────────────────────────
verb = 'published';
if dryrun, verb = 'would publish'; end
fprintf('\n--- %d file(s) %s | %d scanned | %d skipped by date | %d skipped by filter ---\n', ...
    nPublished, verb, numel(files), nSkipDate, nSkipFilter);

end
%FScategory:UTIHELP
