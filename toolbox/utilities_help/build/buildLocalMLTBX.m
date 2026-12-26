function mltbxFile = buildLocalMLTBX(opts)
%buildLocalMLTBX builds FSDA.mltbx locally exactly as the GitHub release does
%
% The GitHub workflow .github/workflows/upload-artifact.yml, started by
% buildtool releaseToGithub, checks out the tagged commit into an empty
% folder, starts MATLAB with the default path, sets GITHUB_RELEASE_TAG
% and runs "buildtool toolbox". This function repeats the same steps on
% this computer:
%
%   1. clone the committed state of Ref into a temporary folder, so that
%      untracked, ignored and uncommitted files of the working copy (for
%      example helpfiles/FSDAweb or tests-* folders) are NOT packaged;
%   2. restore the default MATLAB path for the duration of the build;
%   3. set GITHUB_RELEASE_TAG to Version;
%   4. run the "toolbox" task (and its "doc" dependency) of the cloned
%      buildfile.m;
%   5. copy the resulting FSDA.mltbx to OutputFolder.
%
% The packaged FSDA files are identical to those of the GitHub build,
% except the files that builddocsearchdb writes in every build (doc search
% database and custom_toolbox.json, which records the build folder).
% If this MATLAB release differs from MATLAB_RELEASE in
% upload-artifact.yml, the package format can differ too: from R2025a
% packageToolbox stores the apps as extracted code and adds README.md and
% resources/*.json. compareMLTBX takes these format differences into
% account when it compares the local package with a GitHub one.
% The folders and files left out of the package are those listed in
% createMLTBX.m (local function excludedFromPackage) of the commit being
% built, as in the GitHub build.
%
% Optional input arguments (name-value pairs):
%
%   Ref          : commit, branch or tag to build. Default "HEAD", which is
%                  the commit that buildtool releaseToGithub would tag.
%   Version      : toolbox version written in the package. Default
%                  "10.0.0", as in createMLTBX when no tag is given.
%   OutputFolder : folder for the result. Default <repo>/toolbox/bin, which
%                  is ignored by git and excluded from the package.
%   RepoRoot     : root of the FSDA git repository. Default: derived from
%                  the location of this file.
%   KeepClone    : keep the temporary clone for inspection. Default false.
%
% Output:
%
%   mltbxFile    : full path of the local FSDA-<Version>-local-<sha>.mltbx
%
% Example:
%   f = buildLocalMLTBX(Version="8.7.18");
%   r = compareMLTBX(f, "FSDA_8.7.18_from_GitHub.mltbx");
%
% See also: compareMLTBX, createMLTBX

arguments
    opts.Ref (1,1) string = "HEAD"
    opts.Version (1,1) string = "10.0.0"
    opts.OutputFolder (1,1) string = ""
    opts.RepoRoot (1,1) string = ""
    opts.KeepClone (1,1) logical = false
end

%% Locate the repository and the commit to build
if opts.RepoRoot == ""
    % this file is in <repo>/toolbox/utilities_help/build
    thisPath = fileparts(mfilename('fullpath'));
    repoRoot = fileparts(fileparts(fileparts(thisPath)));
else
    repoRoot = char(opts.RepoRoot);
end
if ~isfolder(fullfile(repoRoot, '.git'))
    error('FSDA:buildLocalMLTBX:NoRepo', 'Not a git repository: %s', repoRoot);
end
if opts.OutputFolder == ""
    outputFolder = fullfile(repoRoot, 'toolbox', 'bin');
else
    outputFolder = char(opts.OutputFolder);
end

sha = runGit(repoRoot, "rev-parse --verify " + quoted(opts.Ref + "^{commit}"));
fprintf('Building FSDA.mltbx %s from commit %s (%s)\n', opts.Version, sha, opts.Ref);

% Report what will NOT be packaged, so that differences from the working
% copy are visible.
dirty = runGit(repoRoot, "status --porcelain --untracked-files=normal");
if strlength(dirty) > 0
    warning('FSDA:buildLocalMLTBX:DirtyWorkingCopy', ...
        ['The working copy has uncommitted or untracked files. They are ' ...
        'NOT packaged, as in the GitHub build:\n%s'], dirty);
end

% Compare the MATLAB release with the one used by the GitHub workflow
ciRelease = ciMatlabRelease(repoRoot);
thisRelease = "R" + version('-release');
if ciRelease ~= "" && ciRelease ~= thisRelease
    fprintf(['Note: GitHub builds the release with MATLAB %s, this is %s. ' ...
        'The FSDA files are the same; the package format may differ ' ...
        '(compareMLTBX allows for this).\n'], ciRelease, thisRelease);
end

%% Clean clone of the committed state (like actions/checkout)
cloneRoot = tempname;
% --shared avoids copying the object database; core.autocrlf=false
% reproduces the line endings of the Linux runner (only .gitattributes
% decides them).
runGit(repoRoot, "clone --quiet --shared --no-checkout --config core.autocrlf=false " ...
    + quoted(repoRoot) + " " + quoted(cloneRoot));

%% Same environment as the GitHub runner
oldPath = path;
oldFolder = pwd;
oldTag = getenv('GITHUB_RELEASE_TAG');
% One cleanup object, so the folder and path are restored BEFORE the
% clone is deleted (a folder in use cannot be deleted on Windows).
cleanup = onCleanup(@() restoreEnvironment(oldPath, oldFolder, oldTag, ...
    cloneRoot, ~opts.KeepClone));
runGit(cloneRoot, "checkout --quiet --detach " + sha);
restoredefaultpath
setenv('GITHUB_RELEASE_TAG', char(opts.Version));

%% Run the toolbox task of the cloned buildfile, as "buildtool toolbox"
cd(cloneRoot)
plan = buildfile;
result = run(plan, "toolbox");
if result.Failed
    error('FSDA:buildLocalMLTBX:BuildFailed', 'The toolbox task failed.');
end

builtFile = fullfile(cloneRoot, 'toolbox', 'bin', 'FSDA.mltbx');
if ~isfile(builtFile)
    error('FSDA:buildLocalMLTBX:NoOutput', 'The build did not create %s', builtFile);
end
if ~isfolder(outputFolder)
    mkdir(outputFolder);
end
shortSha = extractBefore(sha, 8);
mltbxFile = fullfile(outputFolder, ...
    "FSDA-" + opts.Version + "-local-" + shortSha + ".mltbx");
copyfile(builtFile, mltbxFile, 'f');
fprintf('Local release package: %s\n', mltbxFile);
if opts.KeepClone
    fprintf('Clone kept in: %s\n', cloneRoot);
end
end

function out = runGit(folder, args)
% Run git in folder and return its trimmed output; error on failure.
[status, out] = system("git -C " + quoted(folder) + " " + args);
out = strtrim(string(out));
if status ~= 0
    error('FSDA:buildLocalMLTBX:GitFailed', 'git %s failed:\n%s', args, out);
end
end

function s = quoted(p)
s = """" + string(p) + """";
end

function rel = ciMatlabRelease(repoRoot)
% MATLAB_RELEASE used by the GitHub release workflow
rel = "";
yml = fullfile(repoRoot, '.github', 'workflows', 'upload-artifact.yml');
if isfile(yml)
    tok = regexp(fileread(yml), 'MATLAB_RELEASE:\s*(R\d{4}[ab])', 'tokens', 'once');
    if ~isempty(tok)
        rel = string(tok{1});
    end
end
end

function restoreEnvironment(oldPath, oldFolder, oldTag, cloneRoot, removeClone)
path(oldPath);
cd(oldFolder);
setenv('GITHUB_RELEASE_TAG', oldTag);
if removeClone && isfolder(cloneRoot)
    try
        rmdir(cloneRoot, 's');
    catch ME
        warning('FSDA:buildLocalMLTBX:Cleanup', ...
            'Could not remove %s: %s', cloneRoot, ME.message);
    end
end
end
