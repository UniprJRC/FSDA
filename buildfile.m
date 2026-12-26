function plan = buildfile

plan = buildplan(localfunctions);

% Build doc before packaging toolbox as it is needed in the toolbox
% removed for testing !!!!!
plan("toolbox").Dependencies = "doc";

% Make the "toolbox" task the default task in the plan
plan.DefaultTasks = "toolbox";
end

function checkTask(~)
issues = codeIssues;
errors = issues.Issues(issues.Issues.Severity == "error", ...
    ["Location" "Severity" "Description"]);
assert(isempty(errors),formattedDisplayText(errors))
end

function testTask(~, cat2test, options)
arguments
    ~
    cat2test char = getenv('CATEGORY_TO_TEST')
    options.Performance (1,1) logical = false
end
cd toolbox
runAllMyTestsFS(cat2test, Performance=options.Performance)
end

function docTask(context)
% This task builds the doc search DB for the current version of MATLAB - the
% expected output will be in the folder ./helpfiles/pointersHTML
cleanup = iCdWithRevert(fullfile(context.Plan.RootFolder, "toolbox", "utilities_help", "build")); %#ok<NASGU>
buildDocSearchForToolbox
end

function toolboxTask(context)
% This task packages the toolbox MLTBX file - the expected output will be
% in the ./bin/ folder (defined in the createMLTBX file)
cleanup = iCdWithRevert(fullfile(context.Plan.RootFolder, "toolbox", "utilities_help", "build")); %#ok<NASGU>
createMLTBX
end

function releaseToGithubTask(context, opts)
% This task tags a new release and pushes the tag to GitHub. The push
% starts .github/workflows/upload-artifact.yml, which checks out the tagged
% commit, builds FSDA.mltbx with "buildtool toolbox" (createMLTBX.m) and
% attaches it to the release. The folders and files left out of the
% package are listed in createMLTBX.m (local function excludedFromPackage).
% Before it creates the tag, this task
%  - stops if tracked files have uncommitted changes, because GitHub
%    builds only the committed state;
%  - if TestLocally is true (default), builds the package of HEAD on this
%    computer as GitHub does (buildLocalMLTBX) and stops if the build fails
%    or if the package contains a folder or a file that createMLTBX
%    excludes. This test package is written to a temporary folder and
%    deleted: only localRelease leaves a package in toolbox/bin.
% e.g. buildtool releaseToGithub(Version="1.1.22",Comment="do not use just a test")
%      buildtool releaseToGithub(Version="1.1.22",Comment="test",TestLocally=false)
arguments
    context
    opts.Version(1,1) string = ""
    opts.Comment(1,1) string = ""
    opts.TestLocally(1,1) logical = true
end

if opts.Version == "" || opts.Comment == ""
    error('FSDA:ReleaseToGithub:IncorrectInputs',['You must specify ' ...
        '2 strings, Version and Comment, as input to the releaseToGithub built task'])
end

% GitHub builds the committed state only: stop if tracked files changed
repoRoot = context.Plan.RootFolder;
[OK, dirty] = system("git -C """ + repoRoot + """ status --porcelain --untracked-files=no");
if OK ~= 0
    error("FSDA:ReleaseToGithub:GitStatusFailed", "git status failed:\n%s", dirty);
end
if strtrim(dirty) ~= ""
    error("FSDA:ReleaseToGithub:UncommittedChanges", ['Commit or discard ' ...
        'these changes first, GitHub builds only the committed state:\n%s'], strtrim(dirty));
end

% Build and check the package of HEAD on this computer before tagging
if opts.TestLocally
    buildFolder = fullfile(repoRoot, "toolbox", "utilities_help", "build");
    addpath(buildFolder)
    cleanup = onCleanup(@() rmpath(buildFolder));
    % This package is only a check: build it in a temporary folder, which
    % is deleted at the end of the task, so that nothing is left in
    % toolbox/bin (use buildtool localRelease to keep a local package)
    testFolder = tempname;
    mkdir(testFolder)
    cleanupTest = onCleanup(@() rmdir(testFolder, 's'));
    mltbxFile = buildLocalMLTBX(Ref="HEAD", Version=opts.Version, ...
        RepoRoot=repoRoot, OutputFolder=testFolder);
    iCheckExclusions(mltbxFile)
end

[OK, msg] = system(['git tag -a ' char(opts.Version)  ' -m "'  char(opts.Comment) '"']);
disp(msg);
if OK ~= 0
    error("FSDA:ReleaseToGithub:GitTagFailed", "git tag failed");
end
[OK, msg] = system("git push origin " + opts.Version);
disp(msg)
if OK ~= 0
    error("FSDA:ReleaseToGithub:GitPushFailed", "git push failed");
end
end

function localReleaseTask(context, opts)
% This task builds FSDA.mltbx on this computer exactly as releaseToGithub
% does on GitHub (same commit, clean checkout, default MATLAB path), but
% without creating or pushing a tag, so that a release can be tested first.
% The package is written to toolbox/bin/FSDA-<Version>-local-<commit>.mltbx
% Use the MATLAB release of .github/workflows/upload-artifact.yml (R2026b)
% to obtain the same package as GitHub. compareMLTBX can also compare it
% with releases built by older MATLAB versions (for example R2024a).
% e.g. buildtool localRelease(Version="8.7.18")
%      buildtool localRelease(Version="8.7.17",Ref="8.7.17",CompareWith="FSDA.mltbx")
arguments
    context
    opts.Version(1,1) string = "10.0.0"
    opts.Ref(1,1) string = "HEAD"
    opts.CompareWith(1,1) string = ""
end
buildFolder = fullfile(context.Plan.RootFolder, "toolbox", "utilities_help", "build");
addpath(buildFolder)
cleanup = onCleanup(@() rmpath(buildFolder));
mltbxFile = buildLocalMLTBX(Ref=opts.Ref, Version=opts.Version, ...
    RepoRoot=context.Plan.RootFolder);
if opts.CompareWith ~= ""
    report = compareMLTBX(mltbxFile, opts.CompareWith);
    if ~report.identical
        error("FSDA:localRelease:Differs", ...
            "The local package differs from %s", opts.CompareWith);
    end
end
end

function iCheckExclusions(mltbxFile)
% Stop if mltbxFile contains a folder or a file that createMLTBX excludes
[folders, files] = createMLTBX(ListExclusionsOnly=true);
% Names in the package manifest are relative to the toolbox folder, with
% "/" as separator and a leading "/"
folders = "/" + replace(folders, filesep, "/") + "/";
files = "/" + replace(files, filesep, "/");
% From R2025a packageToolbox writes its own README.md (from the toolbox
% description), whether or not the toolbox folder has one
files = setdiff(files, "/README.md");
tmp = tempname;
mkdir(tmp);
cleanup = onCleanup(@() rmdir(tmp, 's'));
unzip(mltbxFile, tmp);
txt = fileread(fullfile(tmp, 'metadata', 'filesystemManifest.xml'));
tok = regexp(txt, '<fileEntry [^>]*name="([^"]*)"[^>]*type="File"', 'tokens');
names = string([tok{:}]).';
if isempty(names)
    error("FSDA:ReleaseToGithub:NoManifest", ...
        "Could not read the list of files packaged in %s", mltbxFile);
end
bad = names(startsWith(names, folders) | matches(names, files));
if ~isempty(bad)
    error("FSDA:ReleaseToGithub:ExcludedFilesPackaged", ...
        "%s contains %d excluded files, for example:\n%s", mltbxFile, ...
        numel(bad), strjoin(bad(1:min(10, end)), newline));
end
fprintf('%d files packaged, none of them excluded by createMLTBX.\n', numel(names));
end

function cleanup = iCdWithRevert(folder)
% Change to folder (probably build folder) and revert afterwards to pwd
cdir = pwd;
cleanup = onCleanup(@() cd(cdir));
cd(folder)
end
