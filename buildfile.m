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

function releaseToGithubTask(~, opts)
% This task tags a new release and builds the toolbox MLTBX file -on GitHub-
% This task uses createMLTBX.m and GiHub Actions 
% e.g. buildtool releaseToGithub(Version="1.1.22",Comment="do not use just a test")
arguments
    ~
    opts.Version(1,1) string = ""
    opts.Comment(1,1) string = ""
end

if opts.Version == "" || opts.Comment == ""
    error('FSDA:ReleaseToGithub:IncorrectInputs',['You must specify ' ...
        '2 strings, Version and Comment, as input to the releaseToGithub built task'])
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

function cleanup = iCdWithRevert(folder)
% Change to folder (probably build folder) and revert afterwards to pwd
cdir = pwd;
cleanup = onCleanup(@() cd(cdir));
cd(folder)
end
