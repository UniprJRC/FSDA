function runAllMyTestsFS_profile(cat2test, options)
% Profile the FSDA example runner in a fresh MATLAB process on Linux.
% From the repository root:
%   addpath('toolbox')
%   runAllMyTestsFS_profile('FMvol',ParseAll=false,Coverage=true)
% ParseAll=true replicates the original scope of publishFSallFiles.
% Coverage=false turns off only the coverage plugin for comparison.
% Reports use the original CircleCI paths. See README.md for details.
arguments
    cat2test char = getenv('CATEGORY_TO_TEST')
    options.Performance (1,1) logical = false
    options.ParseAll (1,1) logical = false
    options.Coverage (1,1) logical = true
end
if isempty(cat2test)
    cat2test = 'all';
end
valid = {'all','graphics','multivariate','multivariate-clustering', ...
    'Probability-Distribution','tclustMULT','tclustMULTgpcm', ...
    'regression-clustering','mixsim','regression','regressionTS', ...
    'regressionLTSts','regressionEXT','utilities','FMvol'};
if ~ismember(string(cat2test),string(valid))
    error('FSDA:runTests:WrgCLS','Unknown test category: %s',cat2test)
end
startDir = pwd;
restoreDir = onCleanup(@() cd(startDir)); %#ok<NASGU>
root = fileparts(mfilename('fullpath'));
cd(root)
testDir = fullfile(root,['tests-' cat2test]);
ensureFolder(testDir)
label = sprintf('parseAll%d-coverage%d-perf%d',options.ParseAll, ...
    options.Coverage && ~options.Performance,options.Performance);
traceDir = fullfile(testDir,'memory');
ensureFolder(traceDir)
logFile = fullfile(traceDir,['memory-' cat2test '-' label '.csv']);
trace = FSDAMemoryPlugin(logFile);
fprintf('FSDA category=%s mode=%s\n',cat2test,label)
trace.mark('entry');
startFSDA()
cd(root)
% Verify the plugin from the actual execution directory before parsing.
% In root, the current folder can mask a missing search-path entry.
enterTestFolder(root,testDir)
trace.mark('plugin_path_ok');
cd(root)
trace.mark('path_ready');
included = {'graphics','regression','multivariate','clustering', ...
    'combinatorial','examples','utilities','utilities_stat','utilities_help'};
folders = findDir(root,'InclDir',included,'ExclDir',{'privateFS','datasets'});
trace.mark('folders_ready');
catalog = buildCatalog(folders);
trace.mark('catalog_ready');
mask = categoryMask(catalog,cat2test);
files = catalog(mask,:);
if isempty(files)
    error('FSDA:profile:EmptyCategory','No files matched %s.',cat2test)
end
fprintf('Selected %d of %d source files.\n',size(files,1),size(catalog,1))
filePaths = fullfile(files(:,9),files(:,1));
% Keep parsing output and the last example text out of the runner workspace.
generated = generateScripts(catalog,mask,options.ParseAll,testDir,trace);
clear catalog files mask folders
% Re-establish the path after FSDA's documentation helpers have run.
enterTestFolder(root,testDir)
trace.mark('generator_returned');
lastwarn('')
suite = testsuite(sort(generated));
msg = lastwarn;
if ~isempty(msg)
    error('FSDA:profile:SuiteWarning','Warning during discovery: %s',msg)
end
if isempty(suite)
    error('FSDA:profile:EmptySuite','No tests discovered for %s.',cat2test)
end
fprintf('Generated %d scripts, discovered %d test elements.\n', ...
    numel(generated),numel(suite))
trace.mark('suite_ready');
if options.Performance
    import matlab.perftest.TimeExperiment
    experiment = TimeExperiment.limitingSamplingError('NumWarmups',1, ...
        'MaxSamples',4,'RelativeMarginOfError',0.08,'ConfidenceLevel',0.97);
    run(experiment,suite);
    trace.mark('performance_finished');
    return
end
reportDir = fullfile(testDir,['test-' cat2test '-report']);
ensureFolder(reportDir)
runner = matlab.unittest.TestRunner.withTextOutput();
junit = fullfile(reportDir,['test-' cat2test '-report.xml']);
runner.addPlugin(matlab.unittest.plugins.XMLPlugin.producingJUnitFormat(junit));
runner.addPlugin(trace);
trace.mark('before_coverage_setup');
if options.Coverage
    xml = fullfile(testDir,['coverage-' cat2test '-report.xml']);
    fmt = matlab.unittest.plugins.codecoverage.CoberturaFormat(xml);
    runner.addPlugin(matlab.unittest.plugins.CodeCoveragePlugin.forFile( ...
        filePaths,'Producing',fmt));
end
trace.mark('before_run');
results = runner.run(suite);
trace.mark('after_run');
fprintf('Passed=%d, failed=%d, incomplete=%d\n',sum([results.Passed]), ...
    sum([results.Failed]),sum([results.Incomplete]))
% The runner has completed JUnit and any requested coverage report by now.
assertSuccess(results)
end

function enterTestFolder(root,testDir)
% Use the absolute location of this runner and its companion class.
% Add it before leaving root so the class stays visible during cd.
addpath(root,'-begin')
cd(testDir)
expected = fullfile(root,'FSDAMemoryPlugin.m');
actual = which('FSDAMemoryPlugin');
if ~strcmp(actual,expected)
    error('FSDA:profile:PluginPath', ...
        'In %s, expected %s but which returned "%s". Check for missing or duplicate class files.', ...
        pwd,expected,actual)
end
fprintf('[FSDA-PATH] folder=%s plugin=%s\n',pwd,actual);
end

function startFSDA()
% Isolate variables created by the original setup script.
run addFSDA2path
end

function catalog = buildCatalog(folders)
state = warning;
reset = onCleanup(@() warning(state)); %#ok<NASGU>
warning('off','all')
% The aggregate Contents.m file is unnecessary for the tests.
[catalog,~] = makecontentsfileFS('dirpath',folders, ...
    'FilterFileContent','%FScategory:','force',false);
end

function mask = categoryMask(catalog,category)
% Preserve the original, case-sensitive regex and nonempty-match semantics.
% Replacing them with new naming rules would confound the A/B comparison.
tag = @(pat) ~cellfun(@isempty,regexp(catalog(:,8),pat,'once'));
name = @(pat) ~cellfun(@isempty,regexp(catalog(:,1),pat,'once'));
switch category
    case 'all'
        mask = true(size(catalog,1),1);
    case 'graphics'
        mask = tag('VIS*') | tag('GUI');
    case 'multivariate'
        mask = tag('MULT*') & ~tag('CLUS-RobClaMULT');
    case 'multivariate-clustering'
        mask = tag('CLUS-RobClaMULT') & ~name('tclust*');
    case 'Probability-Distribution'
        mask = tag('ProbDist');
    case 'tclustMULT'
        mask = tag('CLUS-RobClaMULT') & name('tclust*') & ~name('(gpcm)|(GPCM)*');
    case 'tclustMULTgpcm'
        mask = tag('CLUS-RobClaMULT') & name('tclust*') & name('(gpcm)|(GPCM)*');
    case 'regression-clustering'
        mask = tag('CLUS-RobClaREG');
    case 'mixsim'
        mask = tag('CLUS-MixSim');
    case 'regression'
        mask = tag('REG-Regression') & ~name('(TS)|(ts)*');
    case 'regressionTS'
        mask = tag('REG-Regression') & name('(TS)|(ts)*') & ~name('LTSts.m');
    case 'regressionLTSts'
        mask = name('LTSts.m');
    case 'regressionEXT'
        mask = tag('REG-*') & ~tag('REG-Regression') & ~tag('CLUS-RobClaREG');
    case 'utilities'
        mask = tag('UTI*');
    case 'FMvol'
        mask = tag('FMvol');
    otherwise
        error('FSDA:runTests:WrgCLS','Unknown test category: %s',category)
end
end

function generated = generateScripts(catalog,mask,parseAll,testDir,trace)
files = catalog(mask,:);
if ~parseAll
    catalog = files;
end
fprintf('Passing %d rows to publishFSallFiles.\n',size(catalog,1))
rssBeforePublish = trace.mark('before_publish');
state = warning;
reset = onCleanup(@() warning(state));
warning('off','all')
[problems,out] = publishFSallFiles(catalog,'evalCode',false, ...
    'write2file',false,'ErrWrngSeeAlso',false,'msg',false);
clear reset
trace.mark('after_publish','',rssBeforePublish);
rawInfo = whos('out');
fprintf('OUT before selection: %.2f MiB (%d rows)\n',rawInfo.bytes/2^20,size(out,1))
if ~isempty(problems)
    disp(problems)
end
if size(out,1) ~= size(catalog,1)
    error('FSDA:profile:RowCount','Unexpected number of publishFSallFiles rows.')
end
if parseAll
    out = out(mask,:);
end
info = whos('out');
fprintf('Selected OUT workspace size: %.2f MiB\n',info.bytes/2^20)
trace.mark('selected_output');
generated = cell(1,0);
for k = 1:size(files,1)
    [~,base] = fileparts(files{k,1});
    item = out{k,1};
    if ~isstruct(item) || ~all(isfield(item,{'Ex','ExtraEx'}))
        error('FSDA:profile:NotParsed','Cannot parse %s.',files{k,1})
    end
    examples = [item.Ex; item.ExtraEx];
    out{k,1} = [];
    count = size(examples,1);
    for j = 1:count
        code = examples{j,3};
        if isempty(code) || contains(examples{j,1},'Interactive example')
            continue
        end
        code = strrep(strrep(strrep(code,'&lt;','<'),'&gt;','>'),'&amp;','&');
        filename = sprintf('test%s_%dof%d.m',base,j,count);
        if any(strcmp(generated,filename))
            error('FSDA:profile:Collision','Duplicate generated script: %s',filename)
        end
        writeExample(fullfile(testDir,filename),code)
        generated{end+1} = filename; %#ok<AGROW>
    end
end
if isempty(generated)
    error('FSDA:profile:NoExamples','No runnable examples were generated.')
end
trace.mark('scripts_written');
end

function writeExample(filename,code)
[fid,msg] = fopen(filename,'wt');
if fid < 0
    error('FSDA:profile:Open','Cannot open %s: %s',filename,msg)
end
cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s\nclose all\n',code);
[msg,err] = ferror(fid);
if err ~= 0
    error('FSDA:profile:Write','Cannot write %s: %s',filename,msg)
end
end

function ensureFolder(folder)
if ~isfolder(folder)
    [ok,msg] = mkdir(folder);
    if ~ok
        error('FSDA:profile:Folder','Cannot create %s: %s',folder,msg)
    end
end
end
