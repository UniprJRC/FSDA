function runAllMyTestsFS(cat2test, options)
%runAllMyTestsFS Generate and run the FSDA examples for one category.
%   runAllMyTestsFS() reads CATEGORY_TO_TEST. An empty value selects all.
%   runAllMyTestsFS('FMvol') runs one category with JUnit and Cobertura.
%   runAllMyTestsFS('FMvol',Performance=true) runs a timing experiment.
%
%   Keep this file in toolbox, next to addFSDA2path.m. The normal test
%   reports are written under toolbox/tests-<category> on all CI systems.
arguments
    cat2test char = getenv('CATEGORY_TO_TEST')
    options.Performance (1,1) logical = false
end

if isempty(cat2test)
    cat2test = 'all';
end
originalFolder = pwd;
restoreFolder = onCleanup(@() cd(originalFolder)); %#ok<NASGU>
root = fileparts(mfilename('fullpath'));
cd(root)
setupFSDA()
cd(root)

% Select before parsing. In particular, do not build OUT for every source
% and then discard most of it for each job in the CI matrix.
files = selectFiles(root,cat2test);
testDir = fullfile(root,['tests-' cat2test]);
ensureFolder(testDir)
scripts = generateScripts(files,testDir);
filePaths = fullfile(files(:,9),files(:,1));
clear files
cd(testDir)

% Old scripts can remain after a rename. Discover only this run's scripts.
lastwarn('')
suite = testsuite(sort(scripts));
msg = lastwarn;
if ~isempty(msg)
    error('FSDA:runAllMyTestsFS:WrongExample', ...
        'Warning during test suite creation for %s: %s',cat2test,msg)
end
if isempty(suite)
    error('FSDA:runAllMyTestsFS:EmptySuite','No tests found for %s.',cat2test)
end
fprintf('Generated %d scripts, discovered %d test elements.\n', ...
    numel(scripts),numel(suite))

if options.Performance
    import matlab.perftest.TimeExperiment
    experiment = TimeExperiment.limitingSamplingError('NumWarmups',1, ...
        'MaxSamples',4,'RelativeMarginOfError',0.08,'ConfidenceLevel',0.97);
    run(experiment,suite);
    return
end

% Publish one JUnit file per category so Azure does not ingest it twice.
reportDir = fullfile(testDir,['test-' cat2test '-report']);
ensureFolder(reportDir)
junit = fullfile(reportDir,['test-' cat2test '-report.xml']);
coverage = fullfile(testDir,['coverage-' cat2test '-report.xml']);
runner = matlab.unittest.TestRunner.withTextOutput();
runner.addPlugin(matlab.unittest.plugins.XMLPlugin.producingJUnitFormat(junit));
format = matlab.unittest.plugins.codecoverage.CoberturaFormat(coverage);
runner.addPlugin(matlab.unittest.plugins.CodeCoveragePlugin.forFile( ...
    filePaths,'Producing',format));
fprintf('JUnit: %s\nCobertura: %s\n',junit,coverage)
results = runner.run(suite);
fprintf('Passed=%d, failed=%d, incomplete=%d\n', ...
    sum([results.Passed]),sum([results.Failed]),sum([results.Incomplete]))
% Propagate unsuccessful tests after both plugins finish writing their XML.
assertSuccess(results)
end

function setupFSDA()
% Isolate variables created by the setup script from the runner workspace.
run addFSDA2path
end

function files = selectFiles(root,category)
included = {'graphics','regression','multivariate','clustering', ...
    'combinatorial','examples','utilities','utilities_stat','utilities_help'};
folders = findDir(root,'InclDir',included,'ExclDir',{'privateFS','datasets'});
state = warning;
restoreWarnings = onCleanup(@() warning(state));
warning('off','all')
[catalog,~] = makecontentsfileFS('dirpath',folders, ...
    'FilterFileContent','%FScategory:','force',false);
clear restoreWarnings
mask = categoryMask(catalog,category);
files = catalog(mask,:);
if isempty(files)
    error('FSDA:runAllMyTestsFS:EmptyCategory', ...
        'No source files matched category %s.',category)
end
fprintf('Category %s. Selected %d of %d source files.\n', ...
    category,size(files,1),size(catalog,1))
end

function mask = categoryMask(catalog,category)
% Preserve the original, case-sensitive regex and nonempty-match semantics.
% Both regression splits now use masks indexed by the original catalog.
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

function generated = generateScripts(files,testDir)
% Release parsed documentation when this helper returns, before discovery.
fprintf('Passing %d rows to publishFSallFiles.\n',size(files,1))
state = warning;
restoreWarnings = onCleanup(@() warning(state));
warning('off','all')
[problems,out] = publishFSallFiles(files,'evalCode',false, ...
    'write2file',false,'ErrWrngSeeAlso',false,'msg',false);
clear restoreWarnings
if ~isempty(problems)
    disp(problems)
end
if size(out,1) ~= size(files,1)
    error('FSDA:runAllMyTestsFS:RowCount','Unexpected number of publishFSallFiles rows.')
end
generated = cell(1,0);
for k = 1:size(files,1)
    [~,base] = fileparts(files{k,1});
    item = out{k,1};
    if ~isstruct(item) || ~all(isfield(item,{'Ex','ExtraEx'}))
        error('FSDA:runAllMyTestsFS:NotParsed','Cannot parse %s.',files{k,1})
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
            error('FSDA:runAllMyTestsFS:Collision','Duplicate generated script: %s',filename)
        end
        writeExample(fullfile(testDir,filename),code)
        generated{end+1} = filename; %#ok<AGROW>
    end
end
if isempty(generated)
    error('FSDA:runAllMyTestsFS:NoExamples','No runnable examples were generated.')
end
end

function writeExample(filename,code)
[fid,msg] = fopen(filename,'wt');
if fid < 0
    error('FSDA:runAllMyTestsFS:Open','Cannot open %s: %s',filename,msg)
end
cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s\nclose all\n',code);
[msg,err] = ferror(fid);
if err ~= 0
    error('FSDA:runAllMyTestsFS:Write','Cannot write %s: %s',filename,msg)
end
end

function ensureFolder(folder)
if ~isfolder(folder)
    [ok,msg] = mkdir(folder);
    if ~ok
        error('FSDA:runAllMyTestsFS:Folder','Cannot create %s: %s',folder,msg)
    end
end
end
