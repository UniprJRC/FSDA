function brushSRegressionResidualsVsBreakdownPoint(exampleIndex,executionMode)
%brushSRegressionResidualsVsBreakdownPoint Brush S-regression residuals as
% the breakdown point varies and highlight selected units in the yX plot.
%
%<a href="matlab: docsearchFS('brushSRegressionResidualsVsBreakdownPoint')">Link to the help page for this function</a>
%
% Select Stars, multiple-regression, or Hawkins data. The plot monitors
% scaled residuals as the breakdown point varies. Brushing units highlights
% their positions in the linked yXplot.
%
% Required input arguments:
%
% None.
%
% Optional input arguments:
%
% exampleIndex : Dataset selector. Scalar integer from 1 to 3. Selects the
%                dataset to display. If omitted, the launcher opens for
%                dataset selection.
%                Example - 1
%                Data Types - integer
% executionMode : Execution mode. Character vector or string scalar. Set to
%                 'interactive' to enable brushing in the selected example.
%                 This mode is used by the responsive launcher.
%                 Example - brushSRegressionResidualsVsBreakdownPoint(1,'interactive')
%                 Data Types - char | string
%
% Output:
%
% None.
%
% See also: Sregeda, resfwdplot, brushMMRegressionResidualsVsEfficiency
%
% References:
%
%   Tufte E.R. (1983), "The visual display of quantitative information",
%   Graphics Press, Cheshire.
%
% Required Toolboxes: Statistics and Machine Learning Toolbox
%
% Copyright 2008-2026.
% Written by FSDA team

%
%<a href="matlab: docsearchFS('brushSRegressionResidualsVsBreakdownPoint')">Link to the help page for this function</a>
%
%$LastChangedDate::                      $: Date of the last commit
%
% Examples:
%
%{
% Interactive_example
% Open the GUI or run the Stars-data example.
brushSRegressionResidualsVsBreakdownPoint
%}
%
%{
% Run the first dataset example without interactive brushing.
brushSRegressionResidualsVsBreakdownPoint(1);
%}
%
%% Beginning of code

itemNames = {'Stars data','Multiple regression','Hawkins data'};
interactive = false;

if nargin == 0
    if ~isMATLABReleaseOlderThan("R2026b")
        brushDemoLauncher('SBDP');
        return
    end
    [exampleIndex,selected] = listdlg('PromptString', ...
        'Choose a dataset for S-regression residual monitoring:', ...
        'SelectionMode','single','ListString',itemNames, ...
        'Name','S-regression residual monitoring');
    if ~selected
        return
    end
    interactive = true;
elseif nargin > 1
    if ~(ischar(executionMode) || (isstring(executionMode) && isscalar(executionMode))) || ...
            ~strcmpi(executionMode,'interactive')
        error('FSDA:brushSRegressionResidualsVsBreakdownPoint:InvalidExecutionMode', ...
            'The optional executionMode must be ''interactive''.')
    end
    interactive = true;
end

if ~isnumeric(exampleIndex) || ~isreal(exampleIndex) || ~isscalar(exampleIndex) || ...
        exampleIndex ~= fix(exampleIndex) || exampleIndex < 1 || exampleIndex > numel(itemNames)
    error('FSDA:brushSRegressionResidualsVsBreakdownPoint:InvalidExampleIndex', ...
        'Dataset index must be an integer from 1 to %d.',numel(itemNames))
end

[y,X] = loadRegressionData(exampleIndex);
out = Sregeda(y,X,'rhofunc','bisquare','msg',0);
if interactive
    resfwdplot(out,'databrush',true);
else
    resfwdplot(out);
end
end



function [y,X] = loadRegressionData(exampleIndex)
switch exampleIndex
    case 1
        loadedData = load('stars');
        stars = loadedData.stars;
        X = stars{:,1};
        y = stars{:,2};
    case 2
        multipleRegression = load('multiple_regression.txt');
        X = multipleRegression(:,1:3);
        y = multipleRegression(:,4);
    case 3
        hawkins = load('hawkins.txt');
        X = hawkins(:,1:8);
        y = hawkins(:,9);
end
end

%FScategory:GUI