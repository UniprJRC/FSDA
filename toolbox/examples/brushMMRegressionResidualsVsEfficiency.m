function brushMMRegressionResidualsVsEfficiency(eventdata,executionMode)
%brushMMRegressionResidualsVsEfficiency Brush MM-regression residuals as
% efficiency varies and highlight selected units in the yX plot.
%
% Select Stars, multiple-regression, or Hawkins data. The forward plot
% monitors scaled residuals across efficiency values; brushing units
% highlights their positions in the linked yX plot.
%
% Syntax:
%   brushMMRegressionResidualsVsEfficiency
%   brushMMRegressionResidualsVsEfficiency(exampleIndex)
%
% Input:
%   exampleIndex - Optional dataset index: 1 for Stars, 2 for multiple
%                  regression, or 3 for Hawkins. Without an index, a
%                  dataset-selection GUI is opened.
%
% See also: MMregeda, resfwdplot, brushSRegressionResidualsVsBreakdownPoint
%
% Required Toolboxes: Statistics and Machine Learning Toolbox
%
% Copyright 2026.
% Written by FSDA team

itemNames = {'Stars data','Multiple regression','Hawkins data'};
interactive = false;

if nargin == 0
    if ~isMATLABReleaseOlderThan("R2026b")
        brushDemoLauncher('MMEFF');
        return
    end
    [eventdata,selected] = listdlg('PromptString', ...
        'Choose a dataset for MM-regression residual monitoring:', ...
        'SelectionMode','single','ListString',itemNames, ...
        'Name','MM-regression residual monitoring');
    if ~selected
        return
    end
    interactive = true;
elseif nargin > 1
    if ~(ischar(executionMode) || (isstring(executionMode) && isscalar(executionMode))) || ...
            ~strcmpi(executionMode,'interactive')
        error('FSDA:brushMMRegressionResidualsVsEfficiency:InvalidExecutionMode', ...
            'The optional executionMode must be ''interactive''.')
    end
    interactive = true;
end

if ~isnumeric(eventdata) || ~isreal(eventdata) || ~isscalar(eventdata) || ...
        eventdata ~= fix(eventdata) || eventdata < 1 || eventdata > numel(itemNames)
    error('FSDA:brushMMRegressionResidualsVsEfficiency:InvalidExampleIndex', ...
        'Dataset index must be an integer from 1 to %d.',numel(itemNames))
end

[y,X] = loadRegressionData(eventdata);
out = MMregeda(y,X,'rhofunc','bisquare','Smsg',false);
if interactive
    resfwdplot(out,'databrush',true);
else
    resfwdplot(out);
end
end

%FScategory:GUI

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
