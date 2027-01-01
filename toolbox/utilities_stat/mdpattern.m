function [Mispat,tMisAndOut] = mdpattern(Y, varargin)
%mdpattern finds and plots missing data patterns
%
% This function is useful for investigating any structure of missing
% observations in the data. In specific case, the missing data pattern
% could be (nearly) monotone. Monotonicity can be used to simplify the
% imputation model. See Schafer (1997) for details. Also, the missing
% pattern could suggest which variables could potentially be useful for
% imputation of missing entries.
%
%<a href="matlab: docsearchFS('mdpattern')">Link to the help function</a>
%
%  Required input arguments:
%
%     Y : data matrix (2D array). Numeric matrix table or timetable.
%         Input data containing $n$ observations on $v$ quantitative
%         variables.
%         Data Types - single | double | table | timetable.
%
%  Optional input arguments:
%
%
%       Lc   :  Vector of column labels. Cell array of characters or String array.
%               Lc contains the labels of the columns of the input
%               array Y. This option is unnecessary if Y is a
%               table, because in this case Lc=X.Properties.VariableNames;
%               Example - 'Lc',{'Y1' Y2' 'Y3' 'Y4'}
%               Data Types - cell array of characters or String.
%
%
%       plots : Plot on the screen. Boolean or struct.
%               If plots is true (default), a plot which displays missing
%               data patterns is shown. If plots is false, no plot is shown.
%               If plots is a struct, the following fields can be used to
%               personalize the plot:
%                 plots.maxPatternsForBubbles = maximum number of missing
%                   patterns for which the balloon plot is used. Default is 80.
%                 plots.maxYLabels = maximum number of labels on the left
%                   and right y-axes. Default is 50.
%                 plots.maxXLabels = maximum number of labels on the bottom
%                   and top x-axes. Default is 25.
%                 plots.heatmap = if true, the heatmap is used regardless
%                   of the number of missing patterns. If false, the heatmap
%                   is used only when the number of patterns is greater than
%                   maxPatternsForBubbles. Default is false.
%                 plots.fsAxisLabel = font size of axis labels. Default is 14.
%                 plots.fsTop = font size of top x-axis tick labels.
%                   Empty value means automatic.
%                 plots.fsBottom = font size of bottom x-axis tick labels.
%                   Empty value means automatic.
%                 plots.fsLeft = font size of left y-axis tick labels.
%                   Empty value means automatic.
%                 plots.fsRight = font size of right y-axis tick labels.
%                   Empty value means automatic.
%                 plots.squareCellsMaxRatio = maximum ratio nPatterns/p
%                   for which heatmap cells are forced to be square.
%                   Default is 3.
%                 plots.minn = minimum pattern size. Positive integer. 
%                   Missingness patterns whose frequency is less than
%                   minn are omitted from the plot. This option is
%                   used only when plots is a structure. The default value is 1.
%                 plots.showExplanation = if true, explanatory text about
%                   the missing-pattern figure is displayed in the Command
%                   Window. If false, this text is suppressed. This option
%                   is used only when plots is a structure. The default
%                   value is true.
%                 plots.rowLabels = optional labels for the missingness-
%                   pattern rows. Cell array of character vectors or string
%                   array with one label for each pattern, in the same order
%                   as the first k rows of Mispat. Empty value uses pattern
%                   frequencies on the left y-axis. When plots.minn omits
%                   patterns, the corresponding labels are omitted
%                   automatically. The default value is [].
%               Example - 'plots',struct('maxPatternsForBubbles',100,'fsLeft',6)
%               Data Types - Boolean, scalar numeric or struct
%               Remark: top axis contains the name of the variables
%               Big circle means missing value; smaller filled dot
%               represents non missing value Left axis shows the number of
%               observations for each pattern. For example number 40 shows
%               that the associated patterns is repeated 40 times.
%               The sum of the numbers on the left axis is n the total
%               number of rows
%               Right axis counts the variables with missing values and it
%               is equal to the number of big circles in the
%               corresponding row.
%
%  dispresults :  Display results on the screen. Boolean.
%                 If dispresults is true it is possible to see on the
%                 screen the two output tables Xpat,tMisAndOut.
%                 The default value of dispresults is false.
%                 Example - 'dispresults',true
%                 Data Types - Boolean
%
% Output:
%
%         Mispat:  missing values pattern. table.
%                table with size (k+1)x(v+2), where k is the total number
%                of missing values patterns which are present in the data
%                matrix. The first k rows contain the patterns.
%                The last row contains n and then the total number of
%                missing values in each column. The first column contains
%                information about the number of observations for each pattern.
%                The columns of Mispat are sorted in non decreasing number of
%                outliers. The last column contains the number of variables
%                with missing values for each pattern.
%
%   tMisAndOut:  missing values and univariate outliers for each variable. .
%                The rows of this table are associated with the variables.
%                The columns are referred to a series of statistics.
%                More precisely:
%                Columns 1:4 contain mean and median, std deviation
%                and rescaled MAD (median absolute deviation).
%                Fifth column (Count_miss) contains the number of missing
%                values for each variable.
%                Sixth column (Percmiss) contains the percentage of missing data
%                for each variable.
%                Seventh and eight column contain the number of outliers
%                respectively in the left and right tail of the
%                distribution. The criterion to decide whether a unit is
%                outlier is based on the boxplot concept, that is the
%                outliers are the units which are above x0.75+1.5*IQR or
%                below x0.25-1.5*IQR, where IQR is the inter quartile range.
%
%
% See also balloonplot, bubblechart
%
% References:
%
% Schafer, J.L. (1997). "Analysis of Incomplete Multivariate Data". London: Chapman & Hall.
%
%
% Required Toolboxes: Statistics and Machine Learning Toolbox
%
% Copyright 2008-2025.
% Written by FSDA team
%
%
%
%<a href="matlab: docsearchFS('mdpattern')">Link to the help function</a>
%
%$LastChangedDate::                      $: Date of the last commit

% Examples:

%{
    %% mdpattern with table input.
    % Load the nhanes data
    % The nhanes data is a dataset with 25 observations on the following 4 variables.
    % age, Age group (1=20-39, 2=40-59, 3=60+).
    % bmi, Body mass index (kg/m**2).
    % hyp, Hypertensive (1=no,2=yes).
    % chl, Total serum cholesterol (mg/dL).
    % namvar array of strings containing the names of the columns of X.
     namvar=["age"  "bmi" "hyp" "chl"];
     X=[1   NaN  NaN  NaN
     2 22.7   1 187
     1   NaN   1 187
     3   NaN  NaN  NaN
     1 20.4   1 113
     3   NaN  NaN 184
     1 22.5   1 118
     1 30.1   1 187
     2 22.0   1 238
     2   NaN  NaN  NaN
     1   NaN  NaN  NaN
     2   NaN  NaN  NaN
     3 21.7   1 206
     2 28.7   2 204
     1 29.6   1  NaN
     1   NaN  NaN  NaN
     3 27.2   2 284
     2 26.3   2 199
     1 35.3   1 218
     3 25.5   2  NaN
     1   NaN  NaN  NaN
     1 33.2   1 229
     1 27.5   1 131
     3 24.9   1  NaN
     2 27.4   1 186];
     Xtable=array2table(X,VariableNames=namvar);
     [Mispat,tMisAndOut]=mdpattern(Xtable);
%}

%{
    %% Example of the use of options dispresults and plots.
    % Load the nhanes data
    % The nhanes data is a dataset with 25 observations on the following 4 variables.
    % age, Age group (1=20-39, 2=40-59, 3=60+).
    % bmi, Body mass index (kg/m**2).
    % hyp, Hypertensive (1=no,2=yes).
    % chl, Total serum cholesterol (mg/dL).
    % namvar array of strings containing the names of the columns of X.
     namvar=["age"  "bmi" "hyp" "chl"];
     X=[1   NaN  NaN  NaN
     2 22.7   1 187
     1   NaN   1 187
     3   NaN  NaN  NaN
     1 20.4   1 113
     3   NaN  NaN 184
     1 22.5   1 118
     1 30.1   1 187
     2 22.0   1 238
     2   NaN  NaN  NaN
     1   NaN  NaN  NaN
     2   NaN  NaN  NaN
     3 21.7   1 206
     2 28.7   2 204
     1 29.6   1  NaN
     1   NaN  NaN  NaN
     3 27.2   2 284
     2 26.3   2 199
     1 35.3   1 218
     3 25.5   2  NaN
     1   NaN  NaN  NaN
     1 33.2   1 229
     1 27.5   1 131
     3 24.9   1  NaN
     2 27.4   1 186];
     Xtable=array2table(X,VariableNames=namvar);
     % Plot is not shown.
     plots=false;
     % option dispresults shows a detailed explanation of
     % the content of two output matrices in the command window.
     dispresults=true;
     [Mispat,tMisAndOut]=mdpattern(Xtable,'plots',false,'dispresults',dispresults);
%}

%{
     % Example of mdpattern with timetable input.
     TT = readtimetable('outages.csv');
     [A,B]=mdpattern(TT(:,["Loss" "Customers" ]))
%}

%{
    %% An example with 2 simulated patterns of missing values.
    close all
    n=10000;
    p=10;
    X=randn(n,p);
    % Create first missing  data pattern
    n1=300; n2=3;
    rowsWithMis=randsample(n,n1);
    colsWithMis=randsample(p,n2);
    X(rowsWithMis,colsWithMis)=NaN;
    % Create second missing  data pattern
    n1=120; n2=5;
    rowsWithMis=randsample(n,n1);
    colsWithMis=randsample(p,n2);
    X(rowsWithMis,colsWithMis)=NaN;
    mdpattern(X);
%}

%{
    % Personalized plots option: reduce tick labels and font size.
    close all
    n = 1000;
    p = 12;
    X = randn(n,p);

    rng(10)
    for j = 2:p
        rowsWithMis = randsample(n,round(0.25*n));
        X(rowsWithMis,j) = NaN;
    end

    plots = struct;
    plots.maxYLabels = 20;
    plots.maxXLabels = 8;
    plots.fsTop = 8;
    plots.fsBottom = 8;
    plots.fsLeft = 6;
    plots.fsRight = 6;

    mdpattern(X,'plots',plots);
%}


%{
    %% Personalized plots option: show only sufficiently frequent patterns.
    % Missingness patterns occurring 6 times or fewer are omitted from the plot.
    close all
    rng(30)
    X = randn(500,8);
    X(rand(size(X)) < 0.20) = NaN;

    plots = struct;
    plots.minn = 7;
    mdpattern(X,'plots',plots);
%}

%{
    %% Personalized plots option: force heatmap.
    % Load the nhanes data
    % The nhanes data is a dataset with 25 observations on the following 4 variables.
    % age, Age group (1=20-39, 2=40-59, 3=60+).
    % bmi, Body mass index (kg/m**2).
    % hyp, Hypertensive (1=no,2=yes).
    % chl, Total serum cholesterol (mg/dL).
    % namvar array of strings containing the names of the columns of X.
     namvar=["age"  "bmi" "hyp" "chl"];
     X=[1   NaN  NaN  NaN
     2 22.7   1 187
     1   NaN   1 187
     3   NaN  NaN  NaN
     1 20.4   1 113
     3   NaN  NaN 184
     1 22.5   1 118
     1 30.1   1 187
     2 22.0   1 238
     2   NaN  NaN  NaN
     1   NaN  NaN  NaN
     2   NaN  NaN  NaN
     3 21.7   1 206
     2 28.7   2 204
     1 29.6   1  NaN
     1   NaN  NaN  NaN
     3 27.2   2 284
     2 26.3   2 199
     1 35.3   1 218
     3 25.5   2  NaN
     1   NaN  NaN  NaN
     1 33.2   1 229
     1 27.5   1 131
     3 24.9   1  NaN
     2 27.4   1 186];
     Xtable=array2table(X,VariableNames=namvar);
    close all
    plots = struct;
    plots.heatmap = true;
    mdpattern(Xtable,'plots',plots);
%}

%{
    % Personalized plots option: force heatmap without square cells.
    close all
    n = 1000;
    p = 8;
    X = randn(n,p);

    rng(20)
    for j = 1:p
        rowsWithMis = randsample(n,round(0.30*n));
        X(rowsWithMis,j) = NaN;
    end

    plots = struct;
    plots.heatmap = true;
    plots.squareCellsMaxRatio = 1;

    mdpattern(X,'plots',plots);
%}


%{
    %% Personalized plots option: show or hide the explanatory text.
    % Capture the Command Window output and verify that the explanatory
    % text is suppressed or displayed according to showExplanation.
    close all
    rng(40)
    X = randn(200,6);
    X(rand(size(X)) < 0.15) = NaN;

    plots = struct;
    plots.showExplanation = false;
    txt = evalc('mdpattern(X,''plots'',plots);');
    assert(~contains(txt,'Detailed explanation'))

    close(gcf)
    plots.showExplanation = true;
    txt = evalc('mdpattern(X,''plots'',plots);');
    assert(contains(txt,'Detailed explanation'))
%}

%{
    % Personalized plots option: supply row labels.
    % The labels must follow the order of the pattern rows in Mispat.
    close all
    rng(50)
    X = randn(300,5);
    X(rand(size(X)) < 0.12) = NaN;

    [Mispat,~] = mdpattern(X,'plots',false);
    nPatterns = height(Mispat)-1;

    plots = struct;
    plots.rowLabels = compose('P%d (n=%d)', ...
        (1:nPatterns)',Mispat{1:nPatterns,1});
    plots.showExplanation = false;

    mdpattern(X,'plots',plots);
%}

%% Beginning of code

[n,p]=size(Y);

plots = true;

plotsdef = struct;
plotsdef.maxPatternsForBubbles = 80;
plotsdef.maxYLabels = 50;
plotsdef.maxXLabels = 25;

% If false, use automatic behavior: balloon plot for small patterns and
% heatmap for large patterns. If true, force the heatmap.
plotsdef.heatmap = false;

% Font sizes. Empty means automatic.
plotsdef.fsAxisLabel = 14;
plotsdef.fsTop = [];
plotsdef.fsBottom = [];
plotsdef.fsLeft = [];
plotsdef.fsRight = [];
plotsdef.squareCellsMaxRatio = 3;
% Minimum frequency of a pattern to be displayed when plots is a structure.
% Patterns with frequency < minn are omitted from the plot.
plotsdef.minn = 1;
% Display explanatory text about the missing-pattern figure in the Command
% Window. The default preserves the historical mdpattern behaviour.
plotsdef.showExplanation = true;
% Optional custom labels for the pattern rows. Empty means that frequencies
% are shown on the left y-axis.
plotsdef.rowLabels = [];
plotOptions=plotsdef;
plotsIsStruct = false;

dispresults=false;
Lc='';
if nargin>1

    options=struct('Lc',Lc,'plots',plots,...
        'dispresults',dispresults);

    [varargin{:}] = convertStringsToChars(varargin{:});
    UserOptions=varargin(1:2:length(varargin));
    if ~isempty(UserOptions)
        UserOptions=varargin(1:2:length(varargin));
        if ~isempty(UserOptions)
            % Check if number of supplied options is valid
            if length(varargin) ~= 2*length(UserOptions)
                error('FSDA:mdpattern:WrongInputOpt','Number of supplied options is invalid. Probably values for some parameters are missing.');
            end
            % Check if user options are valid options
            aux.chkoptions(options,UserOptions)
        end

        % Write in structure 'options' the options chosen by the user
        if nargin > 2
            for i=1:2:length(varargin)
                options.(varargin{i})=varargin{i+1};
            end
        end
        Lc  = options.Lc;
        dispresults=options.dispresults;


        plots = options.plots;

        if isstruct(plots)

            plotsStruct = plots;
            plots = true;
            plotsIsStruct = true;

            % Check supplied plot fields
            plotFields = fieldnames(plotsStruct);
            validPlotFields = fieldnames(plotsdef);

            for i = 1:numel(plotFields)
                if ~any(strcmp(plotFields{i},validPlotFields))
                    error('FSDA:mdpattern:WrongInputOpt', ...
                        'Field %s is not a valid field of option plots.',plotFields{i});
                end
            end

            % Merge user plot options with defaults
            plotOptions = plotsdef;
            for i = 1:numel(plotFields)
                plotOptions.(plotFields{i}) = plotsStruct.(plotFields{i});
            end

            % checks for struct fields:
            if plotOptions.maxYLabels < 1 || plotOptions.maxXLabels < 1
                error('FSDA:mdpattern:WrongInputOpt', ...
                    'Fields maxYLabels and maxXLabels must be positive integers.');
            end

            if plotOptions.maxPatternsForBubbles < 1
                error('FSDA:mdpattern:WrongInputOpt', ...
                    'Field maxPatternsForBubbles must be a positive integer.');
            end

        elseif islogical(plots) || isnumeric(plots)

            if ~isscalar(plots) || ~(plots == 0 || plots == 1)
                error('FSDA:mdpattern:WrongInputOpt', ...
                    'Option plots must be true, false, 0, 1, or a structure.');
            end

            plots = logical(plots);
            plotOptions = plotsdef;

        else

            error('FSDA:mdpattern:WrongInputOpt', ...
                'Option plots must be logical, numeric 0/1, or a structure.');

        end


        if ~isscalar(plotOptions.heatmap) || ...
                ~(islogical(plotOptions.heatmap) || isnumeric(plotOptions.heatmap)) || ...
                ~(plotOptions.heatmap == 0 || plotOptions.heatmap == 1)
            error('FSDA:mdpattern:WrongInputOpt', ...
                'Field heatmap must be true, false, 0, or 1.');
        end
        plotOptions.heatmap = logical(plotOptions.heatmap);


        fontFields = {'fsAxisLabel','fsTop','fsBottom','fsLeft','fsRight'};
        for ii = 1:numel(fontFields)
            f = fontFields{ii};
            if ~isempty(plotOptions.(f)) && ...
                    (~isscalar(plotOptions.(f)) || plotOptions.(f) <= 0)
                error('FSDA:mdpattern:WrongInputOpt', ...
                    'Field %s must be empty or a positive scalar.',f);
            end
        end

        if ~isscalar(plotOptions.squareCellsMaxRatio) || ...
                plotOptions.squareCellsMaxRatio <= 0
            error('FSDA:mdpattern:WrongInputOpt', ...
                'Field squareCellsMaxRatio must be a positive scalar.');
        end

        if ~isscalar(plotOptions.minn) || ~isnumeric(plotOptions.minn) || ...
                plotOptions.minn < 1 || plotOptions.minn ~= floor(plotOptions.minn)
            error('FSDA:mdpattern:WrongInputOpt', ...
                'Field minn must be an integer greater or equal than 1.');
        end

        if ~isscalar(plotOptions.showExplanation) || ...
                ~(islogical(plotOptions.showExplanation) || ...
                isnumeric(plotOptions.showExplanation)) || ...
                ~(plotOptions.showExplanation == 0 || ...
                plotOptions.showExplanation == 1)
            error('FSDA:mdpattern:WrongInputOpt', ...
                'Field showExplanation must be true, false, 0, or 1.');
        end
        plotOptions.showExplanation = logical(plotOptions.showExplanation);

    end
end

% Normalize optional row labels. Their length is checked after the missingness
% patterns have been constructed.
rowLabels = strings(0,1);
if ~isempty(plotOptions.rowLabels)
    if isstring(plotOptions.rowLabels)
        rowLabels = plotOptions.rowLabels(:);
    elseif iscell(plotOptions.rowLabels) && ...
            all(cellfun(@ischar,plotOptions.rowLabels(:)))
        rowLabels = string(plotOptions.rowLabels(:));
    else
        error('FSDA:mdpattern:WrongInputOpt', ...
            ['Field rowLabels must be empty, a string array, or a cell ' ...
            'array of character vectors.']);
    end

    if any(ismissing(rowLabels))
        error('FSDA:mdpattern:WrongInputOpt', ...
            'Field rowLabels cannot contain missing strings.');
    end
end

if ~(istable(Y) || istimetable(Y))
    if isempty(Lc)
        % Lc=cellstr(num2str((1:p)'));
        Lc=strrep(strcat("Y",num2str((1:p)')),' ','');
    else
        % Check that the length of Lc is equal to p
        if length(Lc)~=p
            error('FSDA:mdpattern:WrongInputOpt','Wrong length of column labels');
        end
    end
    Yd=Y;
else
    if istimetable(Y)
        Y=timetable2table(Y,'ConvertRowTimes',false);
    end
    Lc=Y.Properties.VariableNames;

    % Replace non-numeric/logical/categorical variables (e.g., string, cellstr,
    % datetime) with NaN columns in a temporary table copy so table2array does
    % not fail, while keeping original Y intact for ismissing(Y).
    Tc = convertvars(Y, @(x) ~(isnumeric(x)||islogical(x)||iscategorical(x)), @(x) NaN(size(x)));
    % Convert categorical variables to double codes (NaN for undefined)
    Yd = table2array(convertvars(Tc, @iscategorical, @double));
end


misY=ismissing(Y);
numbermisEachcol=sum(misY,1);
[numbermisEachcolOrd,ordercols]=sort(numbermisEachcol,'ascend');
Ysorcols=misY(:,ordercols);
YsorcolsVarNames=Lc(ordercols);

Yboo=~Ysorcols;

[Yuni,~,ib]=unique(Yboo,'rows');
tab=tabulateFS(ib);

Yuniz=flipud([tab(:,2) Yuni sum(~Yuni,2)]);

Yfin=[Yuniz;[n numbermisEachcolOrd sum(numbermisEachcolOrd)]];

nPatternsAll = size(Yfin,1)-1;
if ~isempty(rowLabels) && numel(rowLabels) ~= nPatternsAll
    error('FSDA:mdpattern:WrongInputOpt', ...
        ['Field rowLabels must contain one label for each missingness ' ...
        'pattern, that is %d labels for the current data.'],nPatternsAll);
end


totpa=size(Yfin,1);
rownamXfin="Pattern"+(1:totpa)';
rownamXfin(end)="totPatOrMis";
vanamXfin=[{'NrowsWithPattern'} YsorcolsVarNames(:)' {'NvarWithMis'}];

Mispat=array2table(Yfin,'RowNames',rownamXfin,'VariableNames',vanamXfin);


MisAndOut=zeros(p,8);
quant=[0.25 0.75];
for j=1:p
    Yj=Yd(:,j);
    mj=mean(Yj,'omitnan');
    medianj=median(Yj,'omitnan');
    sigmaj=std(Yj,'omitnan');
    madj= 1.4826*mad(Yj,1);
    % Count missing entries from misY rather than isnan(Yd) so non-numeric
    % table variables (mapped to NaN in Yd) report their true missing count.
    countMissingj=sum(misY(:,j));
    percMissingj=100*countMissingj/n;
    Yjnomiss=Yj(~isnan(Yj));
    quart=quantile(Yjnomiss,quant);
    DI=quart(2)-quart(1);
    ThreshInf=quart(1)-1.5*DI;
    ThreshSup=quart(2)+1.5*DI;
    outSUPj=sum(Yjnomiss>ThreshSup);
    outINFj=sum(Yjnomiss<ThreshInf);

    tot=[mj medianj sigmaj madj countMissingj percMissingj outINFj outSUPj];
    MisAndOut(j,:)=tot;

end

namesVariablesMisAndOut={'Mean' 'Median'   'Stdev' 'MAD'  'Count_miss' ...
    'Perc_miss'    'outInf'    'outSup'};
tMisAndOut=array2table(MisAndOut,"RowNames",Lc,"VariableNames",namesVariablesMisAndOut);

%% dispresults and plots
Mispat11=num2str(Mispat{1,1});

if dispresults==true
    disp('Table which shows missing values patterns')
    disp(Mispat)
    disp('0 means missing value and 1 represents non missing value')
    disp('First column contains the number of observations for each pattern')
    disp(['For example number ' Mispat11 ' shows that the associated pattern is repeated ' Mispat11 ' times'])
    disp('The sum of the numbers in the first column is n, that is the total number of rows')
    disp('The last column shows the number of variables with missing values for that particular pattern')
    disp('------------------------')
    disp('Missing value and outlier report')
    disp(tMisAndOut)
    disp('Columns outInf and outSup contain the number of units which are')
    disp('above x0.75+1.5*IQR or below x0.25-1.5*IQR, where IQR is the interquartile range')
end


if plots == true

    % Select the patterns to be displayed. Option plots.minn is active only
    % when plots is supplied as a structure. Patterns with frequency less
    % than or equal to minn are omitted from the graph, while the output
    % tables Mispat and tMisAndOut continue to refer to the complete data.
    YfinPlot = Yfin;
    rowLabelsPlot = rowLabels;
    if plotsIsStruct
        keepPattern = Yfin(1:end-1,1) >= plotOptions.minn;
        if ~any(keepPattern)
            error('FSDA:mdpattern:NoPatternsForPlot', ...
                ['No missingness pattern has frequency greater than plots.minn=%d. ' ...
                'Decrease plots.minn to display at least one pattern.'], ...
                plotOptions.minn);
        end
        YfinPlot = [Yfin(keepPattern,:); Yfin(end,:)];
        if ~isempty(rowLabelsPlot)
            rowLabelsPlot = rowLabelsPlot(keepPattern);
        end
    end

    Ysel = YfinPlot(1:end-1,2:end-1);
    nPatterns = size(Ysel,1);
    p = size(Ysel,2);


    fsAxisLabel = plotOptions.fsAxisLabel;

    if isempty(plotOptions.fsTop)
        fsTop = max(7,min(14,round(180/p)));
    else
        fsTop = plotOptions.fsTop;
    end

    if isempty(plotOptions.fsBottom)
        fsBottom = max(7,min(14,round(180/p)));
    else
        fsBottom = plotOptions.fsBottom;
    end

    if isempty(plotOptions.fsLeft)
        fsLeft = max(5,min(14,round(700/nPatterns)));
    else
        fsLeft = plotOptions.fsLeft;
    end

    if isempty(plotOptions.fsRight)
        fsRight = max(5,min(14,round(700/nPatterns)));
    else
        fsRight = plotOptions.fsRight;
    end

    maxYLabels = plotOptions.maxYLabels;
    maxXLabels = plotOptions.maxXLabels;
    maxPatternsForBubbles = plotOptions.maxPatternsForBubbles;



    ystep = max(1,ceil(nPatterns/maxYLabels));
    yt = 1:ystep:nPatterns;

    xstep = max(1,ceil(p/maxXLabels));
    xt = 1:xstep:p;

    isHeatmap = plotOptions.heatmap == true || nPatterns > maxPatternsForBubbles;
    useSquareCells = isHeatmap && nPatterns/p <= plotOptions.squareCellsMaxRatio;

    if isHeatmap

        if useSquareCells
            fig = gcf;
            fig.Position(3) = max(700,80*p);
            fig.Position(4) = max(500,80*nPatterns);
        end


        % Heatmap: 1 = missing, 0 = observed
        Z = double(Ysel);

        imagesc(Z);

        % 0 = observed, 1 = missing
        colormap(gca,[0 0.4470 0.7410
            0.8500 0.3250 0.0980]);

        clim([0 1]);
        ax1 = gca;
        set(ax1,'YDir','normal');

        if useSquareCells
            axis image
            ax1.DataAspectRatio = [1 1 1];
        else
            axis normal
        end


        % Exact limits around the cells
        xlim([0.5 p+0.5]);
        ylim([0.5 nPatterns+0.5]);

        % Cell grid
        if nPatterns <= 100
            hold on
            for i = 0.5:1:nPatterns+0.5
                line([0.5 p+0.5],[i i],'Color',[0 0 0],'LineWidth',0.25);
            end
            for j = 0.5:1:p+0.5
                line([j j],[0.5 nPatterns+0.5],'Color',[0 0 0],'LineWidth',0.25);
            end
            hold off
        end
    else

        balloonplot(~Ysel);

        map = [0 0 0.3
            0 0 0.4
            0 0 0.5
            0 0 0.6
            0 0 0.8
            0 0 1.0];

        colormap(map);
        colorbar('off');

        if nPatterns > 8
            maxBubble = max(4,30 - 0.7*nPatterns);
            bubblesize([1 maxBubble]);
        else
            bubblesize([2 30]);
        end

    end

    set(gcf,'Name','Missing data pattern figure');

    ax1 = gca;
    ax1.XTick = xt;
    ax1.XTickLabel = string(YfinPlot(end,xt+1));
    ax1.YTick = yt;
    if isempty(rowLabelsPlot)
        ax1.YTickLabel = string(YfinPlot(nPatterns-yt+1,1));
    else
        ax1.YTickLabel = rowLabelsPlot(nPatterns-yt+1);
    end

    ax1.XAxis.FontSize = fsBottom;
    ax1.YAxis.FontSize = fsLeft;

    xlabel(ax1,"Number of missing values for each variable", ...
        'FontSize',fsAxisLabel);

    if isempty(rowLabelsPlot)
        ylabel(ax1,"Number of rows with a particular pattern", ...
            'FontSize',fsAxisLabel);
    else
        ylabel(ax1,"Missingness pattern", ...
            'FontSize',fsAxisLabel);
    end

    ax2 = axes('Position',get(ax1,'Position'), ...
        'Color','none', ...
        'XAxisLocation','top', ...
        'YAxisLocation','right', ...
        'XLim',get(ax1,'XLim'), ...
        'YLim',get(ax1,'YLim'), ...
        'XTick',xt, ...
        'YTick',yt, ...
        'TickLength',[0 0], ...
        'XMinorTick','off');

    % Important for heatmap with square cells

    if useSquareCells
        set(ax2,'DataAspectRatio',get(ax1,'DataAspectRatio'));
        set(ax2,'PlotBoxAspectRatio',get(ax1,'PlotBoxAspectRatio'));
        axis(ax2,'image');
        ax2.XLim = ax1.XLim;
        ax2.YLim = ax1.YLim;
    end

    ax2.XTick = xt;
    ax2.YTick = yt;
    ax2.XTickLabel = YsorcolsVarNames(xt);
    ax2.YTickLabel = string(YfinPlot(nPatterns-yt+1,end));

    ax2.XAxis.FontSize = fsTop;
    ax2.YAxis.FontSize = fsRight;

    if nPatterns > 2*plotOptions.maxYLabels
        ax2.YTickLabel = [];
    end

    if p > 10
        ax2.XTickLabelRotation = 45;
    end

    ylabel(ax2,'Number of variables with missing values', ...
        'FontSize',fsAxisLabel);

    if ~isHeatmap
        linkaxes([ax1 ax2]);
    end

    if plotOptions.showExplanation
        disp('Detailed explanation of the "Missing data pattern figure"')
        disp('Top axis contains the names of the variables.')
        if isHeatmap
            disp(['In the heatmap, red cells mean missing values and blue ' ...
                'cells mean non-missing values.'])
        else
            disp(['Big circle means missing value; smaller filled dot ' ...
                'represents non-missing value.'])
        end
        if isempty(rowLabelsPlot)
            disp(['Left axis shows the number of observations for each ' ...
                'displayed pattern.'])
        else
            disp('Left axis shows the supplied missingness-pattern labels.')
        end
        if plotsIsStruct
            nDisplayed = sum(YfinPlot(1:end-1,1));
            nOmittedPatterns = sum(~keepPattern);
            nOmittedRows = n - nDisplayed;
            fprintf(['Only patterns with frequency greater than ' ...
                'plots.minn=%d are shown. %d patterns corresponding to ' ...
                '%d rows have been omitted.\n'], ...
                plotOptions.minn,nOmittedPatterns,nOmittedRows);
            fprintf(['The displayed pattern frequencies sum to %d ' ...
                'rows.\n'],nDisplayed);
        else
            disp(['The sum of the numbers on the left axis is n, the ' ...
                'total number of rows.'])
        end
        disp('Right axis counts the variables with missing values.')
        disp(['The number of missing values for each variable is shown ' ...
            'on the bottom axis.'])
    end

end

end

%FScategory:MULT-MissingData
