function h = scatterboxplot(x,y,varargin)
%scatterboxplot creates scatter diagram with marginal boxplots
%
%<a href="matlab: docsearchFS('scatterboxplot')">Link to the help page for this function</a>
%
% scatterboxplot displays a 2-D scatter plot with marginal boxplots. It
% accepts two vectors, X and Y, of equal length and displays a boxplot for
% each variable along the corresponding plot margin. Name-value arguments
% accepted by scatterhist can also be specified. Options that affect the
% scatter plot or its layout, such as 'Location', 'Group', 'Marker', and
% 'MarkerSize', apply as usual. Options that only affect the marginal
% histograms do not change the marginal boxplots. Legend entries are
% clickable: click an entry to toggle the corresponding group or outliers,
% and double-click an entry to isolate it.
%
%  Required input arguments:
%
%   x :          Input data. Vector or 1-column matrix. 
%                x contains the univariate data to display in the x axis.
%
%   y :          Input data. Vector or 1-column matrix. 
%                y contains the univariate data to display in the y axis.
%
%  Optional input arguments:
%
%   Group :     A grouping variable. Vector. Vector of group identifiers.
%                 With this option scatterboxplot creates a 2D GSCATTER
%                 plot instead of a SCATTER plot, and the marginal
%                 boxplots are replaced by grouped boxplots.
%                 Example - 'Group',[1,1,1,2,2,2,2,2,2]
%                 Data Types - categorical array | logical or numeric vector | character array | string array | cell array of character vectors
%
%  PlotGroup :  Grouped plot indicator. Character. If PlotGroup is 'on'   
%               routine displays grouped boxplots. 
%               This is the default if a Group parameter is specified.
%               If PlotGroup is 'off' scatterboxplot displays boxplots of
%               the whole data set. This is the default if a Group
%               parameter is not specified.
%                 Example - 'PlotGroup','on'
%                 Data Types - character 'on' or 'off'
%
%
%
%  Output:
%
%   h :         Vector of handles. Vector. Contains the three axes handles 
%               for the scatterplot, the plot along the horizontal axis, 
%               and the plot along the vertical axis, respectively..
%               Data Types - single | double.
% 
%
%  See also scatterhist, scatterhistogram, clickableMultiLegend
%
%
% References:
%
% Required Toolboxes: Statistics and Machine Learning Toolbox
%
% Copyright 2008-2025.
% Written by FSDA team
%
%
%<a href="matlab: docsearchFS('scatterboxplot')">Link to the help page for this function</a>
%
%$LastChangedDate:: 2019-11-19 19:15:24 #$: Date of the last commit
%
%
% Examples:
%
%{
    %% A 2D scatter plot with marginal boxplots. 
    n=100;
    scatterboxplot(randn(n,1),randn(n,1));
%}
%
%{
    %% A 2D scatter plot with marginal boxplots, for grouped data.
    n=100; group=ones(n,1);
    group(1:50)=2; scatterboxplot(randn(n,1),randn(n,1),'Group',group);
%}

%{
    %% Use the Location, Group, Marker, MarkerSize, and Legend options.
    load fisheriris
    scatterboxplot(meas(:,2),meas(:,3),'Group',species, ...
        'Location','SouthEast','Marker','+do','MarkerSize',[6 6 6], ...
        'Legend','on');
    xlabel('Sepal width');
    ylabel('Petal length');
%}

%{
    % Use PlotGroup to show grouped points and pooled marginal boxplots.
    load fisheriris
    scatterboxplot(meas(:,2),meas(:,3),'Group',species, ...
        'PlotGroup','off','Location','NorthWest');
    xlabel('Sepal width');
    ylabel('Petal length');
%}

%{
    % Use Color and Marker options without a grouping variable.
    load fisheriris
    scatterboxplot(meas(:,2),meas(:,3),'Location','NorthEast', ...
        'Color','b','Marker','+','MarkerSize',8);
    xlabel('Sepal width');
    ylabel('Petal length');
%}

%{
    %% scatterboxplot for the stars data.
    Y=load('stars.txt');
    x=Y(:,1); y=Y(:,2);
    out=FSR(y,x,'plots',0);
    group=ones(length(x),1);
    group(out.outliers)=2;
    scatterboxplot(Y(:,1),Y(:,2),'Group',group);
%}

%% Beginning of code

%% Start calling function scatterhist

% scatterhist accepts an explicit 'Color' name-value pair. 
% I set it to a colorblind-safe qualitative palette (Okabe–Ito) sized to
% the number of groups before calling scatterhist, so both the scatter and
% the boxplot color inherit it consistently.

% Okabe–Ito is a colorblind-safe qualitative palette used by Zeileis et al. (2020)
okabeIto = [0.00 0.45 0.70;   % blue
            0.90 0.60 0.00;   % orange
            0.00 0.62 0.45;   % bluish green
            0.80 0.40 0.70;   % reddish purple
            0.94 0.89 0.26;   % yellow
            0.84 0.37 0.00;   % vermillion
            0.35 0.35 0.35];  % gray (fallback for extra groups)

if nargin<3
    %h=scatterhist(x,y);
    h=scatterhist(x,y,'Color',okabeIto(1,:));
    group=[];
    PlotGroup={'off'};
else
    % Parse options before creating the plot so scatterhist is called once.
    [varargin{:}] = convertStringsToChars(varargin{:});
    UserOptions=varargin(1:2:length(varargin));
    checkGroup = strcmp(UserOptions,'Group');
    if sum(checkGroup)
        % Extract the value without unwrapping cell-array grouping labels.
        group = varargin{2*find(checkGroup)};
        ngroups = numel(unique(group));
    else
        group=[];
        ngroups = 1;
    end

    checkColor = strcmp(UserOptions,'Color');
    if ~sum(checkColor)
        varargin = [varargin, {'Color', okabeIto(1:ngroups,:)}];
    end

    h=scatterhist(x,y,varargin{:,:});

    checkPlotGroup = strcmp(UserOptions,'PlotGroup');
    if sum(checkPlotGroup)
        PlotGroup = varargin(2*find(checkPlotGroup));
    else
        if ~isempty(group)
        PlotGroup={'on'};
        else
        PlotGroup={'off'};
        end
    end
end

hold on;
clr = get(h(1),'colororder');

groupForScatter = group;
groupForBoxplot = group;
if strcmp(PlotGroup{:},'off')
    groupForBoxplot=[];
end

if isempty(groupForBoxplot)
    boxplotGroupNames = {'Data'};
else
    [~,boxplotGroupNames] = grp2idx(groupForBoxplot);
    boxplotGroupNames = local_normalize_group_names(boxplotGroupNames);
end

boxplot(h(2),x,groupForBoxplot,'orientation','horizontal',...
    'label','','color',clr);
local_set_boxplot_display_names(h(2),boxplotGroupNames,'Univariate outliers');
boxplot(h(3),y,groupForBoxplot,'orientation','horizontal',...
    'label', '','color',clr);
local_set_boxplot_display_names(h(3),boxplotGroupNames,'Univariate outliers');
set(h(2:3),'XTickLabel','','YtickLabel','');

view(h(3),[270,90]);  % Rotate the Y plot
axis(h(1),'auto');    % Sync axes
hold off;

addOutlierLegendEntry(h,'Univariate outliers','Data',x,y,groupForScatter);


end

function lgd = addOutlierLegendEntry(h, entryName, dataName, x, y, group)
%addOutlierLegendEntry  Adds a clickable legend to scatterboxplot.
%
%   h         : 3-element vector of axes handles returned by scatterboxplot
%               h(1) scatter axes, h(2)-h(3) marginal (boxplot) axes.
%   entryName : (optional) label for the outlier entry.
%   dataName  : (optional) label for ungrouped data (default 'Data').

if nargin < 2 || isempty(entryName), entryName = 'Univariate outliers'; end
if nargin < 3 || isempty(dataName),  dataName  = 'Data';                end
if nargin < 4, x=[]; end
if nargin < 5, y=[]; end
if nargin < 6, group=[]; end

axS  = h(1);
hFig = ancestor(axS,'figure');

% --- 1) Marker style copied from the real boxplot outlier objects --------
hOutl = findobj(h(2:3),'Tag','Outliers');
if isempty(hOutl)
    mk = '+';  mec = 'r';
else
    mk  = hOutl(1).Marker;
    mec = hOutl(1).MarkerEdgeColor;
    if strcmp(mec,'auto'), mec = hOutl(1).Color; end
end

% --- 2) Existing legend (grouped case): enable AutoUpdate BEFORE proxy ---
lgd = findobj(hFig,'Type','Legend');
if ~isempty(lgd)
    lgd = lgd(1);
    set(lgd,'AutoUpdate','on');
end

% Preserve the existing legend layout before replacing it with a clickable one.
oldLegend = struct;
if ~isempty(lgd)
    oldLegend.Location = lgd.Location;
    oldLegend.Orientation = lgd.Orientation;
    oldLegend.FontSize = lgd.FontSize;
    oldLegend.FontName = lgd.FontName;
    oldLegend.Box = lgd.Box;
    oldLegend.Units = lgd.Units;
    oldLegend.Position = lgd.Position;
end

% Grab the data series NOW, before the proxy pollutes findobj -------------
hPts = [findobj(axS,'Type','Line'); findobj(axS,'Type','Scatter')];
hPts = local_label_scatter_groups(hPts,x,y,group,dataName);

% --- 3) Invisible NaN proxy in the scatter axes --------------------------
washold = ishold(axS);
hold(axS,'on');
hProxy = plot(axS, NaN, NaN, 'LineStyle','none', ...
    'Marker', mk, 'MarkerEdgeColor', mec, ...
    'DisplayName', entryName, 'Tag','OutlierLegendProxy');
if ~washold, hold(axS,'off'); end

% --- 4) Single-series case: build the legend and place it in the corner --
if isempty(lgd)
    % Include the data points as first entry.
    if ~isempty(hPts)
        lgd = legend(axS, [hPts(1); hProxy]);
    else
        lgd = legend(axS, hProxy);
    end

    % Empty corner of the scatterhist layout:
    %   x-range = that of the LEFT marginal axes (smallest x position)
    %   y-range = that of the BOTTOM marginal axes (smallest y position)
    set(h,   'Units','normalized');
    set(lgd, 'Units','normalized');
    posM = cell2mat(get(h(2:3),'Position'));      % 2x4 matrix
    [~,iL] = min(posM(:,1));                      % left panel
    [~,iB] = min(posM(:,2));                      % bottom panel
    corner = [posM(iL,1), posM(iB,2), posM(iL,3), posM(iB,4)];

    drawnow;                                      % legend size is now final
    lp = lgd.Position;
    lgd.Location = 'none';
    lgd.Position = [corner(1) + (corner(3)-lp(3))/2, ...
        corner(2) + (corner(4)-lp(4))/2, lp(3), lp(4)];

    oldLegend.Location = lgd.Location;
    oldLegend.Orientation = lgd.Orientation;
    oldLegend.FontSize = lgd.FontSize;
    oldLegend.FontName = lgd.FontName;
    oldLegend.Box = lgd.Box;
    oldLegend.Units = lgd.Units;
    oldLegend.Position = lgd.Position;
end

% Build the clickable legend from the data groups and the outlier proxy.
legendHandles = [hPts(:); hProxy];
lgd = clickableMultiLegend(legendHandles);
lgd.Location = oldLegend.Location;
lgd.Orientation = oldLegend.Orientation;
lgd.FontSize = oldLegend.FontSize;
lgd.FontName = oldLegend.FontName;
lgd.Box = oldLegend.Box;
lgd.Units = oldLegend.Units;
if strcmpi(oldLegend.Location,'none')
    lgd.Position = oldLegend.Position;
end
lgd.AutoUpdate = 'off';
end

function hOrdered = local_label_scatter_groups(hPts,x,y,group,dataName)
%Assign group names to scatter objects and order their legend peers.

if isempty(group)
    hOrdered = hPts([]);
    if ~isempty(hPts)
        hOrdered = hPts(1);
        if isprop(hOrdered,'DisplayName')
            hOrdered.DisplayName = dataName;
        end
    end
    return
end

[groupIndex,groupNames] = grp2idx(group);
groupNames = local_normalize_group_names(groupNames);
hOrdered = hPts([]);
used = false(size(hPts));

for iGroup = 1:numel(groupNames)
    inGroup = groupIndex == iGroup;
    match = [];

    % Match each plotted series to its source observations when possible.
    for iHandle = 1:numel(hPts)
        if used(iHandle) || ~isprop(hPts(iHandle),'XData') || ...
                ~isprop(hPts(iHandle),'YData')
            continue
        end
        xData = get(hPts(iHandle),'XData');
        yData = get(hPts(iHandle),'YData');
        xTarget = x(inGroup);
        yTarget = y(inGroup);
        if numel(xData)==sum(inGroup) && numel(yData)==sum(inGroup) && ...
                isequaln(xData(:),xTarget(:)) && isequaln(yData(:),yTarget(:))
            match = iHandle;
            break
        end
    end

    % Fall back to the existing DisplayName if the plotting function has
    % reordered or transformed the series coordinates.
    if isempty(match)
        for iHandle = 1:numel(hPts)
            if used(iHandle) || ~isprop(hPts(iHandle),'DisplayName')
                continue
            end
            currentName = get(hPts(iHandle),'DisplayName');
            if isstring(currentName), currentName = char(currentName); end
            if ischar(currentName) && strcmp(currentName,groupNames{iGroup})
                match = iHandle;
                break
            end
        end
    end

    % Last-resort fallback: preserve the plotted series order.
    if isempty(match)
        available = find(~used,1,'first');
        if isempty(available), continue; end
        match = available;
    end

    used(match) = true;
    if ~isprop(hPts(match),'DisplayName')
        continue
    end
    hPts(match).DisplayName = groupNames{iGroup};
    hOrdered(end+1,1) = hPts(match); %#ok<AGROW>
end
end

function local_set_boxplot_display_names(ax,groupNames,outlierName)
%Assign DisplayName values to each group's boxplot components.

boxplotTags = {'Box','Median','Upper Whisker','Lower Whisker', ...
    'Upper Adjacent Value','Lower Adjacent Value','Whisker', ...
    'MedianOuter','MedianInner','NotchLo','NotchHi'};
objects = findall(ax);

for iObject = 1:numel(objects)
    obj = objects(iObject);
    if ~isprop(obj,'Tag') || ~isprop(obj,'DisplayName')
        continue
    end
    objectTag = get(obj,'Tag');

    if strcmp(objectTag,'Outliers')
        obj.DisplayName = outlierName;
    elseif any(strcmp(objectTag,boxplotTags))
        if numel(groupNames)==1 && strcmp(groupNames{1},'Data')
            obj.DisplayName = 'Data';
            continue
        end

        % scatterboxplot draws horizontal boxplots, so groups are positioned
        % along the vertical data coordinate.
        if ~isprop(obj,'YData')
            continue
        end
        groupPosition = get(obj,'YData');
        groupPosition = groupPosition(isfinite(groupPosition));
        if isempty(groupPosition)
            continue
        end
        groupNumber = round(median(groupPosition));
        if groupNumber>=1 && groupNumber<=numel(groupNames)
            obj.DisplayName = groupNames{groupNumber};
        end
    end
end
end

function groupNames = local_normalize_group_names(groupNames)
%Normalize group labels to a column cell array of character vectors.

if ischar(groupNames)
    groupNames = cellstr(groupNames);
elseif isstring(groupNames)
    groupNames = cellstr(groupNames(:));
elseif ~iscell(groupNames)
    groupNames = cellstr(string(groupNames(:)));
end
groupNames = groupNames(:);
for iGroup = 1:numel(groupNames)
    if isstring(groupNames{iGroup})
        groupNames{iGroup} = char(groupNames{iGroup});
    elseif ~ischar(groupNames{iGroup})
        groupNames{iGroup} = char(string(groupNames{iGroup}));
    end
end
end

%FScategory:VIS-Mult

