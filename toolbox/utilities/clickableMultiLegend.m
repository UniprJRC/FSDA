function [varargout] = clickableMultiLegend(varargin)
%clickableMultiLegend hides/shows symbols inside all gplotmatrix subplots (or similar multi-plots) clicking on the legend.
%
%<a href="matlab: docsearchFS('clickableMultiLegend')">Link to the help page for this function</a>
%
% It is typically applied to gplotmatrix figures. By clicking on a text
% label in the legend, the graphics (line or patch) objects associated to
% that label in all subplots are turned on and off (hide/show).
% Double-clicking a legend entry isolates its graphics objects and hides
% the objects associated with the other legend entries. Double-clicking
% the isolated entry again restores the visibility state from before the
% isolation.
%
% The extension to multiple plots is realized by looking for graphics
% objects with the same DisplayName property of the one associated to the
% legend label. Therefore, the function should work also through plots in
% different figures.
%
% clickableMultiLegend accepts the same parameters of the legend function
% and can be used in the same way.
%
% Required input arguments:
%
% Optional input arguments:
%
% Output:
%
% Optional Output:
%
%     HLEG : handle to legend. Graphics handle. This is the handle to
%            legend on the current axes or empty if none exists.
%
% See also: legend, yXplot
%
% References:
%
% Deoras A. (2008),
% http://www.mathworks.com/matlabcentral/fileexchange/21799-clickablelegend-interactive-highlighting-of-data-in-figures/content/clickableLegend.m
% [clickableMultiLegend extends the clickableLegend by Ameya Deoras to
% figures with one legend for several subplots].
%
% Copyright 2008-2025.
% clickableMultiLegend has been adapted to this toolbox by FSDA team
%
%<a href="matlab: docsearchFS('clickableMultiLegend')">Link to the help page for this function</a>
%
%
%$LastChangedDate::                      $: Date of the last commit
%
% Examples

%{
    % ClickableMultilegend applied to a plotmatrix without groups.
    % In this case, ClickableMultilegend has no effect on the plot.
    gplotmatrix(randn(50,2));
    clickableMultiLegend
%}

%{
    % ClickableMultilegend applied to a plotmatrix without groups.
    % In this case, the argument is used to give a name to the units 
    % of the group. 
    gplotmatrix(randn(50,2));
    clickableMultiLegend('The units in the plot','FontSize',14)
%}

%{
   % ClickableMultilegend applied to a single scatter with several groups.
    % Simulate 3 groups
    n1=30; n2=20; n3=50;
    y = [rand(n1,1); rand(n2,1)+1; rand(n3,1)+2];
    group= [2*ones(n1,1); ones(n2,1); zeros(n3,1)];
    X = rand(n1+n2+n3,1);
    gscatter(X,y,group);

    % Make the legends clickable
    clickableMultiLegend()
%}

%{
     % clickableMultiLegend applied to two plots with lines with same legend names.
     % Clicking on a legend line, will show/hide the selected line in both plots. 
     z = peaks(100);
     plot(z(:,26:5:50),'LineWidth',3)
     grid on;

     % define the names of the legend labels for both plots
     names = {'Line1','Line2','Line3','Line4','Line5'};
     clickableMultiLegend(names , 'Location', 'NorthWest','FontSize',14)

     figure;
     plot(z(:,32:5:56),'LineWidth',3)
     grid on;
     hlegend=clickableMultiLegend(names, 'Location',
     'NorthWest','FontSize',14);
%}

%{
    % clickableMultiLegend applied without arguments to multiple subplots.
    
    % Simulate X and y with 3 groups
    X = rand(100,4);
    y = [rand(10,1); rand(20,1)+1; rand(70,1)+2];
    group= [2*ones(10,1); ones(20,1); zeros(70,1)];

    % Generate the scatter matrix
    gplotmatrix(X,y,group);

    % Without arguments, the effect is on the default legend
    clickableMultiLegend()

%}

%{
    % clickableMultiLegend applied with legend style arguments to multiple subplots.
    
    % Simulate X and y with 3 groups
    X = rand(100,4);
    y = [rand(10,1); rand(20,1)+1; rand(70,1)+2];
    group= [2*ones(10,1); ones(20,1); zeros(70,1)];

    % Generate the scatter matrix
    gplotmatrix(X,y,group);

    % Now we just want to change the font size of the legend
    clickableMultiLegend('FontSize',14)
%}

%{
    % clickableMultiLegend applied with legend names to multiple subplots.

    % Simulate X and y with 3 groups
    X = rand(100,4);
    y = [rand(10,1); rand(20,1)+1; rand(70,1)+2];
    group= [2*ones(10,1); ones(20,1); zeros(70,1)];

    % Generate the scatter matrix
    gplotmatrix(X,y,group);

    % Update the legend and make them clickable
    clickableMultiLegend({'group 1' , 'group 2' , 'group 3'},'FontSize',14);

%}

%{
    % clickableMultiLegend applied with the handles of the line objects in multiple subplots.
    
    % This example shows that clickableMultiLegend can also receive the 
    % handles returned by a multiple panel figure such as gplotmatrix.

    % Simulate X and y with 3 groups
    X = rand(100,4);
    y = [rand(10,1); rand(20,1)+1; rand(70,1)+2];
    group= [2*ones(10,1); ones(20,1); zeros(70,1)];

    % Generate the scatter matrix
    [H,AX,bigax] = gplotmatrix(X,y,group);

    % Set the DisplayName property (i.e. the texts of the legend) in all panels.
    % Note that in the gplotmatrix only one legend is visible.
    set(H(:,:,1),'DisplayName','group 10');
    set(H(:,:,2),'DisplayName','group 20');
    set(H(:,:,3),'DisplayName','group 30');

    % Get the handles of the legend to update
    hLines  = findobj(AX(1,end), 'type', 'line');

    % Update the legend and make them clickable
    clickableMultiLegend(hLines,'FontSize',14)

%}

%{
    % clickableMultiLegend again with the line objects handles, with a change in the legend order.

    % Simulate X and y with 3 groups
    X = rand(100,4);
    y = [rand(10,1); rand(20,1)+1; rand(70,1)+2];
    group= [2*ones(10,1); ones(20,1); zeros(70,1)];

    % Generate the scatter matrix
    [H,AX,bigax] = gplotmatrix(X,y,group);

    % Get the new legend texts directly from the plot
    % (takes into account a change in the legend property names in 2016b)
    if verLessThan('matlab','9.1')
        legstring='LegendPeerHandle';
    else
        legstring='LayoutPeers';
    end
    leg = get(getappdata(AX(1,end),legstring),'String');

    % Get the handles of the legend to update
    hLines  = findobj(AX(1,end), 'type', 'line');

    % Change the order of the legend strings, for exaple by sorting
    hLines = sort(hLines);

    % Update the legend and make them clickable
    clickableMultiLegend(hLines, leg{:},'FontSize',14)

%}

%{
    % clickableMultiLegend again with the line objects handles, with changes in the legend text.

    % Here we make a gplotmatrix plot clickable, then we change the labels
    % after a convenient reshape of its handles array: while H is a 3-dimensional
    % array with the third dimension associated to the groups, newH is 2-dimensional 
    % with lines associated to the subplots of the scatterplot and columns
    % associated to the groups. This simplifies the redefinition of the 
    % DisplayName property.

    % Simulate X and y with 3 groups
    X = rand(100,4);
    y = [rand(10,1); rand(20,1)+1; rand(70,1)+2];
    group= [2*ones(10,1); ones(20,1); zeros(70,1)];

    % Generate the scatter matrix
    [H,AX,bigax] = gplotmatrix(X,y,group);

    % make the legend clickable
    clickableMultiLegend('FontSize',14)

    % reshape the line handles array
    hLines  = findobj(AX(1,end), 'type', 'line');
    nleg = numel(hLines);
    newH = reshape(H,numel(H)/nleg,nleg);

    % redefine the legend texts
    for i = 1 : nleg
        set(newH(:,i),'DisplayName',['Redefined group n. ' num2str(i)]);
    end

    % If the legend texts were clickable before the re-definition, they
    % will remain clickable.
%}


%% Beginning of code

drawnow;
currentAxes=gca;

% Set the axes to manual mode for consistent scaling
% axis(currentAxes, 'manual');

if strcmp(currentAxes.Type,'polaraxes')
    thetalim manual
else
    xlim manual
end


% Fix the DisplayName property in case of multiple panels before applying the callback function

if nargin > 0 % ClickableMultiLegend used with arguments

    % Get legend(s) in the figure
    hLeg = findobj(gcf,'tag','legend');
    if numel(hLeg)>1
        hLeg = hLeg(1); % if several panels have a legend, keep just one
    end
    % Ensure to work on the axes handle to which a legend belongs
    if ~isempty(hLeg)
        axes(hLeg.Axes);
    else
        allaxes = gcf().Children;
        if ishghandle(allaxes(1), 'axes')
            %axes(allaxes(1));
            set(gcf, 'CurrentAxes', allaxes(1));
        end
    end

    % if numel(hLeg) == 0 && ischar(varargin{:})
    %     legend('data');
    % end
    % set the legend names chosen by the user
    lgd = legend(varargin{:});
    % set the DisplayName properties accordingly
    fixDisplayName(gcf);

else % ClickableMultiLegend used without arguments

    % set the DisplayName properties
    leg = fixDisplayName(gcf);
    lgd = legend(leg);

end

% Apply the callback for making the legend clickable. A normal click
% toggles the selected group; a double-click isolates that group.
set(lgd, 'ItemHitFcn', @(src, event)togglevisibility( ...
    event.Peer,event.SelectionType,src));

% varargout={lgd};
if nargout > 0
    varargout{1}=lgd;
end

drawnow;

axis manual;

    function togglevisibility(plotHandle,selectionType,legendHandle)

        if strcmpi(selectionType,'open')
            % MATLAB can invoke ItemHitFcn once for the first click and
            % again for the double-click. Undo that first toggle before
            % capturing the state that isolation must later restore.
            pendingKey = 'clickableMultiLegendPendingClick';
            if isappdata(groot,pendingKey)
                pending = getappdata(groot,pendingKey);
                isPendingForLegend = isstruct(pending) && ...
                    isfield(pending,'Name') && isfield(pending,'Time') && ...
                    isfield(pending,'LegendHandle') && ...
                    ishghandle(pending.LegendHandle) && ...
                    isequal(pending.LegendHandle,legendHandle);
                if isPendingForLegend && ...
                        strcmp(pending.Name,plotHandle.DisplayName) && ...
                        toc(pending.Time) <= 1.0
                    restoreGroup(pending);
                end
                rmappdata(groot,pendingKey);
            end
            isolatevisibility(plotHandle,legendHandle);
            return
        end

        % Save this group's state in case this is the first click of a
        % double-click. Ordinary single-click behavior remains unchanged.
        pending = captureGroup(plotHandle.DisplayName);
        toggleSingleVisibility(plotHandle);
        pending.Time = tic;
        pending.LegendHandle = legendHandle;
        setappdata(groot,'clickableMultiLegendPendingClick',pending);
    end

    function toggleSingleVisibility(plotHandle)
        % whichFigs contains the handle(s) of the target figures. When it
        % is set to groot, clickableMultiLegend switches on/off all figures
        % containing objects with the same DisplayName. If it is set to,
        % for example, parentFigs (the ancestor), then clickableMultiLegend
        % switches on/off only the active figure.
        %parentFig = ancestor(plotHandle,'Figure');
        whichFigs  = groot;

        % Toggle the visibility of the plot handle (groot vs parentFig)
        % scatter visibility. 
        allPlots = findall(whichFigs, 'DisplayName',plotHandle.DisplayName);
        % Do not enter here if there is just a bar plot 
        % (possibly created with histFS)
        ax=gca;
        kids=ax.Children;
        types=get(kids,'type');
        if numel(kids) > 1 && sum(strcmp(types,'bar'))==0
            for i = 1:length(allPlots)
                if (allPlots(i).Visible)
                    allPlots(i).Visible = 'off';
                else
                    allPlots(i).Visible = 'on';
                end
            end
        end

        % histogram visibility
        h1 = findall(groot, '-not','Type','Line','-not','Type','Axes','-and','Tag',plotHandle.DisplayName);
        if ~isempty(h1)
            ccur = get(h1(1),'FaceColor');
            %ccur = cell2mat(ccur(1,:));
            if ~isequal(ccur , [1 1 1])
                set(h1, 'UserData',get(h1,'FaceColor'));
                set(h1, 'FaceColor','w', 'EdgeColor','k');

            else
                cori = get(h1(1),'UserData');
                if iscell(cori)
                    cori = cell2mat(cori(1,:));
                end
                set(h1, 'FaceColor',cori, 'EdgeColor','k');
            end
        end

    end

    function isolatevisibility(plotHandle,legendHandle)
        % Keep the pre-isolation visibility so that a second double-click
        % on the isolated entry restores the complete previous state.
        stateKey = 'clickableMultiLegendIsolationState';
        selectedName = plotHandle.DisplayName;

        hasState = isappdata(groot,stateKey);
        if hasState
            state = getappdata(groot,stateKey);
            stateIsCurrent = isstruct(state) && isfield(state,'LegendHandle') && ...
                ishghandle(state.LegendHandle) && isfield(state,'SelectedName') && ...
                isfield(state,'Groups');
            if ~stateIsCurrent
                % Older versions stored the isolation snapshot on groot
                % without associating it with a live legend. Such a
                % snapshot can survive close all and intercept the first
                % double-click in a newly created figure.
                if isstruct(state) && isfield(state,'Groups')
                    restoreVisibility(state);
                end
                rmappdata(groot,stateKey);
                hasState = false;
            else
                sameLegend = isequal(state.LegendHandle,legendHandle);
                peerWasCaptured = isPeerInSnapshot( ...
                    state,selectedName,plotHandle);
                if strcmp(state.SelectedName,selectedName) && peerWasCaptured
                    restoreVisibility(state);
                    rmappdata(groot,stateKey);
                    return
                elseif ~sameLegend || ...
                        (strcmp(state.SelectedName,selectedName) && ...
                        ~peerWasCaptured)
                    % A different or refreshed legend can contain new
                    % graphics objects that were absent from the old
                    % snapshot. Restore the old view and start a fresh
                    % isolation from the current legend.
                    restoreVisibility(state);
                    rmappdata(groot,stateKey);
                    hasState = false;
                end
            end
        end

        if ~hasState
            state = captureVisibility(legendHandle,selectedName);
            setappdata(groot,stateKey,state);
        end

        % Hide every legend group, then show all objects in the selected
        % group. Applying the selected group last also handles any objects
        % that happen to be shared by more than one group.
        for iGroup = 1:numel(state.Groups)
            if ~strcmp(state.Groups(iGroup).Name,selectedName)
                setGroupVisibility(state.Groups(iGroup).Handles,'off');
            end
        end
        selectedHandles = findGroupHandles(selectedName);
        showGroup(selectedHandles);
        state.SelectedName = selectedName;
        setappdata(groot,stateKey,state);
    end

    function tf = isPeerInSnapshot(state,groupName,plotHandle)
        tf = false;
        for iGroup = 1:numel(state.Groups)
            if strcmp(state.Groups(iGroup).Name,groupName)
                handles = state.Groups(iGroup).Handles;
                tf = any(cellfun(@(h)isequal(h,plotHandle),handles));
                return
            end
        end
    end

    function state = captureVisibility(legendHandle,selectedName)
        % Capture objects associated with the current legend labels. Both
        % DisplayName and Tag are used because some histogram graphics are
        % associated with entries through their Tag.
        labels = normalizeLegendLabels(legendHandle.String);
        if ~any(strcmp(labels,selectedName))
            labels{end+1} = selectedName;
        end

        state.SelectedName = selectedName;
        state.LegendHandle = legendHandle;
        state.Groups = struct('Name',{},'Handles',{},'Visible',{}, ...
            'FaceColor',{},'EdgeColor',{},'UserData',{});
        for iLabel = 1:numel(labels)
            state.Groups(iLabel) = captureGroup(labels{iLabel});
        end
    end

    function group = captureGroup(groupName)
        handles = findGroupHandles(groupName);
        group = struct('Name',groupName,'Handles',{handles}, ...
            'Visible',{cell(size(handles))}, ...
            'FaceColor',{cell(size(handles))}, ...
            'EdgeColor',{cell(size(handles))}, ...
            'UserData',{cell(size(handles))});
        for iHandle = 1:numel(handles)
            h = handles{iHandle};
            group.Visible{iHandle} = get(h,'Visible');
            if isprop(h,'FaceColor')
                group.FaceColor{iHandle} = get(h,'FaceColor');
            end
            if isprop(h,'EdgeColor')
                group.EdgeColor{iHandle} = get(h,'EdgeColor');
            end
            if isprop(h,'UserData')
                group.UserData{iHandle} = get(h,'UserData');
            end
        end
    end

    function restoreVisibility(state)
        for iGroup = 1:numel(state.Groups)
            restoreGroup(state.Groups(iGroup));
        end
    end

    function restoreGroup(group)
        handles = group.Handles;
        for iHandle = 1:numel(handles)
            h = handles{iHandle};
            if ishghandle(h)
                set(h,'Visible',group.Visible{iHandle});
                if isprop(h,'FaceColor') && isfield(group,'FaceColor') && ...
                        ~isempty(group.FaceColor{iHandle})
                    set(h,'FaceColor',group.FaceColor{iHandle});
                end
                if isprop(h,'EdgeColor') && isfield(group,'EdgeColor') && ...
                        ~isempty(group.EdgeColor{iHandle})
                    set(h,'EdgeColor',group.EdgeColor{iHandle});
                end
                if isprop(h,'UserData') && isfield(group,'UserData')
                    set(h,'UserData',group.UserData{iHandle});
                end
            end
        end
    end

    function handles = findGroupHandles(groupName)
        % Match the same objects as ordinary clicks, and include tagged
        % histogram objects used by histFS.
        byName = findall(groot,'DisplayName',groupName);
        byTag = findall(groot,'Tag',groupName);
        handles = {};
        candidates = {byName; byTag};
        for iSet = 1:numel(candidates)
            these = candidates{iSet};
            for iHandle = 1:numel(these)
                h = these(iHandle);
                if ishghandle(h) && ~any(cellfun(@(x)isequal(x,h),handles))
                    handles{end+1} = h; %#ok<AGROW>
                end
            end
        end
    end

    function setGroupVisibility(handles,visibility)
        for iHandle = 1:numel(handles)
            if ishghandle(handles{iHandle})
                set(handles{iHandle},'Visible',visibility);
            end
        end
    end

    function showGroup(handles)
        for iHandle = 1:numel(handles)
            h = handles{iHandle};
            if ~ishghandle(h)
                continue
            end
            % histFS hides bars by setting their FaceColor to white and
            % keeping the original color in UserData. Restore that color
            % when the group is explicitly isolated.
            if isprop(h,'FaceColor') && isprop(h,'UserData') && ...
                    isequal(get(h,'FaceColor'),[1 1 1])
                originalColor = get(h,'UserData');
                if isnumeric(originalColor) && numel(originalColor)==3
                    set(h,'FaceColor',originalColor,'EdgeColor','k');
                elseif iscell(originalColor) && ~isempty(originalColor)
                    originalColor = originalColor{1};
                    if isnumeric(originalColor) && numel(originalColor)==3
                        set(h,'FaceColor',originalColor,'EdgeColor','k');
                    end
                end
            end
            set(h,'Visible','on');
        end
    end

    function labels = normalizeLegendLabels(labels)
        if ischar(labels)
            labels = cellstr(labels);
        elseif isstring(labels)
            labels = cellstr(labels(:));
        elseif ~iscell(labels)
            labels = cellstr(string(labels));
        end
        labels = labels(:)';
        for iLabel = 1:numel(labels)
            if isstring(labels{iLabel})
                labels{iLabel} = char(labels{iLabel});
            end
        end
    end

    function out = fixDisplayName(hfig)

        hasPlotMatrixTag = ~isempty(findobj(hfig,'Tag','PlotMatrixBigAx'));
        hLegend = findobj(hfig,'Type','Legend');
        if ~hasPlotMatrixTag || isempty(hLegend)
            out = [];
            return
        end

        % Get the legend labels. Depending on the MATLAB release, String
        % can be a character array, cell array, or string array.
        if numel(hLegend)>1
            hLegend = hLegend(1);
        end
        legendEntries = hLegend.String;
        if ischar(legendEntries)
            legendEntries = cellstr(legendEntries);
        elseif isstring(legendEntries)
            legendEntries = cellstr(legendEntries(:));
        end
        nlegendEntries = numel(legendEntries);

        axesObjects = findobj(hfig,'Type','axes');
        out = [];
        indice = zeros(nlegendEntries,1);
        mappingInitialized = false;

        % Visit each plot-matrix panel. Axes.Children can include graphics
        % placeholders in recent MATLAB releases, so select actual Line
        % objects before reading or assigning DisplayName.
        for i = 1:numel(axesObjects)
            children = axesObjects(i).Children;
            lineChildren = cell(0,1);
            for iChild = 1:numel(children)
                child = children(iChild);
                if isa(child,'matlab.graphics.chart.primitive.Line')
                    lineChildren{end+1,1} = child; %#ok<AGROW>
                end
            end

            if numel(lineChildren)<nlegendEntries
                continue
            end

            % Match the first panel's existing group names to the legend.
            % If a line has no matching name, use its position in the panel.
            if ~mappingInitialized
                for g = 1:nlegendEntries
                    currentName = lineChildren{g}.DisplayName;
                    if isstring(currentName)
                        currentName = char(currentName);
                    end
                    [~,indice(g)] = ismember({currentName},legendEntries);
                    if indice(g)==0
                        indice(g)=g;
                    end
                end
                mappingInitialized = true;
                out = [lineChildren{1:nlegendEntries}];
            end

            % Assign the same DisplayName to each group in every panel.
            for g = 1:nlegendEntries
                lineChildren{g}.DisplayName = legendEntries{indice(g)};
            end
        end

    end
end

%FScategory:UTIGEN

