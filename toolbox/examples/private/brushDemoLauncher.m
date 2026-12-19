function brushDemoLauncher(demoType)
%brushDemoLauncher Responsive launcher shared by FSDA brushing demos.
%
% This helper builds a compact, resizable launcher for the interactive
% brushing examples. The plots remain ordinary MATLAB figures so that the
% existing brushing callbacks continue to work.

cfg = getDemoConfiguration(demoType);
layoutMonitor = [];
layoutBaselineFigures = gobjects(0);
showBrushingResult = false;

% Only one FSDA brushing-demo session can be active at a time. Close the
% previous launcher and the figures it created before opening this one.
closePreviousDemoSession();

app = uifigure('Name',cfg.WindowTitle, ...
    'Tag','demo', ...
    'Position',[100 100 860 560], ...
    'Color',[0.96 0.97 0.98], ...
    'Resize','on', ...
    'Visible','off');
app.DeleteFcn = @launcherDeleted;

mainGrid = uigridlayout(app,[6 1]);
mainGrid.RowHeight = {42,66,24,44,'1x',48};
mainGrid.ColumnWidth = {'1x'};
mainGrid.Padding = [26 24 26 24];
mainGrid.RowSpacing = 10;

titleLabel = uilabel(mainGrid,'Text',cfg.Title, ...
    'FontSize',22,'FontWeight','bold');
titleLabel.Layout.Row = 1;

introLabel = uilabel(mainGrid,'Text',cfg.Intro, ...
    'FontSize',15,'WordWrap','on','VerticalAlignment','top');
introLabel.Layout.Row = 2;

selectionLabel = uilabel(mainGrid,'Text','Choose an example', ...
    'FontSize',14,'FontWeight','bold');
selectionLabel.Layout.Row = 3;

selection = uidropdown(mainGrid,'Items',cfg.Items, ...
    'Value',cfg.Items{1},'FontSize',13);
selection.Layout.Row = 4;

detailsPanel = uipanel(mainGrid,'Title','About this example', ...
    'FontSize',14,'BackgroundColor',[1 1 1]);
detailsPanel.Layout.Row = 5;
detailsPanel.AutoResizeChildren = 'off';
detailsLabel = uilabel(detailsPanel,'Text',cfg.Details{1}, ...
    'FontSize',12,'FontColor',[0.1 0.1 0.1], ...
    'BackgroundColor',[1 1 1], ...
    'WordWrap','on','VerticalAlignment','top', ...
    'Position',[10 3 200 60]);
detailsPanel.SizeChangedFcn = @resizeDetailsPanel;
selection.ValueChangedFcn = @updateDescription;
updateDescription(selection,[]);

buttonGrid = uigridlayout(mainGrid,[1 4]);
buttonGrid.ColumnWidth = {'1x',160,165,135};
buttonGrid.ColumnSpacing = 10;
buttonGrid.Padding = [0 0 0 0];
buttonGrid.Layout.Row = 6;

runButton = uibutton(buttonGrid,'push','Text','Run example', ...
    'FontSize',13,'FontWeight','bold', ...
    'BackgroundColor',[0.05 0.42 0.67], ...
    'FontColor',[1 1 1], ...
    'ButtonPushedFcn',@runSelectedExample);
runButton.Layout.Column = 2;

closePlotsButton = uibutton(buttonGrid,'push', ...
    'Text','Close demo plots','FontSize',12, ...
    'ButtonPushedFcn',@closeDemoPlots);
closePlotsButton.Layout.Column = 3;

closeButton = uibutton(buttonGrid,'push','Text','Close launcher', ...
    'FontSize',12,'ButtonPushedFcn',@(~,~) delete(app));
closeButton.Layout.Column = 4;

% Store only figures created by this launcher, so the close button does not
% affect figures that were already open when the example was run.
app.UserData = {};
storeActiveDemoSession(app,[]);
app.Visible = 'on';
drawnow
resizeDetailsPanel(detailsPanel,[]);

    function updateDescription(src,~)
        showBrushingResult = false;
        detailsPanel.Title = 'About this example';
        selectedValue = char(src.Value);
        selectedIndex = find(strcmp(cfg.Items,selectedValue),1);
        if isempty(selectedIndex)
            detailsLabel.Text = 'Select an example to see its description.';
        else
            detailsLabel.Text = cfg.Details{selectedIndex};
        end
        drawnow
    end

    function resizeDetailsPanel(src,~)
        % Size the description to the panel's drawable area whenever the
        % root grid resizes the panel after the launcher is repositioned.
        if ~isvalid(src) || ~isvalid(detailsLabel)
            return
        end
        innerPosition = src.InnerPosition;
        detailsLabel.Position = [10 3 max(1,innerPosition(3)-20) ...
            max(1,innerPosition(4)-6)];
        selectedIndex = find(strcmp(cfg.Items,selection.Value),1);
        if showBrushingResult
            description = cfg.BrushingResult;
        elseif isempty(selectedIndex)
            description = 'Select an example to see its description.';
        else
            description = cfg.Details{selectedIndex};
        end
        detailsLabel.Text = description;
        drawnow
    end

    function runSelectedExample(~,~)
        selectedIndex = find(strcmp(cfg.Items,selection.Value),1);
        if isempty(selectedIndex)
            return
        end
        updateDescription(selection,[]);

        % Replace the current example's plots so callbacks and standard FSDA
        % figure tags cannot collide with figures from an earlier example.
        stopLayoutMonitor();
        closeTrackedFigures(app.UserData);
        app.UserData = {};
        storeActiveDemoSession(app,[]);

        runButton.Enable = 'off';
        drawnow
        figuresBefore = findall(groot,'Type','figure');
        exampleSucceeded = false;
        try
            feval(cfg.FunctionName,selectedIndex,'interactive');
            exampleSucceeded = true;
            createdFigures = findFiguresCreatedSince(figuresBefore);
        catch ME
            % Keep track of any plots created before the example failed, so
            % the next demo launch can close them as part of this session.
            createdFigures = findFiguresCreatedSince(figuresBefore);
            app.UserData = {createdFigures};
            storeActiveDemoSession(app,createdFigures);
            uialert(app,ME.message,'Example could not be run');
        end
        if ~isempty(createdFigures)
            app.UserData = {createdFigures};
        end
        % Restore the selected description after plotting and brushing have
        % completed, in case graphics callbacks have interrupted the redraw.
        updateDescription(selection,[]);
        storeActiveDemoSession(app,createdFigures);
        if exampleSucceeded
            startBrushingMonitor(figuresBefore);
        end
        if isvalid(runButton)
            runButton.Enable = 'on';
        end
    end

    function closeDemoPlots(~,~)
        stopLayoutMonitor();
        trackedFigures = app.UserData;
        closeTrackedFigures(trackedFigures);
        app.UserData = {};
        storeActiveDemoSession(app,[]);
    end

    function startBrushingMonitor(figuresBeforeRun)
        % Brushing creates the linked yX plot after the user makes a
        % selection. Watch for that plot to show the brushing result.
        stopLayoutMonitor();
        layoutBaselineFigures = figuresBeforeRun;
        layoutMonitor = timer('ExecutionMode','fixedSpacing', ...
            'Period',0.5,'BusyMode','drop', ...
            'TimerFcn',@repositionBrushedPlots);
        start(layoutMonitor);
    end

    function repositionBrushedPlots(~,~)
        if ~isvalid(app)
            stopLayoutMonitor();
            return
        end

        isFANdemo = strcmp(cfg.FunctionName,'brushFANPlot');
        fanFigures = findall(groot,'Type','figure','Tag','pl_fan');
        if isFANdemo && isempty(fanFigures)
            stopLayoutMonitor();
            return
        end

        newFigures = findFiguresCreatedSince(layoutBaselineFigures);
        linkedFigures = gobjects(0);
        hasResidualPlot = false;
        hasYXPlot = false;
        linkedTags = {'pl_resfwd','pl_yX','pl_mdr'};
        for figureIndex=1:numel(newFigures)
            try
                figureTag = get(newFigures(figureIndex),'Tag');
            catch
                continue
            end
            if ~any(strcmp(linkedTags,figureTag))
                continue
            end
            linkedFigures(end+1,1) = newFigures(figureIndex); %#ok<AGROW>
            hasResidualPlot = hasResidualPlot || strcmp(figureTag,'pl_resfwd');
            hasYXPlot = hasYXPlot || strcmp(figureTag,'pl_yX');
        end

        if isempty(linkedFigures)
            return
        end

        % Track figures created by brushing so the launcher's close button
        % and the next brushing session also clean them up.
        for figureIndex=1:numel(linkedFigures)
            figureHandle = linkedFigures(figureIndex);
            alreadyTracked = false;
            for groupIndex=1:numel(app.UserData)
                try
                    alreadyTracked = any(app.UserData{groupIndex} == figureHandle);
                catch
                    alreadyTracked = false;
                end
                if alreadyTracked
                    break
                end
            end
            if ~alreadyTracked
                app.UserData{end+1} = figureHandle;
            end
        end
        storeActiveDemoSession(app,app.UserData);

        if hasYXPlot && ~showBrushingResult
            showBrushingResult = true;
            detailsPanel.Title = 'Brushing result';
            detailsLabel.Text = cfg.BrushingResult;
            drawnow
        end

        if hasYXPlot && (~isFANdemo || hasResidualPlot)
            if isFANdemo
                try
                    position(fanFigures(1));
                catch ME
                    warning('FSDA:brushDemoLauncher:LayoutFailed', ...
                        'Could not reposition the FAN brushing plots: %s',ME.message)
                end
            end
            stopLayoutMonitor();
        end
    end

    function stopLayoutMonitor()
        if ~isempty(layoutMonitor) && isvalid(layoutMonitor)
            stop(layoutMonitor);
            delete(layoutMonitor);
        end
        layoutMonitor = [];
    end

    function launcherDeleted(~,~)
        stopLayoutMonitor();
    end
end

function cfg = getDemoConfiguration(demoType)
% Return display text and example labels for the requested brushing demo.

demoType = upper(char(demoType));
switch demoType
    case 'RES'
        cfg.FunctionName = 'brushForwardScaledResidualMonitoring';
        cfg.WindowTitle = 'Dynamic brushing from residual monitoring';
        cfg.Title = 'Brush the forward-search residual plots';
        cfg.Intro = ['Choose a dataset and run its example. Brush units in the ' ...
            'scaled-residual plot to highlight when they enter the search and ' ...
            'where they appear in the yX plot (the linked scatter plots of the ' ...
            'response y against each predictor in X).'];
        cfg.BrushingResult = ['Units brushed in the forward scaled-residual plot appear ' ...
            'in the yX plot; the minimum-deletion-residual monitoring plot ' ...
            'shows their search-entry steps.'];
        cfg.Items = {'Stars data','Multiple regression','Hawkins data'};
        cfg.Details = {
            'Stars data: inspect forward-search scaled-residual trajectories and brush units to see their search-entry steps and yX positions.'
            'Multiple-regression data: inspect forward-search scaled-residual trajectories and brush units to see their search-entry steps and yX positions.'
            'Hawkins data: inspect forward-search scaled-residual trajectories and brush units to see their search-entry steps and yX positions.'};

    case 'ROB'
        cfg.FunctionName = 'brushRobustResidualIndexPlot';
        cfg.WindowTitle = 'Dynamic brushing from robust residuals';
        cfg.Title = 'Brush the robust residual index plot';
        cfg.Intro = ['Choose a dataset and run its example. Select units in the ' ...
            'robust residual index plot to highlight the same units in the yX ' ...
            'plot (the linked scatter plots of the response y against each ' ...
            'predictor in X).'];
        cfg.BrushingResult = ['Units brushed in the robust residual index plot appear ' ...
            'in the yX plot.'];
        cfg.Items = {'Stars data','Multiple regression','Hawkins data'};
        cfg.Details = {
            'Stars data: robust least-median-of-squares fit. Brush residuals to highlight the corresponding units in the yX plot.'
            'Multiple-regression data: MM regression with 95% efficiency and three predictors. Brush residuals to highlight units in the yX plot.'
            'Hawkins data: S-regression with eight predictors. Brush residuals to highlight the corresponding units in the yX plot.'};

    case 'SBDP'
        cfg.FunctionName = 'brushSRegressionResidualsVsBreakdownPoint';
        cfg.WindowTitle = 'Dynamic brushing from S-regression residual monitoring';
        cfg.Title = 'Brush S-regression residuals as breakdown point varies';
        cfg.Intro = ['Choose a dataset and run its example. Brush residual ' ...
            'trajectories across breakdown-point values to highlight the ' ...
            'corresponding units in the yX plot.'];
        cfg.BrushingResult = ['Units brushed in the S-regression residual ' ...
            'monitoring plot are highlighted in the yX plot.'];
        cfg.Items = {'Stars data','Multiple regression','Hawkins data'};
        cfg.Details = {
            'Stars data: monitor scaled S-regression residuals across breakdown-point values.'
            'Multiple-regression data: monitor scaled S-regression residuals across breakdown-point values.'
            'Hawkins data: monitor scaled S-regression residuals across breakdown-point values.'};

    case 'MMEFF'
        cfg.FunctionName = 'brushMMRegressionResidualsVsEfficiency';
        cfg.WindowTitle = 'Dynamic brushing from MM-regression residual monitoring';
        cfg.Title = 'Brush MM-regression residuals as efficiency varies';
        cfg.Intro = ['Choose a dataset and run its example. Brush residual ' ...
            'trajectories across efficiency values to highlight the ' ...
            'corresponding units in the yX plot.'];
        cfg.BrushingResult = ['Units brushed in the MM-regression residual ' ...
            'monitoring plot are highlighted in the yX plot.'];
        cfg.Items = {'Stars data','Multiple regression','Hawkins data'};
        cfg.Details = {
            'Stars data: monitor scaled MM-regression residuals across efficiency values.'
            'Multiple-regression data: monitor scaled MM-regression residuals across efficiency values.'
            'Hawkins data: monitor scaled MM-regression residuals across efficiency values.'};

    case 'FAN'
        cfg.FunctionName = 'brushFANPlot';
        cfg.WindowTitle = 'Dynamic brushing from a FAN plot';
        cfg.Title = 'Brush the forward-search FAN plot';
        cfg.Intro = ['Choose a dataset and run its example. Brush trajectories ' ...
            'in the FAN plot to highlight the corresponding units in the ' ...
            'residual-monitoring plots and the yX plot (the linked scatter ' ...
            'plots of the response y against each predictor in X).'];
        cfg.BrushingResult = ['Units brushed in the FAN plot are highlighted in the ' ...
            'residual-monitoring plots and in the yX plot.'];
        cfg.Items = {'Wool dataset','Stack loss dataset','Loyalty cards'};
        cfg.Details = {
            'Wool data: inspect the forward-search FAN plot for cycles to failure. Brushing trajectories highlights the corresponding units in the residual-monitoring plots and the yX plot.'
            'Stack-loss data: compare candidate response transformations in the FAN plot. Brushing trajectories links selected units to the residual-monitoring plots and the yX plot.'
            'Loyalty-card data: inspect the FAN plot for sales using visits, age, and family size. Brushing trajectories links selected units to the residual-monitoring plots and the yX plot.'};

    otherwise
        error('FSDA:brushDemoLauncher:UnknownDemo', ...
            'Unknown brushing demo type: %s',demoType)
end
end

function closePreviousDemoSession()
% Close the tracked session, including its launcher and output figures.
sessionKey = 'FSDA_brushDemo_activeSession';
if isappdata(0,sessionKey)
    session = getappdata(0,sessionKey);
    if isfield(session,'Figures')
        closeTrackedFigures(session.Figures);
    end
    if isfield(session,'App') && isgraphics(session.App)
        % The app's local list also covers figures created by earlier
        % versions of this launcher before the shared registry was added.
        try
            closeTrackedFigures(session.App.UserData);
        catch
        end
        delete(session.App);
    end
    rmappdata(0,sessionKey);
end

% Clean up a still-open launcher left by an earlier version of this helper.
% Match the known brushing-demo titles so unrelated FSDA demo windows stay open.
demoTitles = {
    'Dynamic brushing from residual monitoring'
    'Dynamic brushing from robust residuals'
    'Dynamic brushing from S-regression residual monitoring'
    'Dynamic brushing from MM-regression residual monitoring'
    'Dynamic brushing from a FAN plot'
    'Example of robust dynamic brushing starting from the monitoring residuals plot'
    'Example of robust dynamic brushing starting from the index plot of residuals'
    'Example of robust dynamic brushing starting from the FAN plot'};
demoApps = findall(groot,'Type','figure','Tag','demo');
for appIndex=1:numel(demoApps)
    oldApp = demoApps(appIndex);
    try
        oldTitle = get(oldApp,'Name');
    catch
        oldTitle = '';
    end
    if ~any(strcmp(demoTitles,char(oldTitle)))
        continue
    end
    try
        closeTrackedFigures(oldApp.UserData);
    catch
    end
    if isgraphics(oldApp)
        delete(oldApp);
    end
end
end

function storeActiveDemoSession(app,figures)
% Store handles so another brushing launcher can cleanly replace this session.
session = struct('App',app,'Figures',figures);
setappdata(0,'FSDA_brushDemo_activeSession',session);
end

function closeTrackedFigures(figures)
% Delete only valid handles explicitly recorded by a brushing demo.
if isempty(figures)
    return
end
if iscell(figures)
    for cellIndex=1:numel(figures)
        closeTrackedFigures(figures{cellIndex});
    end
    return
end
try
    validFigures = isgraphics(figures);
    if any(validFigures(:))
        delete(figures(validFigures));
    end
catch
    % A stale or partially deleted handle should not prevent a new demo.
end
end

function createdFigures = findFiguresCreatedSince(figuresBefore)
% Return figures created by the current example, excluding the launcher.
figuresAfter = findall(groot,'Type','figure');
isNewFigure = true(size(figuresAfter));
for figureIndex=1:numel(figuresAfter)
    isNewFigure(figureIndex) = ...
        ~any(figuresBefore == figuresAfter(figureIndex));
end
createdFigures = figuresAfter(isNewFigure);
end
