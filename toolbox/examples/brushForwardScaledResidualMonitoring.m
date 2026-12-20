function brushForwardScaledResidualMonitoring(exampleIndex,executionMode)
%brushForwardScaledResidualMonitoring Brush forward-search scaled residuals.
%
%<a href="matlab: docsearchFS('brushForwardScaledResidualMonitoring')">Link to the help page for this function</a>
%
% This function replaces the legacy brushRES entry point, which is retained temporarily for compatibility and is planned for removal in a future release.
% Brushing units in the scaled-residual plot shows when they enter the search and highlights their positions in the yXplot.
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
%                 Example - brushForwardScaledResidualMonitoring(1,'interactive')
%                 Data Types - char | string
%
% Output:
%
% None.
%
% See also: brushRobustResidualIndexPlot, resfwdplot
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
%<a href="matlab: docsearchFS('brushForwardScaledResidualMonitoring')">Link to the help page for this function</a>
%
%$LastChangedDate::                      $: Date of the last commit
%
% Examples:
%
%{
% Interactive_example
% Open the GUI or run the first dataset example.
brushForwardScaledResidualMonitoring
%}
%
%{
% Run the first dataset example without interactive brushing.
brushForwardScaledResidualMonitoring(1);
%}
%
%% Beginning of code

if nargin > 1
    if ~(ischar(executionMode) || (isstring(executionMode) && isscalar(executionMode))) || ...
            ~strcmpi(executionMode,'interactive')
        error('FSDA:brushForwardScaledResidualMonitoring:InvalidExecutionMode', ...
            'The optional executionMode must be ''interactive''.')
    end
    brushForwardScaledResidualMonitoringCallback([],exampleIndex,true);
    return
end

if nargin < 1
    % Use the responsive app-style launcher in R2026b and later. Keep the
    % existing GUI below for earlier MATLAB releases.
    if ~isMATLABReleaseOlderThan("R2026b")
        brushDemoLauncher('RES');
        return
    end

    % Other open demos create problems. Delete them before starting this new one.
    delete(((findobj('type','figure','Tag','demo'))));
    
    figure; % Create the button group.
    % Set name of the GUI
    set(gcf,'Name', 'Example of robust dynamic brushing starting from the monitoring residuals plot', 'NumberTitle', 'off','Tag','demo');
    h = uibuttongroup('visible','off','Position',[0 0.4 .3 0.6]);
    
    wid=0.95;
    sx=0.05;
    hei=0.05;
    fontsizebig = 10;
    fontsizesmall = 9;
    fontname = 'Lucida';
    backgroundcolor = 'w';
    
    % Include on the left the radio buttons
    uicontrol('Style','Radio','String','Stars data','Units','normalized',...
        'pos',[sx 0.9 wid hei],'parent',h,'HandleVisibility','off','FontSize',fontsizesmall,'FontName',fontname);
    uicontrol('Style','Radio','String','Multiple regression','Units','normalized',...
        'pos',[sx 0.8 wid hei],'parent',h,'HandleVisibility','off','FontSize',fontsizesmall,'FontName',fontname);
    uicontrol('Style','Radio','String','Hawkins data','Units','normalized',...
        'pos',[sx 0.7 wid hei],'parent',h,'HandleVisibility','off','FontSize',fontsizesmall,'FontName',fontname);
    
   
    str = sprintf(['\n'...
        'To explore how dynamic brushing works, select one of the radio buttons on the left. \n\n' ...
        'The monitoring of the residuals plot together with the minimum deletion residual plot will appear automatically. \n\n'...
        'The points associated with the trajectories you select in the plot of scaled residuals will also be automatically highlighted in the plots of minimum deletion residual and in the scatter plot matrix. \n\n'...
        'To monitor the residuals and the minimum deletion residual with your own data, type:\n\n\n' ...
        '        [out]=LXS(y,X); to find a robust initial subset\n' ...
        '        [out]=FSReda(y,X,out.bs);  To run the forward search \n'...
        '        mdrplot(out); To plot the minimum deletion residual  \n'...
        '        resfwdplot(out); To plot the scaled squared residuals \n\n\n'...
        'See the help files of the above functions for more information '...
        'or see file "example_regression.m"']);
    
    
    annotation('textbox',[0.3 0 0.7 1],'String',str,'FontSize',fontsizebig,'FontName',fontname,'BackgroundColor',backgroundcolor,'Interpreter','none');
    
    
    % Include at the bottom of the GUI two toggle buttons named close and
    % closeall
    uicontrol('Style','Pushbutton','Units','normalized', ...
        'Position',[0.01 0.07 0.17 0.05], ...
        'Callback','close', 'String','Close current GUI');
    uicontrol('Style','Pushbutton','Units','normalized', ...
        'Position',[0.01 0.01 0.28 0.05], ...
        'Callback','cabc', 'String','Close all plots but current GUI');
    
    % Initialize some button group properties.
    set(h,'SelectionChangeFcn',@brushForwardScaledResidualMonitoringCallback);
    set(h,'SelectedObject',[]);  % No selection
    
    set(h,'Visible','on'); % Make the object visible
    
    % Add the logo to the GUI
    fsep=filesep;
    strLogo=fileparts(which('addFSDA2path.m'));
    logoPath=[strLogo(1:end-8) fsep 'images' fsep 'logoblue.jpg'];
    imdata = imread(logoPath);
    hA=axes('Position',[0.01 0.15 0.25 0.25],'Layer','top');
    
    image(imdata,'Parent',hA);
    axis('off')
else
    brushForwardScaledResidualMonitoringCallback([],exampleIndex)
end

    function brushForwardScaledResidualMonitoringCallback(~,eventdata,forceInteractive)
        %% Examples inside GUI to show how interactive brushing works

        if nargin < 3
            forceInteractive=false;
        end

        if forceInteractive
            exampleNames={'Stars data','Multiple regression','Hawkins data'};
            if ~isnumeric(eventdata) || ~isreal(eventdata) || ...
                    ~isscalar(eventdata) || eventdata~=fix(eventdata) || ...
                    eventdata<1 || eventdata>numel(exampleNames)
                error('FSDA:brushForwardScaledResidualMonitoring:InvalidExampleIndex', ...
                    'Interactive example index must be an integer from 1 to %d.', ...
                    numel(exampleNames))
            end
            stringselected=exampleNames{double(eventdata)};
            InputScalarInteger=0;
        else
        
        % Before version 2014a eventdata is passed as a struct on the other
        % hand with matlab>=2014a eventdata is passed as 'matlab.ui.eventdata.SelectionChangedData'
        if verLessThan ('matlab','8.4.0')
            
            if isstruct(eventdata)
                % In this case the user has called the function without
                % number (there is interaction) and InputScalarInteger is 0
                stringselected=get(eventdata.NewValue,'String');
                InputScalarInteger=0;
            else
                % In this case the user has called the function with
                % a scalar integer (no interaction) and InputScalarInteger
                % is the number invoked by the user
                stringselected='nostring';
                InputScalarInteger=eventdata;
            end
        else
            
            InputScalarInteger=isa(eventdata,'matlab.ui.eventdata.SelectionChangedData');
            if InputScalarInteger==1
                % In this case the user has called the function without
                % number (there is interaction) and InputScalarInteger is 0
                stringselected=get(eventdata.NewValue,'String');
                InputScalarInteger=0;
            else
                % In this case the user has called the function with
                % a scalar integer (no interaction) and InputScalarInteger
                % is the number invoked by the user
                stringselected='nostring';
                InputScalarInteger=eventdata;
            end
        end
        end
        
        % Set graphical options
        fsiztitl=12; % Font size of title and of the label of the axes
        SizeAxesNum=12; % Font size of the numbers on the axes
        
        if InputScalarInteger==1 || strcmp(stringselected,'Stars data')
            starsData=load('stars');
            stars=starsData.stars;
            X=stars{:,1};
            y=stars{:,2};
            [out]=LXS(y,X,'nsamp',0);
            [out]=FSReda(y,X,out.bs);
            mdrplot(out,'FontSize',fsiztitl,'SizeAxesNum',SizeAxesNum);
            
            standard=struct;
            standard.SizeAxesNum=SizeAxesNum;
            
            if InputScalarInteger==0
                % Plot monitoring of scaled residuals
                databrush=struct;
                databrush.bivarfit='i1';
                databrush.selectionmode='Rect';
                databrush.persist='';
                databrush.Label='on';
                databrush.RemoveLabels='off';
            else
                databrush='';
            end
            cascade;
            resfwdplot(out,'databrush',databrush,'standard',standard);
            
        elseif InputScalarInteger==2 || strcmp(stringselected,'Multiple regression')
            multiple_regression=load('multiple_regression.txt');
            y=multiple_regression(:,4);
            X=multiple_regression(:,1:3);
            % LMS using 1000 subsamples
            [out]=LXS(y,X,'nsamp',1000);
            % Forward Search
            [out]=FSReda(y,X,out.bs);
            out1=out;
            % Create scaled squared residuals
            out1.RES=out.RES.^2;
            % plot minimum deletion residual with personalized options
            mdrplot(out,'ylimy',[1 4.2],'xlimx',[10 60],'FontSize',fsiztitl,'SizeAxesNum',SizeAxesNum,'lwdenv',2);
            
            standard=struct;
            standard.SizeAxesNum=SizeAxesNum;
            if InputScalarInteger==0
                % plot the scaled residuals using brushing
                databrush=struct;
                databrush.bivarfit='';
                databrush.selectionmode='Rect';
                databrush.persist='';
                databrush.Label='on';
                databrush.RemoveLabels='off';
            else
                databrush='';
            end
            cascade;
            resfwdplot(out,'databrush',databrush,'standard',standard);
            
        elseif InputScalarInteger==3 || InputScalarInteger==4 || ...
                strcmp(stringselected,'Hawkins data') || strcmp(stringselected,'Hawkins')
            %% Hawkins data
            hawkins=load('hawkins.txt');
            y=hawkins(:,9);
            X=hawkins(:,1:8);
            [out]=LXS(y,X,'lms',0,'nsamp',2000);
            [out]=FSReda(y,X,out.bs);
            % Plot minimum deletion residual using personalized graphical options
            mdrplot(out,'ylimy',[1 8],'xlimx',[25 128],'FontSize',fsiztitl,'SizeAxesNum',SizeAxesNum,'lwdenv',2);
            out1=out;
            out1.RES=out.RES;
            selcolor={'b'};
            seltyp={'--' '-.' ':'};
            
            standard=struct;
            standard.SizeAxesNum=SizeAxesNum;
            standard.Color=selcolor;
            standard.xlim=[21 128];
            standard.ylim=[-4.5 4.5];
            standard.LineStyle=seltyp;
            
            if InputScalarInteger == 0
                databrush=struct;
                databrush.bivarfit='';
                databrush.selectionmode='Brush';
                databrush.persist='';
                databrush.Label='off';
                databrush.RemoveLabels='off';
            else
                databrush='';
            end
            
            fground=struct;
            fground.fthresh=1.8;
            fground.LineWidth=3;
            fground.LineStyle={'-'};
            
            cascade;
            resfwdplot(out1,'databrush',databrush,'standard',standard,'fground',fground);
            
        else
        end
        
        %% Now position the plots in particular areas of the screen
        
        % Ensure root units are pixels and get the size of the screen
        
        set(0,'Units','pixels')
        scrsz = get(0,'ScreenSize');
        
        % Check which plots are open
        % ScreenSize is a four-element vector: [left, bottom, width, height]:
        width=scrsz(3)/4;
        
        % Check if figure containing mdr is present and get its handle
        plmdr=((findobj('type','figure','Tag','pl_mdr')));
        
        % Check if figure containing residuals is present and get its handle
        plresfwd=((findobj('type','figure','Tag','pl_resfwd')));
        
        % Check if yX plot is present and get its handle
        plyX=((findobj('type','figure','Tag','pl_yX')));
        
        % brushing forward plot of residuals generates a yXplot which is
        % automatically positioned. However, if the mdr plot is also are
        % present, position of the plots is set as follows.
        if ~isempty(plmdr) && ~isempty(plresfwd) && ~isempty(plyX)
            set(plresfwd,'Position',[10 scrsz(4)/10  width scrsz(4)/3])
            set(plmdr,'Position',[(width+20) scrsz(4)/10  width scrsz(4)/3])
            set(plyX,'Position',[(2*width+40) scrsz(4)/10  width scrsz(4)/3])
        end
        
    end



stri='Detailed information about the datasets used in this GUI can be found <a href="matlab: docsearchFS(''datasets_reg'')">here</a>';
disp(stri)

end

%FScategory:GUI