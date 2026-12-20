function brushRobustResidualIndexPlot(exampleIndex,executionMode)
%brushRobustResidualIndexPlot Brush units from a robust residual index plot.
%
%<a href="matlab: docsearchFS('brushRobustResidualIndexPlot')">Link to the help page for this function</a>
%
% This function replaces the legacy brushROB entry point, which is retained temporarily for compatibility and is planned for removal in a future release.
% Brushing units in the robust residual index plot highlights their positions in the linked yXplot.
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
%                 Example - brushRobustResidualIndexPlot(1,'interactive')
%                 Data Types - char | string
%
% Output:
%
% None.
%
% See also: brushForwardScaledResidualMonitoring, resindexplot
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
%<a href="matlab: docsearchFS('brushRobustResidualIndexPlot')">Link to the help page for this function</a>
%
%$LastChangedDate::                      $: Date of the last commit
%
% Examples:
%
%{
% Interactive_example
    % Open the GUI or run the first dataset example.
    brushRobustResidualIndexPlot
%}
%
%{
    % Run the first dataset example without interactive brushing.
    brushRobustResidualIndexPlot(1);
%}
%
%% Beginning of code

if nargin > 1
    if ~(ischar(executionMode) || (isstring(executionMode) && isscalar(executionMode))) || ...
            ~strcmpi(executionMode,'interactive')
        error('FSDA:brushRobustResidualIndexPlot:InvalidExecutionMode', ...
            'The optional executionMode must be ''interactive''.')
    end
    brushRobustResidualIndexPlotCallback([],exampleIndex,true);
    return
end

if nargin < 1
    % Use the responsive app-style launcher in R2026b and later. Keep the
    % existing GUI below for earlier MATLAB releases.
    if ~isMATLABReleaseOlderThan("R2026b")
        brushDemoLauncher('ROB');
        return
    end

    % other open demos create problems. Delete them before starting this new one.
    delete(((findobj('type','figure','Tag','demo'))));
    
    figure; % Create the GUI figure and set name of the GUI
    set(gcf,'Name', 'Example of robust dynamic brushing starting from the index plot of residuals', 'NumberTitle', 'off','Tag','demo');
    
    % Create the button group
    h = uibuttongroup('visible','off','Position',[0 0.4 .3 0.6]);

    % Size of the radio buttons
    wid=0.95;
    sx=0.05;
    hei=0.04;
    fontsizebig = 10;
    fontsizesmall = 9;
    fontname = 'Lucida';
    backgroundcolor = 'w';
    
    % examp=which('examples_regression.m');
    % examp1=strrep(examp,'\','\\');
    
    
    % Include on the left the radio buttons
    
    uicontrol('Style','Radio','String','Stars data','Units','normalized',...
        'pos',[sx 0.9 wid hei],'parent',h,'HandleVisibility','off','FontSize',fontsizesmall,'FontName',fontname);
    annotation('textbox',[sx 0.87 0.1 hei],'String','LMS','EdgeColor','none','FontSize',fontsizesmall,'FontName',fontname);
    %
    uicontrol('Style','Radio','String','Multiple regression','Units','normalized',...
        'pos',[sx 0.8 wid hei],'parent',h,'HandleVisibility','off','FontSize',fontsizesmall,'FontName',fontname);
    annotation('textbox',[sx 0.77 0.2 hei],'String','MM with eff=0.95','EdgeColor','none','FontSize',fontsizesmall,'FontName',fontname);
    %
    uicontrol('Style','Radio','String','Hawkins data','Units','normalized',...
        'pos',[sx 0.7 wid hei],'parent',h,'HandleVisibility','off','FontSize',fontsizesmall,'FontName',fontname);
    annotation('textbox',[sx 0.67 0.2 hei],'String','S regression','EdgeColor','none','FontSize',fontsizesmall,'FontName',fontname);
    %
    str = sprintf(['\n'...
        'To explore how dynamic brushing works, select one of the radio buttons on the left. \n\n' ...
        'The index plot of robust residuals will appear automatically. \n\n'...
        'The units associated with the residuals you select in the index plot of robust residuals will also be automatically highlighted in the yXplot. \n\n'...
        'To produce an index plot of robust residuals with your own data, type:\n\n\n' ...
        '        [out]=LXS(y,X); Least median of squares\n' ...
        '        [out]=LXS(y,X,''lms'',0); Least trimmed squares\n' ...
        '        [out]=Sreg(y,X); S estimator\n' ...
        '        [out]=MMreg(y,X); MM estimator\n\n' ...
        '        resindexplot(out); index plot of robust residuals \n\n\n'...
        'See the help files of the above functions for more information '...
        'or see file "example_regression.m"']);
    
    annotation('textbox',[0.3 0 0.7 1],'String',str,'Interpreter','none','FontSize',fontsizebig,'FontName',fontname,'BackgroundColor',backgroundcolor);
    
    
    % Include at the bottom of the GUI two toggle buttons named close and
    % closeall
    uicontrol('Style','Pushbutton','Units','normalized', ...
        'Position',[0.01 0.07 0.17 0.05], ...
        'Callback','close', 'String','Close current GUI');
    uicontrol('Style','Pushbutton','Units','normalized', ...
        'Position',[0.01 0.01 0.28 0.05], ...
        'Callback','cabc', 'String','Close all plots but current GUI');
    
    % Initialize some button group properties.
    set(h,'SelectionChangeFcn',@brushRobustResidualIndexPlotCallback);
    set(h,'SelectedObject',[]);  % No selection
    set(h,'Visible','on'); % Make the object visible
    
    % Add the logo to the GUI
    fsep=filesep;
    strLogo=fileparts(which('addFSDA2path.m'));
    logoPath=[strLogo(1:end-8) fsep 'images' fsep 'logoblue.jpg'];
    imdata = imread(logoPath);
    hA=axes('Position',[0.01 0.15 0.25 0.25],'Layer','top');
    image(imdata,'Parent',hA);
    set(hA,'DataAspectRatio',[1 1 1]);
    axis('off')

else
    brushRobustResidualIndexPlotCallback([],exampleIndex)
end

    function brushRobustResidualIndexPlotCallback(~,eventdata,forceInteractive)
        %% Examples inside GUI to show how interactive brushing works

        if nargin < 3
            forceInteractive=false;
        end

        if forceInteractive
            exampleNames={'Stars data','Multiple regression','Hawkins data'};
            if ~isnumeric(eventdata) || ~isreal(eventdata) || ...
                    ~isscalar(eventdata) || eventdata~=fix(eventdata) || ...
                    eventdata<1 || eventdata>numel(exampleNames)
                error('FSDA:brushRobustResidualIndexPlot:InvalidExampleIndex', ...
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
        
        if InputScalarInteger==1 || strcmp(stringselected,'Stars data')
            starsData=load('stars');
            stars=starsData.stars;
            X=stars{:,1};
            y=stars{:,2};
            [out]=LXS(y,X,'nsamp',0,'yxsave',1);
            
            if InputScalarInteger==0
                databrush=struct;
                databrush.selectionmode='Rect';
                databrush.persist='';
                databrush.Label='off';
                databrush.RemoveLabels='off';
            else
                databrush='';
            end
            resindexplot(out,'databrush',databrush);
            
            
        elseif InputScalarInteger==2 || strcmp(stringselected,'Multiple regression')
            %% Multiple regression data
            multiple_regression=load('multiple_regression.txt');
            y=multiple_regression(:,4);
            X=multiple_regression(:,1:3);
            % LMS using 1000 subsamples
            [out]=MMreg(y,X,'Snsamp',500,'eff',0.95,'yxsave',1);
            
            if InputScalarInteger==0
                % plot residuals using brushing
                databrush=struct;
                databrush.bivarfit='';
                databrush.selectionmode='Rect';
                databrush.persist='';
                databrush.Label='off';
                databrush.RemoveLabels='off';
            else
                databrush='';
            end
            
            resindexplot(out,'databrush',databrush);
            
        elseif InputScalarInteger==3 || InputScalarInteger==4 || ...
                strcmp(stringselected,'Hawkins data') || strcmp(stringselected,'Hawkins')
            %% Hawkins data
            hawkins=load('hawkins.txt');
            y=hawkins(:,9);
            X=hawkins(:,1:8);
            [out]=Sreg(y,X,'nsamp',500,'yxsave',1);
            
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
            
            resindexplot(out,'databrush',databrush);
            
        else
        end
        
        %%         % Now position the plots in particular areas of the screen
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
        
        if ~isempty(plmdr) && ~isempty(plresfwd) && ~isempty(plyX)
            % brushing resindexplot generates a yXplot which is
            % automatically positioned. However, if the mdr plot or the
            % forward plot of residuals are presnt, position of the plots
            % is set as follows.
            set(plresfwd,'Position',[10 scrsz(4)/10  width scrsz(4)/3])
            set(plmdr,'Position',[(width+20) scrsz(4)/10  width scrsz(4)/3])
            set(plyX,'Position',[(2*width+40) scrsz(4)/10  width scrsz(4)/3])
        end
        
    end

stri='Detailed information about the datasets used in this GUI can be found <a href="matlab: docsearchFS(''datasets_reg'')">here</a>';
disp(stri)

end

%FScategory:GUI