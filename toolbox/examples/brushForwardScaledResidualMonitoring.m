function brushForwardScaledResidualMonitoring(varargin)
%brushForwardScaledResidualMonitoring Brush forward-search scaled residuals.
% This descriptive entry point preserves brushRES as a compatibility alias.
%
% The GUI supports Stars, multiple-regression, and Hawkins data. Brushing
% units in the scaled-residual plot shows when they enter the search and
% highlights their positions in the yX plot.
%
% Syntax:
%   brushForwardScaledResidualMonitoring
%   brushForwardScaledResidualMonitoring(exampleIndex)
%
% See also: brushRES, brushRobustResidualIndexPlot
%
% Required Toolboxes: Statistics and Machine Learning Toolbox
%
% Copyright 2008-2026.
% Written by FSDA team
brushRES(varargin{:});
end

%FScategory:GUI
