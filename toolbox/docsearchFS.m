function docsearchFS(varargin)
%docsearchFS opens inside Help browser html documentation file.
%
%<a href="matlab: docsearchFS('docsearchFS')">Link to the help function</a>
%
%   docsearchFS opens the Help browser and displays the documentation home
%   page of FS.
%
%   docsearchFS('namehtmlhelpfile') searches FSDA documentation page
%   of namehtmlhelpfile inside http://rosa.unipr.it/FSDA
%
%
% Copyright 2008-2025.
% Written by FSDA team
%
%
%<a href="matlab: docsearchFS('docsearchFS')">Link to the help page for this function</a>
%
%$LastChangedDate::                      $: Date of the last commit

% Examples:

%
%{
    % Open main documentation page of FSDA (file index.html)
    docsearchFS
%}
%
%
%{
    % Open html documentation page of FSDA function named LXS
    docsearchFS('LXS')
%}

%% Beginning of code

if nargin <1
    namehtmlhelpfile = deblank(sprintf('%s ', varargin{:}));
elseif nargin == 1
    namehtmlhelpfile = varargin{1};
else
    namehtmlhelpfile = '';
end


if isempty(namehtmlhelpfile)
    onlinePage='https://rosa.unipr.it/FSDA/index.html';
else

    [~,~,ext]=fileparts(namehtmlhelpfile);

    if isempty(ext)
        namehtmlhelpfile=[namehtmlhelpfile '.html'];
    elseif ~strcmp(ext,'.html')
        error('FSDA:docsearchFS','Wrong file extension. Extension must be html')
    end

    onlinePage=['https://rosa.unipr.it/FSDA/' namehtmlhelpfile];


end

web(onlinePage)
end