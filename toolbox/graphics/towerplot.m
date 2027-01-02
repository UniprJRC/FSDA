function out = towerplot(D, k, varargin)
%towerplot draws the scans of a selection algorithm as a tower of blocks
%
%<a href="matlab: docsearchFS('towerplot')">Link to the help function</a>
%
% A selection algorithm such as quickselectFS finds the $k$-th smallest
% element of an array with a sequence of scans, each on a smaller part of the
% array. towerplot draws one block for each scan, from the bottom to the top.
% The base of the block is the part of the array that is scanned, in its true
% position. The height is the number of comparisons between the data and the
% pivot, divided by $n$. The height of the tower is therefore the cost of the
% selection. A scan of $m$ elements makes $m-1$ comparisons: if the two axes
% have the same scale, the blocks are squares.
% A good selection has a low tower that narrows rapidly. An unlucky pivot
% gives a block almost as wide as the one below. A weighted selection that
% discards only a few elements at a time gives a high column of blocks of the
% same width.
%
%  Required input arguments:
%
%     D :  Input data. Vector or matrix. If D is a vector, one selection is
%          drawn. If D is a matrix, each column is a sample: the towers are
%          those of the sample with the median cost, and a segment on their
%          right joins the quartiles of the cost.
%          Data Types - double
%     k :  Order statistic. Scalar or vector with one element for each column
%          of D. Integers between 1 and the number of rows of D. It is not
%          used, and it can be empty, if option W is given: the order of the
%          percentile is then in option p.
%          Data Types - double
%
%  Optional input arguments:
%
%  method :  Algorithms to draw, one tower for each. Character | cell array of
%            characters. Possible values are:
%            'fixed'    = quickselectFS, with the pivot in position k;
%            'oracle'   = quickselectFS with a guess of the solution, given in
%                         option kiniindex;
%            'fast'     = option fast of quickselectFS: algorithm of Floyd and
%                         Rivest (1975), with the pivot taken from a sample.
%                         The comparisons made in the sample are included;
%            'weighted' = quickselectFSw, with the weights in option W;
%            'guide'    = as 'weighted', without the halving rule (see nguide):
%                         the position is always chosen by the weights.
%            The default is 'fixed' without weights and 'weighted' with
%            weights. The methods without weights and those with weights
%            solve different problems and cannot be mixed in one call: use
%            option h to put them in the same figure.
%                 Example - 'method',{'fixed','oracle','fast'}
%                 Data Types - char | cell
%
% kiniindex: Guess for method 'oracle'. Scalar, or vector with one element for
%            each column of D. Position in D of the element expected to be the
%            solution, as in quickselectFS. The default is the position of the
%            solution, that is the right guess. If 'oracle' appears more than
%            once in option method, kiniindex can be a matrix with one row for
%            each of them.
%                 Example - 'kiniindex',10
%                 Data Types - double
%
%       W :  Weights. Vector or matrix with the size of D. Positive weights
%            for methods 'weighted' and 'guide'.
%                 Example - 'W',rand(n,1)
%                 Data Types - double
%
%       p :  Order of the weighted percentile. Scalar, 0<p<1. The default is
%            0.5, the weighted median.
%                 Example - 'p',0.1
%                 Data Types - double
%
%  nguide :  Halving rule. Scalar. Used by method 'weighted': the weights
%            choose the position of the first nguide selections; if they do
%            not find the solution, the position is then always the middle one
%            of the part of the array that contains it. The scans that follow
%            such a choice have another colour. The default is 7, as in
%            quickselectFSw.
%                 Example - 'nguide',4
%                 Data Types - double
%
%  Labels :  Names of the towers. Cell array of characters. One name for each
%            method. The default is the name of the method.
%                 Example - 'Labels',{'no guess','right guess'}
%                 Data Types - cell
%
%   Color :  Colours of the blocks. Matrix 2-by-3. RGB triplets: the first row
%            is for the blocks, the second for those due to the halving rule.
%                 Example - 'Color',[0.7 0.7 0.7; 1 0 0]
%                 Data Types - double
%
%   plots :  Plot on the screen. Boolean. If false, only the output structure
%            is computed. The default is true.
%                 Example - 'plots',false
%                 Data Types - logical
%
%       h :  Target axes. Axes object. The default is a new figure.
%                 Example - 'h',subplot(1,2,1)
%                 Data Types - axes object
%
%  Output:
%
%    out :  structure array with one element for each method and the following
%           fields:
%
%           out.method = name of the method.
%           out.cost   = comparisons divided by n, one value for each column
%                        of D.
%           out.med    = median cost. If the number of columns is even, it is
%                        the lower of the two central values.
%           out.quart  = first and third quartile of the cost.
%           out.sample = column of D with cost out.med, the one drawn.
%           out.blocks = matrix with one row for each scan of the sample
%                        drawn: first and last position of the part of the
%                        array scanned, and 1 if the scan is due to the
%                        halving rule, 0 otherwise.
%
% More About:
%
%   The scans are those of the C functions of FSDA, repeated here in MATLAB to
%   record them. The times of this function are therefore not those of the
%   selections. In the weighted methods the safeguard for ordered data starts
%   again at each selection, which saves a few comparisons.
%   With method 'fast' some blocks belong to the selection of the pivot in the
%   sample, and are so small that they are often not visible.
%   Blocks with a height below 1/1000 of the figure are not drawn, but they
%   are in out.blocks and in the cost.
%
%   Relatives of this plot are the icicle plot of Kruskal and Landwehr (1983)
%   and the flame graph of Gregg (2016), where blocks are also piled up on
%   their parents. There the height of a block is constant and shows a level;
%   here it is a cost, so that it can be summed.
%
% See also: quickselectFS, quickselectFSw, funnelchart
%
% References:
%
%   Azzini, I., Perrotta, D. and Torti, F. (2023), A practically efficient
%   fixed-pivot selection algorithm and its extensible MATLAB suite,
%   "arXiv, stat.ME, eprint 2302.05705"
%
%   Floyd, R.W. and Rivest, R.L. (1975), Expected time bounds for selection,
%   "Communications of the ACM", Vol. 18, No. 3, pp. 165-172.
%
%   Gregg, B. (2016), The flame graph, "Communications of the ACM", Vol. 59,
%   No. 6, pp. 48-57.
%
%   Kruskal, J.B. and Landwehr, J.M. (1983), Icicle plots: better displays for
%   hierarchical clustering, "The American Statistician", Vol. 37, No. 2,
%   pp. 162-168.
%
% Copyright 2008-2026.
% Written by FSDA team
%
%<a href="matlab: docsearchFS('towerplot')">Link to the help function</a>
%
%$LastChangedDate::                      $: Date of the last commit

% Examples:

%{
    %% towerplot with all default options.
    % The scans made by quickselectFS to find the median of 1001 values.
    rng(1);
    towerplot(randn(1001,1), 501);
%}

%{
    %% Fixed pivot, right guess and algorithm of Floyd and Rivest.
    % Each column of D is a sample. The towers are those of the samples with
    % median cost.
    rng(1);
    D = randn(10001,101);
    out = towerplot(D, 5001, 'method', {'fixed','oracle','fast'}, ...
        'Labels', {'fixed pivot','right guess','Floyd and Rivest'});
    disp([out.med]);
%}

%{
    %% A guess that is slightly wrong.
    % The guess is the element of rank k-10. After the first scan the problem
    % is the search of a small order statistic in half of the array.
    rng(1);
    n = 10001; k = 5001; R = 101;
    D = randn(n,R); [~,pos] = sort(D);
    towerplot(D, k, 'method', {'fixed','oracle'}, 'kiniindex', pos(k-10,:), ...
        'Labels', {'no guess','guess of rank k-10'});
%}

%{
    %% Weighted percentile, where each unit is weighted by its size.
    % Size of the units below which there is 10 per cent of the total. The
    % guess of the next position given by the weights is poor, and the tower is
    % high. The halving rule cuts it.
    rng(1);
    D = exp(2*randn(10000,51));
    towerplot(D, [], 'W', D, 'p', 0.1, 'method', {'guide','weighted'});
%}

%{
    %% Real data: the distances of a Forward Search.
    % Swiss banknotes. At step m of the search the order statistic of rank
    % m+1 of the Mahalanobis distances gives the next subset. The guess is the
    % unit outside the subset with the minimum distance. Each column of D is
    % one step of the search.
    load('swiss_banknotes');
    Y = swiss_banknotes{:,:}; [n,v] = size(Y); m0 = 3*v;
    d = sum(((Y-median(Y))./mad(Y,1)).^2,2); [~,o] = sort(d);
    in = false(n,1); in(o(1:m0)) = true;             % initial subset
    D = zeros(n,n-m0); guess = zeros(1,n-m0);
    for m = m0:n-1
        d = mahalFS(Y, mean(Y(in,:)), cov(Y(in,:)));
        dout = d; dout(in) = Inf;
        [~,guess(m-m0+1)] = min(dout);
        D(:,m-m0+1) = d;
        [~,o] = sort(d); in(:) = false; in(o(1:m+1)) = true;
    end
    out = towerplot(D, m0+1:n, 'method', {'fixed','oracle'}, 'kiniindex', guess, ...
        'Labels', {'no guess','guess of the search'});
    % Steps where the guess is right: one scan is sufficient.
    disp(mean(out(2).cost < 1))
%}

%{
    %% Real data: the distances of the concentration steps of the MCD.
    % Swiss banknotes. Each column of D has the distances from the mean and the
    % covariance matrix of the best half of the units, from 51 random starts.
    load('swiss_banknotes');
    Y = swiss_banknotes{:,:}; [n,v] = size(Y); h = floor((n+v+1)/2);
    rng(1); D = zeros(n,51);
    for r = 1:51
        in = randperm(n, 2*v);
        for step = 1:2
            D(:,r) = mahalFS(Y, mean(Y(in,:)), cov(Y(in,:)));
            [~,o] = sort(D(:,r)); in = o(1:h);
        end
    end
    towerplot(D, h, 'method', {'fixed','fast'});
%}

%{
    %% Real data: a line through the origin in the L1 norm.
    % Fishery data: quantity x and value y of flows of trade. The slope
    % that minimises sum(abs(y-b*x)) is the weighted median of the unit prices
    % y./x, with weights x.
    load('fishery');
    x = fishery{:,1}; y = fishery{:,2}; y = y(x>0); x = x(x>0);
    out = towerplot(y./x, [], 'W', x, 'method', {'guide','weighted'});
    disp(quickselectFSw(y./x, x, 0.5))
%}

%{
    %% Real data: a percentile weighted by the size of the units.
    % Fishery data. Quantity of the flows below which there is 10 per cent of
    % the total quantity.
    load('fishery');
    x = fishery{:,1}; x = x(x>0);
    towerplot(x, [], 'W', x, 'p', 0.1, 'method', {'guide','weighted'});
%}

%{
    % Two panels in the same figure, with option h.
    rng(1);
    D = randn(10000,51);
    figure;
    towerplot(D, 5000, 'method', {'fixed','oracle'}, 'h', subplot(1,2,1));
    towerplot(D, [], 'W', rand(10000,51), 'h', subplot(1,2,2));
%}

%{
    % Only the output structure.
    rng(1);
    out = towerplot(randn(1000,1), 250, 'plots', false);
    disp(out.blocks);
%}

%% Beginning of code

if nargin < 2
    error('FSDA:towerplot:missingInputs','D and k are needed (k can be empty with option W).');
end
if ~isa(D,'double') || isempty(D)
    error('FSDA:towerplot:WrongInput','D must be a vector or a matrix of type double.');
end
if isvector(D), D = D(:); end
[n,R] = size(D);

% default options
Color   = [0.75 0.85 0.96; 0.96 0.60 0.40];
options = struct('method','','kiniindex',[],'W',[],'p',0.5,'nguide',7, ...
    'Labels','','Color',Color,'plots',true,'h','');

% user options
if nargin > 2
    [varargin{:}] = convertStringsToChars(varargin{:});
    UserOptions = varargin(1:2:length(varargin));
    if length(varargin) ~= 2*length(UserOptions)
        error('FSDA:towerplot:WrongInputOpt','Number of supplied options is invalid. Probably values for some parameters are missing.');
    end
    inpchk = isfield(options,UserOptions);
    WrongOptions = UserOptions(inpchk==0);
    if ~isempty(WrongOptions)
        disp(strcat('Non existent user option found->', char(WrongOptions{:})))
        error('FSDA:towerplot:NonExistInputOpt','In total %d non-existent user options found.', length(WrongOptions));
    end
    for i = 1:2:length(varargin)
        options.(varargin{i}) = varargin{i+1};
    end
end
W = options.W; p = options.p; kini = options.kiniindex; method = options.method;

% checks
if isempty(method)
    if isempty(W), method = 'fixed'; else, method = 'weighted'; end
end
method = cellstr(method); nm = numel(method);
simple = ismember(method, {'fixed','oracle','fast'});
if ~all(simple | ismember(method, {'guide','weighted'}))
    error('FSDA:towerplot:WrongInputOpt','method can be ''fixed'', ''oracle'', ''fast'', ''weighted'' or ''guide''.');
end
if any(simple) && ~all(simple)
    error('FSDA:towerplot:WrongInputOpt','Methods with and without weights cannot be mixed in one call.');
end
if all(simple)
    if (numel(k) ~= 1 && numel(k) ~= R) || any(k < 1 | k > n | k ~= round(k))
        error('FSDA:towerplot:WrongInput','k must have one integer between 1 and %d, or one for each column of D.', n);
    end
    if isscalar(k), k = repmat(k,1,R); end
    if ~isempty(kini)
        q = sum(strcmp(method,'oracle'));
        if isscalar(kini), kini = repmat(kini,1,R); end
        if isvector(kini) && numel(kini) == R, kini = repmat(kini(:)',max(q,1),1); end
        if ~isequal(size(kini),[max(q,1) R]) || any(kini(:) < 1 | kini(:) > n | kini(:) ~= round(kini(:)))
            error('FSDA:towerplot:WrongInputOpt','kiniindex must have one position, or one for each column of D, for each oracle.');
        end
    end
else
    if isvector(W), W = W(:); end
    if ~isequal(size(W),[n R]) || any(W(:) <= 0) || ~isscalar(p) || p <= 0 || p >= 1
        error('FSDA:towerplot:WrongInputOpt','W must have the size of D and positive elements, and 0<p<1.');
    end
end
Labels = options.Labels; if isempty(Labels), Labels = method; end
Labels = cellstr(Labels);
if numel(Labels) ~= nm
    error('FSDA:towerplot:WrongInputOpt','Labels must have one name for each method.');
end

% scans of all the samples
oracle = cumsum(strcmp(method,'oracle'));       % row of kiniindex
out = struct('method',method(:)','cost',[],'med',[],'quart',[],'sample',[],'blocks',[]);
for j = 1:nm
    B = cell(1,R); cost = zeros(1,R);
    for r = 1:R
        A = D(:,r);
        switch method{j}
            case 'fixed'
                B{r} = scans_fixed(A,[],k(r),1,n,Inf);
            case 'oracle'
                if isempty(kini)
                    As = sort(A); i = find(A == As(k(r)), 1);
                else
                    i = kini(oracle(j),r);
                end
                t = A(k(r)); A(k(r)) = A(i); A(i) = t;
                B{r} = scans_fixed(A,[],k(r),1,n,Inf);
            case 'fast'
                [~,B{r}] = scans_fast(A,k(r),0);
            case 'guide'
                B{r} = scans_weighted(A,W(:,r),p,Inf);
            case 'weighted'
                B{r} = scans_weighted(A,W(:,r),p,options.nguide);
        end
        cost(r) = sum(B{r}(:,2)-B{r}(:,1))/n;
    end
    [s,i] = sort(cost); m = ceil(R/2);
    out(j).cost   = cost;
    out(j).med    = s(m);
    out(j).quart  = s([ceil(R/4) ceil(3*R/4)]);
    out(j).sample = i(m);
    out(j).blocks = B{i(m)};
end

if ~options.plots, return, end

% plot
h = options.h;
if isempty(h), figure; h = axes; end
hold(h,'on');
step = 1.35;                                   % distance between the towers
top  = max([out.med out.quart]);
Color = options.Color;
for j = 1:nm
    x0 = (j-1)*step;
    b  = out(j).blocks; hb = (b(:,2)-b(:,1))/n; y = [0; cumsum(hb)];
    plot(h,[x0 x0+1],[0 0],'Color',[0.6 0.6 0.6]);
    for a = 0:1
        q = find(b(:,3) == a & hb > top/1000)';
        if isempty(q), continue, end
        X = [b(q,1)-1 b(q,2) b(q,2) b(q,1)-1]'/n + x0;
        Y = [y(q) y(q) y(q+1) y(q+1)]';
        patch(X,Y,Color(a+1,:),'Parent',h,'EdgeColor',0.6*Color(a+1,:));
    end
    xs = x0 + (b(end,1)+b(end,2)-1)/(2*n);
    text(xs, y(end), sprintf('%.1f',out(j).med),'Parent',h,'FontWeight','bold', ...
        'HorizontalAlignment','center','VerticalAlignment','bottom');
    if R > 1                                   % quartiles of the cost
        plot(h,[x0 x0]+1.07,out(j).quart,'-','Color',[0.3 0.3 0.3]);
        plot(h,x0+1.07,out(j).med,'.','Color',[0.3 0.3 0.3],'MarkerSize',12);
    end
end
xlim(h,[-0.1 (nm-1)*step+1.15]); ylim(h,[0 1.12*top]);
if top <= 6, set(h,'DataAspectRatio',[1 1 1]); end        % the blocks are squares
set(h,'XTick',(0:nm-1)*step+0.5,'XTickLabel',Labels,'TickLength',[0 0]);
ylabel(h,'comparisons, divided by n');
hold(h,'off');
end

% -------------------------------------------------------------------------
function [B,A,W] = scans_fixed(A,W,k,left,right,last)
% Scans of quickselectFS: rows with first and last position. If W is not
% empty, the weights move with the data, as in quickselectFSw. last is the
% length of the previous scan.
B = zeros(0,3); position = -1; w = ~isempty(W);
while position ~= k
    if right-left > 7/8*last
        j = left + floor((right-left+1)*mod(0.618034*(left+right),1));
        t = A(j); A(j) = A(k); A(k) = t;
        if w, t = W(j); W(j) = W(k); W(k) = t; end
    end
    last  = right-left;
    B(end+1,:) = [left right 0]; %#ok<AGROW>
    pivot = A(k); A(k) = A(right); A(right) = pivot;
    if w, t = W(k); W(k) = W(right); W(right) = t; end
    position = left;
    for i = left:right
        Ai = A(i); A(i) = A(position); A(position) = Ai;
        if w, t = W(i); W(i) = W(position); W(position) = t; end
        position = position+(Ai<pivot);
    end
    if position < k, left  = position+1;
    else,            right = position-1;
    end
end
end

% -------------------------------------------------------------------------
function B = scans_weighted(A,W,p,nguide)
% Scans of quickselectFSw, with the halving rule if nguide is finite
n = numel(A); k = ceil(n*p); s = sum(W); T = p*s; tol = s*eps*100;
lo = 1; hi = n; L = 0; Wa = s; nsel = 0; acted = 0; B = zeros(0,3);
while true
    [b,A,W] = scans_fixed(A,W,k,lo,hi,Inf);
    b(:,3)  = acted; B = [B; b]; %#ok<AGROW>
    Le = L + sum(W(lo:k-1));
    if Le-T <= tol && T-Le-W(k) <= tol, return, end
    if W(k) < 2*(T-Le)
        Wa = Wa-(Le-L)-W(k); L = Le+W(k); lo = k+1;
    else
        Wa = Le-L; hi = k-1;
    end
    if lo > hi, return, end
    m = hi-lo+1;
    k = min(max(lo + floor((T-L)/Wa*m), lo), hi);
    nsel = nsel+1; acted = 0;
    if nsel >= nguide, k = lo + floor((hi-lo)/2); acted = 1; end
end
end

% -------------------------------------------------------------------------
function [A,B] = scans_fast(A,k,shift)
% Scans of quickselectFSfastmex: pivot from a sample if there are more than 400
% elements, median of three otherwise. shift is the position of A in the array.
left = 1; right = numel(A); B = zeros(0,3); lv = [];
while left < right
    m = right-left+1;
    if m > 400
        s = floor(0.5*exp(2/3*log(m))); step = floor(m/s);
        for i = 0:s-1
            t = A(left+i); A(left+i) = A(left+i*step); A(left+i*step) = t;
        end
        q = (k-left+0.5)/m;
        t = 0.5*sqrt(log(m)*s*q*(1-q)); if q >= 0.5, t = -t; end
        j = min(max(fix(q*s+t),0),s-1);
        [A(left:left+s-1),b] = scans_fast(A(left:left+s-1), j+1, shift+left-1);
        B = [B; b]; ip = left+j; %#ok<AGROW>
    else
        b = left+floor((right-left)/2); a1 = A(left); a2 = A(b); a3 = A(right);
        if a1 < a2
            if a2 < a3, ip = b; elseif a1 < a3, ip = right; else, ip = left; end
        elseif a1 < a3, ip = left;
        elseif a2 < a3, ip = right;
        else,           ip = b;
        end
    end
    B(end+1,:) = [shift+left shift+right 0]; %#ok<AGROW>
    pivot = A(ip); A(ip) = A(right); A(right) = pivot; position = left;
    if ~isempty(lv) && pivot == lv             % repeated values
        for i = left:right
            Ai = A(i); A(i) = A(position); A(position) = Ai;
            position = position+(Ai<=pivot);
        end
        if k < position, return, end
        left = position;
        continue
    end
    for i = left:right-1
        Ai = A(i); A(i) = A(position); A(position) = Ai;
        position = position+(Ai<pivot);
    end
    A(right) = A(position); A(position) = pivot;
    if position == k, return, end
    if position < k, left = position+1; lv = pivot;
    else,            right = position-1;
    end
end
end
%FScategory:VIS-Mult
