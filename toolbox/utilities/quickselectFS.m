function [kE , varargout] = quickselectFS(A,k,kiniindex,nmex,nsort)
%quickselectFS finds the k-th order statistic
%
%<a href="matlab: docsearchFS('quickselectFS')">Link to the help function</a>
%
% quickselectFS is a linear algorithm equivalent to quickselect (Hoare's
% Find), which computes order statistics with an approach that avoids
% recursion and repeated calls to partitioning functions.
%
% REMARK 1: we also provide the mex counterpart, quickselectFSmex, with the
% same interface; see the last example to understand how it works. 
%
% REMARK 2: with many repeated values the computing time can grow
% quadratically with n. In that case use sort, or quickselectFSw with equal
% weights and option 'ties' set to true.
%
% Required input arguments:
%
%   A:  a set of unique numbers. Vector. Vector containing a set of n
%       (distinct) numbers.
%                 Data Types - double
%   k:  order statistic index. Scalar. An integer between 1 and n indicating 
%       the desired order statistic.
%                 Data Types - double
%
%
% Optional input arguments:
%
%  kiniindex: Index of an element in A. Scalar.
%      The index of an element in A that is supposed to be "close" to the
%      desired k-th order statistic. This information is used to choose the
%      pivot so that the chance to fall into the worst case performance
%      ($O(n^2)$) is minimized and the average case performance is
%      maximized.
%      Example - 'kiniindex',1 
%      Data Types - double
%
%  nmex: sample size from which the mex is used. Scalar.
%      The mex function quickselectFSmex is used when numel(A) >= nmex,
%      the interpreted code otherwise. If the mex file is not available,
%      the interpreted code is always used. The default is 0 (always use
%      the mex, if available); nmex = Inf always uses the interpreted code.
%      For small n the interpreted code can be faster than the mex call:
%      in intensive applications, see the last example to tune nmex on
%      your machine.
%      Arrays that are not double (e.g. single) always use the
%      interpreted code.
%      Example - 'nmex',Inf
%      Data Types - double
%
%  nsort: sample size up to which sort is used. Scalar.
%      When numel(A) <= nsort, the order statistic is found by sorting A,
%      which is faster for small samples. The default is 0 (never sort).
%      The output Asor is then fully sorted.
%      Example - 'nsort',100
%      Data Types - double
%
% Output:
%
% kE : k-th order statistic. Scalar. Element in A that is larger than
% exactly k - 1 other elements of A.
%
% Optional Output:
%    
%    Asor   : Partially sorted vector. Vector. Elements of input vector 
%             A(1:k) are sorted in ascending order. Remark: this option
%             implies the application of a sorting algorithm on part of the
%             array, with obvious implications on performance.
%
% See also:  FSMmmd
%
% References:
%
% Azzini, I., Perrotta, D. and Torti, F. (2023), ﻿A practically efficient
% fixed-pivot selection algorithm and its extensible MATLAB suite, rev2,
% "arXiv, stat.ME, eprint 2302.05705"
%
% Riani, M., Perrotta, D. and Cerioli, A. (2015), The Forward Search for
% Very Large Datasets, "Journal of Statistical Software"
%
% Copyright 2008-2025.
% Written by FSDA team
%
%
%<a href="matlab: docsearchFS('quickselectFS')">Link to the help page for this function</a>
%
%$LastChangedDate::                      $: Date of the last commit

% Examples:
%
%{
    %% quickselectFS with all default options.
    n=200;
    Y=randn(n,1);
    k=10;
    [out]=quickselectFS(Y,k);
    % Check the result
    sorY=sort(Y);
    disp([out,sorY(k)])
%}

%{
    %% quickselectFS with kiniindex supplied.
    n=200;
    Y=randn(n,1);
    k=10;
    % kiniindex is supplied 
    [out]=quickselectFS(Y,k,20);
    % Check the result
    sorY=sort(Y);
    disp([out,sorY(k)])
%}

%{
    %% quickselectFS with two output arguments.
    n=10;
    Y=randn(n,1);
    k=3;
    % kiniindex is supplied 
    [out,Ysor]=quickselectFS(Y,k);
    % Check the result
    disp([Y, Ysor])
%}

%{
    %% quickselectFS: worst case scenario: see circshift.
    n=10;
    Y=1:n;
    Y = circshift(Y,-1);
    k=n;
    out=quickselectFS(Y,k);
    disp(out);
%}

%{
    % Use the mex function quickselectFSmex.
    % The mex function has the same interface as quickselectFS: k is the
    % natural index of the order statistic (from 1 to n) and kiniindex is
    % optional. By default Y is passed by value: the function works on an
    % internal copy, so Y is not changed. The optional fourth argument
    % inplace=1 makes the function work directly on Y, which is faster for
    % very large arrays but reorders Y (and any variable sharing its data).
    % REMARK: for speed, the mex function does not check its inputs.

    n = 1000;
    Y = randn(n,1);
    k = 100;

    k_star     = quickselectFS(Y,k);
    k_star_mex = aux.quickselectFSmex(Y,k);          % Y is not changed
    disp(['this is k_star      = ' num2str(k_star)]);
    disp(['this is k_star_mex  = ' num2str(k_star_mex)]);

    % with the oracular index kiniindex
    k_star_mex_kini = aux.quickselectFSmex(Y,k,k);

    % in place: Y is reordered, so that Y(k) is the k-th order statistic
    k_star_inplace = aux.quickselectFSmex(Y,k,k,1);
    disp(['this is Y(k) after the in-place call = ' num2str(Y(k))]);
%}

%{
    %% Tune nmex and nsort for your machine.
    % With small samples the overhead of the mex call may exceed its gain,
    % and the interpreted code (or sort) can be faster. The difference is
    % negligible in typical use, but in simulations or intensive
    % applications it is worth choosing nmex and nsort for the machine.
    nvec = round(10.^(1:0.25:4));
    T = zeros(numel(nvec),3);           % sort, mex, interpreted
    for i = 1:numel(nvec)
        n = nvec(i); k = ceil(n/2); A = rand(n,1);
        r = max(20, round(1e6/n));      % repetitions
        t = tic; for j=1:r, quickselectFS(A,k,k,0,Inf); end; T(i,1) = toc(t)/r;
        t = tic; for j=1:r, quickselectFS(A,k,k,0,0);   end; T(i,2) = toc(t)/r;
        t = tic; for j=1:r, quickselectFS(A,k,k,Inf,0); end; T(i,3) = toc(t)/r;
    end
    loglog(nvec, 1e6*T, '-o'); grid on;
    xlabel('n'); ylabel('time per call (\mus)');
    legend('sort','mex','interpreted','Location','northwest');
    % Choose nmex where the mex line crosses the interpreted one, e.g.
    % nmex = 500, and call quickselectFS(A,k,[],nmex).
%}

%% Beginning of code

n = numel(A);
if nargin<3 || isempty(kiniindex), kiniindex = k; end
if nargin<4, nmex  = 0; end
if nargin<5, nsort = 0; end

% Small samples: sort.
if n <= nsort
    A  = sort(A);
    kE = A(k);
    varargout{1} = A;
    return
end

% Check only once per MATLAB session whether the mex file exists.
persistent mexOK
if isempty(mexOK)
    mexOK = ~isempty(which('aux.quickselectFSmex'));
end

% Mex: A is passed by value, its reordered copy is returned in A.
if mexOK && n >= nmex && isa(A,'double')
    [kE, A] = aux.quickselectFSmex(A,k,kiniindex);
    if nargout == 2
        A(1:k-1) = sort(A(1:k-1));
        varargout{1} = A;
    end
    return
end

% Interpreted code.
% Initialise the two sentinels
left    = 1;
right   = n;
 
% if we know that element in position kiniindex is "close" to the desired order
% statistic k, than swap A(k) and A(kiniindex) (no effect if kiniindex = k).
Ak    = A(k);
A(k)  = A(kiniindex);
A(kiniindex) = Ak;
    
% pivot is chosen at fixed position k. 
pivotIndex = k;

% The original loop was:
% while ((left < right) && (position ~= k)) 
% The (left < right) condition reduces the number of iterations, but the
% gain is not compensated by the cost of the additional check. Therefore,
% we just check that position ~= k.
position = -999;
while (position ~= k)
    
    % Swap the right sentinel with the pivot
    pivot    = A(pivotIndex);
    A(k)     = A(right);
    A(right) = pivot;
    
    position = left;
    for i = left:right
        if(A(i)<pivot)
            % Swap A(i) with A(position)
            % A([i,position])=A([position,i]) is more elegant but slower
            Ai          = A(i);
            A(i)        = A(position);
            A(position) = Ai;
            
            position=position+1;
        end
    end
    
    % Swap A(right) with A(position)
    A(right)    = A(position);
    A(position) = pivot;
    
    if  position < k
        left  = position + 1;
    else % --> 'elseif pos > k' as pos == k cannot occur (see 'while')
        right = position - 1;
    end
    
end

kE=A(k);

if nargout == 2
    A(1:k-1) = sort(A(1:k-1));
    varargout{1} = A;
end

end
%FScategory:UTIGEN
