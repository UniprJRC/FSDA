function [kD , kW , kstar, varargout]  = quickselectFSnw(D,W,p,nmex,nsort,kiniindex,ties,wirth,fast)
% quickselectFSnw extends quickselectFSw to negative weights
%
%<a href="matlab: docsearchFS('quickselectFSnw')">Link to the help function</a>
%
% quickselectFSnw introduces the approach of Arce (1998) in quickselectFSw,
% to cope with possible negative weights in array W. The input/output
% arguments are the same of quickselectFSw. If the weights are all
% positive, the overhead for the extra checks required by Arce (1998) is
% almost negligible, especially when the sample size is large (~10^6).   
% REMARK: the interpreted code and the mex, quickselectFSnwmex, use different
% scans, and either of two valid solutions may be returned: see 'Choices
% made in this function' in the section More About.
%
%  Required input arguments:
%
%   D: Input data. Vector. A vector containing a set of $n$ data elements.
%      Data Types - double
%
%   W: Weights.  Vector. The vector contains a set of $n$ arbitrary weights.
%      Data Types - double
%
% Optional input arguments:
%
%   p: 100pth percentile ($0<p<1$). Scalar. A number between 0 and 1
%      indicating the fraction of total weights that should be considered
%      in partitioning the associated input data. Default is p=0.5, leading
%      to the weighted median.
%      Example - p,0.2
%      Data Types - double
%
%  nmex: sample size from which the mex is used. Scalar.
%      The mex function quickselectFSnwmex is used when numel(D) >= nmex,
%      the interpreted code otherwise. If the mex file is not available,
%      the interpreted code is always used. The default is 0 (always use
%      the mex, if available); nmex = Inf always uses the interpreted code.
%      For small n the interpreted code can be faster than the mex call:
%      in intensive applications, see the last example to tune nmex on
%      your machine.
%      If D or W are not double (e.g. single), the interpreted code is
%      always used.
%      Example - 'nmex',Inf
%      Data Types - double
%
%  nsort: sample size up to which sort is used. Scalar.
%      When numel(D) <= nsort, the weighted order statistic is found by
%      sorting D, which is faster for small samples. The default is 0
%      (never sort). The output Ds is then fully sorted. If more than one
%      element satisfies the weighted order statistic conditions, sort
%      returns the first one, which may differ from the one found by the
%      quickselect approach.
%      Example - 'nsort',100
%      Data Types - double
%
%  kiniindex: oracle. Scalar. Position in D of an element expected to be
%      close to the solution: the first partition uses D(kiniindex) as
%      pivot, as kiniindex in quickselectFS. When the guess is good, the
%      first pass already leaves a short window. The default, [], uses the
%      element in position ceil(n*p). Inside the simplex, a natural choice
%      is the element closest to the step of the previous iteration.
%      Example - 10
%      Data Types - double
%
%  ties: tied data. Boolean. If true, the weighted order statistic is found
%      with the mex function quickselectFSnw3waysmex, which partitions the
%      array in three parts (smaller, equal, larger) and moves together all
%      the elements equal to the pivot. The default is false: the elements equal
%      to the pivot are moved one at a time, and the time can grow
%      quadratically when many elements of D are equal. The function does
%      not detect ties: the user has to set the option. As a rule of thumb,
%      it is useful from n of some thousands if D has few distinct values
%      (say, less than 100), and from n of about 10^5 if D contains data
%      rounded to two decimals. Without ties kD, kW and kstar are the same as
%      with ties=false, but the elements of the optional output on the two
%      sides of kstar can be in a different order, and the default is faster.
%      The other options have the same role as with ties=false:
%      - nsort: when numel(D) <= nsort, sort is used, whatever ties is.
%      - nmex: the mex is used when numel(D) >= nmex. Otherwise, or if the
%        mex file is not available, or if D or W are not double, sort is
%        used in place of the interpreted code, because its time does not
%        depend on the ties. Therefore nmex = Inf always uses sort.
%      - kiniindex: used by the mex as first pivot, ignored by sort.
%      With tied data the solution is equally valid, but with respect to
%      ties=false:
%      - kW and kstar can refer to another of the elements equal to kD;
%      - kD can change only if the weight up to an element is exactly 100*p
%        per cent of the total: that element and the next one then both
%        satisfy the definition of weighted order statistic.
%      - the ties are those of the "W-signed" data sign(W).*D: if they come
%        from elements with different signs, kD and kW can both have the
%        opposite sign, while sign(kW)*kD is the same.
%      Example - true
%      Data Types - logical
%
%  wirth: selection of Wirth. Boolean. If true, the weighted order statistic
%      is found with the mex function quickselectFSnwWirthmex, where the
%      selection of Wirth (1976) takes the place of quickselectFS. The
%      default is false. The scheme is the same: the pivot is the element
%      in position k, the weights are checked when k is in place, and the
%      new k is guessed from the weights. The selection of Wirth scans the
%      data from the two ends and stops on the elements equal to the pivot:
%      ties do not slow it down. Without ties it can be faster or slower than
%      the default, depending on the computer, on numel(D) and on the data.
%      If wirth is true, ties is ignored.
%      The other options, and what happens if the mex file is not available
%      (sort), are as for ties. With wirth=true kW and kstar can refer to
%      another of the elements equal to kD, and kD can change only if the
%      weight up to an element is exactly 100*p per cent of the total, as
%      explained for ties. Also without ties, the elements of the optional
%      output on the two sides of kstar can be in a different order.
%      Example - true
%      Data Types - logical
%
%  fast: pivot from a sample. Boolean. If true, the mex function
%      quickselectFSnwfastmex is used: in windows with more than 400 elements
%      the pivot is a weighted quantile of a small sample, in place of the
%      element in position k. This is the idea of Floyd and Rivest (1975),
%      extended to weights; see also Rauh and Arce (2012). It is faster on
%      large unsorted arrays and is not slowed down by ties. It is another
%      algorithm, not quickselectFSnw, and it is available only as mex: fast is
%      ignored when the mex is not used (see nmex and nsort) or is not
%      available. If fast is true, ties and wirth are ignored. The
%      solution is equally valid: kW and kstar can refer to another of the
%      elements equal to kD, and kD can change only if two values satisfy
%      the definition, as explained for ties. Default is false.
%      Example - true
%      Data Types - logical
%
% Output:
%
% kD    : weighted order statistic in D. Scalar. Element kstar in vector D
%         ($D(k^{*})$), for which we have $\sum_{i=1}^{k^{*}-1} w_i<=p$
%         and $\sum_{j=k^{*}+1}^{n} w_j<=1-p$.
%
% kW    : weight associated to kD. Scalar. Element kstar in vector W. The
%         weight partition around kW is optimal in the sense that the sum
%         of the weights on its left is as close as possible to $p$ and
%         those on its right account for the remaining $1-p$.
%
% kstar : the index of kD in D and of kW in W. Scalar. It is the position
%         of the weighted order statistic in the internal data and weight 
%         vectors, that is $D(k^{*})$ and $W(k^{*})$.
%
%
% Optional Output:
%
%   Ds  : Output vector. Array. At the and of the computation the vector
%         [D(:) , W(:)] is appropriately partitioned around kstar. It is
%         returned ordered in the interval (1:kstar-1,:). Remark: this
%         operation sorts only part of the array, but it can still slow
%         down the algorithm.
%
% More About:
%
% Choices made in this function:
% - The scan. The mex uses the scan of quickselectFS, which exchanges all the
%   elements without an 'if' and is faster. The interpreted code keeps the
%   scan with the 'if' of the first version: here the rows of D are exchanged,
%   and in our tests on two computers the scan without 'if' was slower in most
%   cases when interpreted by MATLAB.
% - Two valid solutions. If the weight up to an element is exactly 100*p per
%   cent of the total, that element and the next one both satisfy the
%   definition of weighted order statistic, and either of them may be
%   returned. The interpreted code and the mex can return different ones, and
%   their reordered arrays can be different.
% - Nearly sorted data. The mex has the protection described in REMARK 3 of
%   quickselectFS. The interpreted code does not have it, and its time can
%   grow quadratically with n on nearly sorted data.
% - Halving rule. The new k is guessed from the weights, supposing that they
%   are similar on the two sides of the solution. If they are not, as when
%   each element is weighted by its own size, a guess can discard only a few
%   elements. After 7 selections that have not found the solution, k is
%   therefore the middle position of the window, as in Croux and Rousseeuw
%   (1992), and each selection discards at least half of it. With data in
%   random order the expected number of comparisons is then linear in n for
%   any weights. The rule is a safeguard: usually fewer than 7 selections are
%   enough. Similar safeguards are known for other algorithms (Musser, 1997).
%   It is not used by options ties, wirth and fast.
% - Simplicity. Longer versions, which check the weights after each scan and
%   collect the repeated values, were faster as mex and often also when
%   interpreted. They were left out in the name of simplicity, in the spirit
%   of Azzini, Perrotta and Torti (2023). Options ties, wirth and fast are available, as mex, when
%   the time is critical.
%
% The approach by Arce (1998) consists in the application of a standard
% algorithm for the weighted median to a data vector consisting in the
% "W-signed" observations (sign(W) .* D) weighted by the absolute values of
% the original weights (abs(W)). Therefore, in principle, it is possible to
% use quickselectFSw after the simple transformation of the input arrays;
% then, the weighted median position in the original arrays is the same of
% the one found by quickselectFSw on the transformed ones (the arguments in
% MATLAB are passed by value, therefore the input arrays do not change).
% This is shown in the examples below. 
% 
% Function quickselectFSnw follows a more elegant approach: it introduces a
% boolean array representing the sign of the original weights and uses a
% cmputationally efficient way to keep track of their position during the
% swaps (it uses the 'xor' operator to check if the weights to swap have
% different sign, and the 'not' to emulate a swap).
%
% Given that, in general, the potential presence of negative weights
% depends on the applicaation and is therefore known in advance, we decided
% to embed the new general approach in a copy of quickselectFSw to not
% introduce in the original function operations that may slow down
% computation in the standard positive weights case.
%
% As for quickselectFSw, we also provide the mex counterpart starting from
% code written in FORTRAN in collaboration with Ian Barrodale. The mex file
% is quickselectFSnwmex and has the same interface:
% [kD, kW, kstar] = quickselectFSnwmex(D,W,p). D and W are passed by value
% (not changed); the optional fourth argument inplace=1 makes the function
% work directly on D and W. For speed, the mex function only checks what
% avoids crashes: D and W must be double arrays of the same length, and
% 0 < p <= 1.
%
% The weighted order statistic of the transformed data is computed as in
% quickselectFSw (see its help): the Bleich and Overton (1983) conditions
% are checked after each call of the core part of quickselectFS, and the
% part of the array that cannot contain the solution is discarded before
% applying quickselectFS again on the remaining window, with a new k
% guessed from the weights or, after 7 selections, in the middle.
%
% See also: quickselectFSw, quickselectFS
%
% References:
%
%   Arce, G.R. (1998), A general weighted median filter structure admitting
%   negative weights, "IEEE Transactions on Signal Processing, doi:
%   10.1109/78.735296", vol. 46, no. 12, pp. 3195-3205.
%
%   Arce, G.R. (2002), Recursive Weighted Median Filters Admitting Negative
%   Weights and Their Optimization, IEEE Transactions on Signal Processing,
%   Vol. 48, No. 3, pp. 768-779.
%
%   Bleich, C. and Overton, M.L. (1983), A linear-time algorithm for the
%   weighted median problem. Technical Report 75, New York University,
%   Courant Institute of Mathematical Sciences.
%
%   Gurwitz, C. (1990), Weighted median algorithms for L1 approximation,
%   "BIT Numerical Mathematics", Vol. 30, pp. 301-310.
%
%   Croux, C. and Rousseeuw, P.J. (1992), Time-efficient algorithms for two
%   highly robust estimators of scale, "Computational Statistics", Vol. 1,
%   Physica-Verlag, pp. 411-428.
%
%   Musser, D.R. (1997), Introspective sorting and selection algorithms,
%   "Software: Practice and Experience", Vol. 27, No. 8, pp. 983-993.
%
%   Floyd, R.W. and Rivest, R.L. (1975), Expected time bounds for selection,
%   "Communications of the ACM", Vol. 18, No. 3, pp. 165-172.
%
%   Rauh, A. and Arce, G.R. (2012), Optimal pivot selection in fast weighted
%   median search, "IEEE Transactions on Signal Processing", Vol. 60, No. 8.
%
%   Wirth, N. (1976), "Algorithms + Data Structures = Programs",
%   Prentice-Hall.
%
%   Azzini, I., Perrotta, D. and Torti, F. (2023), ﻿A practically efficient
%   fixed-pivot selection algorithm and its extensible MATLAB suite,
%   "arXiv, stat.ME, eprint 2302.05705"
%
% Copyright 2008-2023.
% Written by FSDA team
%
%
%<a href="matlab: docsearchFS('quickselectFSnw')">Link to the help function</a>
%
%$LastChangedDate::                      $: Date of the last commit

% Examples:

%{
    %% quickselectFSnw: basic call with the Ian dataset (negative weights).
    % This dataset, provided by Ian Barrodale, contains both positive and
    % negative weights. The function returns the weighted order statistic
    % together with its associated weight. The optional fourth output
    % contains the rearranged [D, W] matrix partitioned around kstar.
    p    = 0.5;
    X    = [-0.3 ; 0.1; 2.1 ; 0.3; 0.233333333; 0.366666667; 0.1; 0.3; -0.871428571; -0.85 ];
    W    = [-0.25; 0.5; 0.25; 0.5; 0.75; 0.75; 1.25; 1.5; -1.75; -2 ];

    [swm, swwm, kstar, XWS] = quickselectFSnw(X, W, p);
    fprintf('Weighted median  : %.6f\n', swm);
    fprintf('Associated weight: %.6f\n', swwm);
    fprintf('Position kstar   : %d\n',   kstar);
    % Verify: element in X equal to swm (with original sign)
    rows_in_X = find(X == swm);
    fprintf('Matches in X     : %d\n', numel(rows_in_X));
%}


%{
    %% quickselectFSnw with negative weights. 
    %
    % Execution with separate calls. The example is taken from Arce (1998).
    
    p    = 0.5;
    A    = [-2 2 -1 3 6];
    W    = [0.1 0.2 0.3 -0.2 0.1];
    
    % Arce(1998) step 1a: take the sign of weights
    sW   = sign(W);
    % Arce(1998) step 1b: take the absolute value of the weights
    absW = abs(W);
    % Arce(1998) step 1c: take the "W-signed" observations 
    sWA  = sW .* A;

    % Arce(1998) step 2: compute the weighted median of sWA with weights absW 
    [swm, swwm , kstar] = quickselectFSw(sWA,absW,p);

    % Step 3: retrieve the weighted median and corresponding weight
    %         with the right original sign
    %   3a: index of weighted median and corrisponding weight 
    kstar_AW = find(sWA==swm & absW==swwm);
    %   3b: final weighted median, with the initial sign 
    wm       = sW(kstar_AW) * swm;
    %   3c: the weight of the weighted median, with the initial sign
    wwm      = W(kstar_AW);

    % Same result obtained with quickselectFSnw

    [swm1, swwm1 , kstar1] = quickselectFSnw(A,W,p);

%}

%{
    %% quickselectFSnw with negative weights: even sample from Arce (2002).
    % This example uses an even-length sample from Arce (2002). When the
    % sample size is even, the weighted median can be taken as the mean of
    % the two central weighted order statistics (p=0.5- and p=0.5+). The
    % direct call to quickselectFSnw is compared with the manual Arce
    % (1998) approach using quickselectFSw on the sign-transformed data.
    p    = 0.5;
    A    = [-2 2 -1 3 6 8];
    W    = [0.2 0.4 0.6 -0.4 0.2 0.2];

    % Arce (1998) manual approach
    sW   = sign(W);
    absW = abs(W);
    sWA  = sW .* A;
    [swm, swwm, kstar]  = quickselectFSw(sWA, absW, p);
    kstar_AW = find(sWA == swm & absW == swwm);
    wm       = sW(kstar_AW) * swm;
    wwm      = W(kstar_AW);

    % Direct call with quickselectFSnw
    [swm1, swwm1, kstar1] = quickselectFSnw(A, W, p);

    fprintf('Arce manual approach : wm = %.4f,  wwm = %.4f\n', wm, wwm);
    fprintf('quickselectFSnw      : wm = %.4f,  wwm = %.4f\n', swm1, swwm1);
    fprintf('Results agree: %d\n', wm == swm1 && wwm == swwm1);
%}


%{
    %% Effect of nsort: fast path for small samples using sort.
    % When numel(D) <= nsort the algorithm sorts the sign-transformed data
    % (sign(W).*D with weights abs(W)) instead of using quickselect. For
    % small n the sort path is faster and also returns the array fully
    % ordered in the optional fourth output. Here we verify that both
    % paths produce the same weighted order statistic.
    p  = 0.5;
    X  = [-0.3; 0.1; 2.1; 0.3; 0.233; 0.367; 0.1; 0.3; -0.871; -0.85];
    W  = [-0.25; 0.5; 0.25; 0.5; 0.75; 0.75; 1.25; 1.5; -1.75; -2.0];
    n  = numel(X);

    % Default quickselect path
    [kD_qs, kW_qs, kstar_qs] = quickselectFSnw(X, W, p);

    % Sort path: nsort >= n forces sorting
    [kD_s, kW_s, kstar_s, XWS] = quickselectFSnw(X, W, p, Inf, n);

    fprintf('quickselect path : kD = %.6f\n', kD_qs);
    fprintf('sort path        : kD = %.6f\n', kD_s);
    fprintf('Results agree    : %d\n', kD_qs == kD_s);
    % XWS(:,1) is fully sorted (in the sign-transformed space) when nsort active
    fprintf('Fourth output provided: %d\n', ~isempty(XWS));
%}

%{
    %% Oracle via kiniindex: supplying a good initial pivot.
    % The optional argument kiniindex specifies the index (in D) of the
    % element to use as the first pivot, overriding the default
    % ceil(n*p). When the guess is close to the true weighted order
    % statistic, the internal quickselect loop converges in fewer passes.
    % A natural oracle arises in iterative algorithms where the solution
    % from the previous iteration is a reliable starting point. Here we
    % verify that any kiniindex value produces the same result as the
    % default call, and illustrate the calling convention.
    rng(7);
    n = 200;
    D = randn(n, 1);
    W = randn(n, 1);   % mixture of positive and negative weights
    p = 0.4;

    % Default call
    [kD_def, kW_def, kstar_def] = quickselectFSnw(D, W, p);

    % Oracle: use the position of the true answer as kiniindex
    % (in practice this would be an educated guess from a previous step).
    % Note that kstar_def cannot be used, because it is a position in the
    % reordered array, not in D.
    kini = find(D == kD_def & W == kW_def, 1);
    [kD_ora, kW_ora, kstar_ora] = quickselectFSnw(D, W, p, Inf, 0, kini);

    fprintf('Default call : kD = %.6f,  kstar = %d\n', kD_def, kstar_def);
    fprintf('Oracle call  : kD = %.6f,  kstar = %d\n', kD_ora, kstar_ora);
    fprintf('Results agree: %d\n', kD_def == kD_ora);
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
        n = nvec(i); D = rand(n,1); W = randn(n,1);
        r = max(20, round(1e6/n));      % repetitions
        t = tic; for j=1:r, quickselectFSnw(D,W,0.5,0,Inf); end; T(i,1) = toc(t)/r;
        t = tic; for j=1:r, quickselectFSnw(D,W,0.5,0,0);   end; T(i,2) = toc(t)/r;
        t = tic; for j=1:r, quickselectFSnw(D,W,0.5,Inf,0); end; T(i,3) = toc(t)/r;
    end
    loglog(nvec, 1e6*T, '-o'); grid on;
    xlabel('n'); ylabel('time per call (\mus)');
    legend('sort','mex','interpreted','Location','northwest');
    % Choose nmex where the mex line crosses the interpreted one, e.g.
    % nmex = 500, and call quickselectFSnw(D,W,0.5,nmex).
%}

%{
    %% quickselectFSnw with tied data: options ties and wirth.
    % With few distinct values many elements of D are equal, and the default
    % algorithm, which moves them one at a time, becomes slow. With
    % ties=true all of them are moved together, and with wirth=true they do
    % not slow down the selection (sort is used, if the mex
    % files quickselectFSnw3waysmex and quickselectFSnwWirthmex are not
    % available). The solutions are the same, but kW and kstar can refer to
    % different elements among those equal to kD.
    n = 50000;
    D = ceil(5*rand(n,1));          % 5 distinct values
    W = randn(n,1);              % positive and negative weights
    t0 = tic; [kD0, kW0, kstar0] = quickselectFSnw(D,W,0.3);
    t0 = toc(t0);
    t1 = tic; [kD1, kW1, kstar1] = quickselectFSnw(D,W,0.3,0,0,[],true);
    t1 = toc(t1);
    t2 = tic; [kD2, kW2, kstar2] = quickselectFSnw(D,W,0.3,0,0,[],false,true);
    t2 = toc(t2);
    fprintf('default   : sign(kW)*kD = %d, kstar = %d, %.5f seconds\n', sign(kW0)*kD0, kstar0, t0);
    fprintf('ties=true : sign(kW)*kD = %d, kstar = %d, %.5f seconds\n', sign(kW1)*kD1, kstar1, t1);
    fprintf('wirth=true: sign(kW)*kD = %d, kstar = %d, %.5f seconds\n', sign(kW2)*kD2, kstar2, t2);
%}

%% Input data size and optional arguments
n = length(D);
% Default is to compute the weighted median
if nargin<3 || p<0 %|| p>1
    p=0.5;
end
if nargin<4, nmex  = 0; end
if nargin<5, nsort = 0; end
if nargin<6, kiniindex = []; end

% Options ties, wirth and fast: three-way mex, mex with the selection of
% Wirth, mex with the pivot from a sample. If the mex cannot be used: sort for
% ties and wirth, the default for fast. A call without these options only pays
% for the check of nargin: the rest, with its persistent variables, is in the
% function chosen_option at the end of the file.
if nargin > 6
    if nargin < 8, wirth = false; end
    if nargin < 9, fast  = false; end
    [opt, optOK] = chosen_option(ties, wirth, fast);  % opt: 0 none, 1 ties, 2 wirth, 3 fast
    if opt > 0 && n > nsort
        if optOK && n >= nmex && isa(D,'double') && isa(W,'double')
            if nargout < 4
                if opt == 2
                    [kD, kW, kstar] = aux.quickselectFSnwWirthmex(D,W,p,0,kiniindex);
                elseif opt == 3
                    [kD, kW, kstar] = aux.quickselectFSnwfastmex(D,W,p,0,kiniindex);
                else
                    [kD, kW, kstar] = aux.quickselectFSnw3waysmex(D,W,p,0,kiniindex);
                end
            else
                if opt == 2
                    [kD, kW, kstar, D, W] = aux.quickselectFSnwWirthmex(D,W,p,0,kiniindex);
                elseif opt == 3
                    [kD, kW, kstar, D, W] = aux.quickselectFSnwfastmex(D,W,p,0,kiniindex);
                else
                    [kD, kW, kstar, D, W] = aux.quickselectFSnw3waysmex(D,W,p,0,kiniindex);
                end
                varargout{1} = [D(:) , W(:)];
            end
            return
        end
        if opt < 3, nsort = Inf; end     % the next block is executed
    end
end

% Small samples: sort the W-signed data, as in Arce (1998).
if n <= nsort
    sW = sign(W(:)); sW(sW==0) = 1;
    [D, idx] = sort(sW .* D(:));
    W     = abs(W(idx));
    W     = W(:);
    sW    = 2*(sW(idx)==1) - 1;      % original signs, as in the post-processing
    cW    = cumsum(W);
    kstar = find(cW >= p*cW(end) - eps(cW(end))*100, 1);
    kD    = D(kstar) * sW(kstar);
    kW    = W(kstar) * sW(kstar);
    varargout{1} = [D .* sW , W .* sW];
    return
end

% Check only once per MATLAB session whether the mex file exists.
persistent mexOK
if isempty(mexOK)
    mexOK = ~isempty(which('aux.quickselectFSnwmex'));
end

% Mex: D and W are passed by value, their reordered copies are returned.
if mexOK && n >= nmex && isa(D,'double') && isa(W,'double')
    if nargout < 4
        [kD, kW, kstar] = aux.quickselectFSnwmex(D,W,p,0,kiniindex);
    else
        [kD, kW, kstar, D, W] = aux.quickselectFSnwmex(D,W,p,0,kiniindex);
        varargout{1} = [D(:) , W(:)];
    end
    return
end

%% Pre-processing to apply Arce (1998)

% D and W are treated as column vectors
D = D(:); W = W(:);

% Arce(1998) step 1a : take the sign of weights (zero weights count as
% positive, so that the corresponding data are not set to zero)
sW = sign(W); sW(sW==0) = 1;
% Arce(1998) step 1b : take the absolute value of the weights
W  = abs(W);
% Arce(1998) step 1c: take the "W-signed" observations 
D  = sW .* D;

% boolean array representing the position of the positive weights: it is
% used to keep track of their position during the swaps
sWb  = logical(sW==1);

% The next block applies quickselectFSw on the transformed data and weights

%% Beginning of code

% 0. Sentinels and position as in quickselectFS (n and p are set above)
left     = 1;
right    = n;
position = -1;

% 2. Data values and weights collapse in a nx2 column vector and move in pairs
D = [D(:) , W(:)];

% 3a. The pivot k is set to get elements partially ordered in D(1:k,:)
k = ceil(n*p);

% 3a'. Oracle (optional): the first pivot is the element in position
%      kiniindex, as in quickselectFS (its sign flag moves with it).
if ~isempty(kiniindex) && kiniindex ~= k
    Dk = D(k,:); D(k,:) = D(kiniindex,:); D(kiniindex,:) = Dk;
    sk = sWb(k); sWb(k) = sWb(kiniindex); sWb(kiniindex) = sk;
end

% 3b. p is modified to treat the general case when sum of weights > 0 
% but different than 1
sumW = sum(W); tol = eps(sumW) * 100; % the same tolerance is used in the mex
p = p*sumW;

% 3c. The window D(lo:hi,:) always contains the solution. L is the weight
%     of the elements discarded on its left, Wa the weight in the window.
lo = 1; hi = n; L = 0; Wa = sumW;

% 3d. Number of selections made, for the halving rule (point 11).
nsel = 0;

% 4. The external loop checks the condition on weights (point 6),  
%    which generalises the ideas in Bleich and Overton (1983)
BleichOverton = true;
while BleichOverton
    
    %% The internal loop is like in quickselectFS %%  
    % Here the scan keeps the 'if': without it, as in quickselectFS and in the
    % mex, the interpreted code of the exchanges in D is often slower.
    while (position~=k)
        
        pivot      = D(k,:);
        D(k,:)     = D(right,:);
        D(right,:) = pivot;

        if xor(sWb(k),sWb(right))  % swap the weights sign if different
            sWb(k)      = not(sWb(k));
            sWb(right)  = not(sWb(right));
        end
        
        position   = left;
        for i=left:right
            if D(i,1)<pivot(1)
                
                for s=1:2
                    buffer = D(i,s);
                    D(i,s) = D(position,s);
                    D(position,s) = buffer;
                end

                if xor(sWb(i),sWb(position))  % swap the weights sign if different
                    sWb(i)          = not(sWb(i));
                    sWb(position)   = not(sWb(position));
                end
                             
                position = position+1;
                
            end
        end
        
        D(right,:)    = D(position,:);
        D(position,:) = pivot;

        if xor(sWb(right),sWb(position))  % swap the weights sign if different
            sWb(right)      = not(sWb(right));
            sWb(position)   = not(sWb(position));
        end
        
        if  (position < k)
            left  = position + 1;
        else
            right = position - 1;
        end
        
    end
    
    %% Checks on weights extends Bleich-Overton %%
    
    % 5. The algebra of Bleich-Overton is re-written to check the
    %    conditions on weights efficiently. Le is the weight on the left of
    %    k: the weight L of the elements discarded on the left of the
    %    window (all smaller than D(k)) plus the weight of D(lo:k-1).
    %    When the conditions are met, D is partially ordered and the
    %    optimal solution is reached.
    
    Le = L + sum(D(lo:k-1,2));
    if Le-p<=tol && p-Le-D(k,2)<=tol
        % 6. The condition is met: stop computation.
        kD=D(k,1);
        kW=D(k,2);
        kstar=k;
        BleichOverton=false;
        
    else
        % 7. The conditions are not met. As in Bleich and Overton (1983),
        %    the part of the window that cannot contain the solution is
        %    discarded (points 8 and 9), and quickselectFS is applied again
        %    on the remaining window with a new k (point 10).
        
        if  D(k,2)<2*(p-Le)
            % 8. Need to add weight to reach the condition in point 5:
            %    the solution is on the right of k. D(lo:k,:) is discarded
            %    and its weight is added to L.
            Wa = Wa - (Le-L) - D(k,2);
            L  = Le + D(k,2);
            lo = k+1;
        else
            % 9. Here, we have that D(k,2)> 2*(p-Le). Need to remove
            %    weight: the solution is on the left of k. D(k:hi,:) is
            %    discarded.
            Wa = Le - L;
            hi = k-1;
        end
        
        if lo > hi
            % Safeguard against rounding errors in the sums of the
            % weights: no element is left in the window, k is the solution.
            kD=D(k,1);
            kW=D(k,2);
            kstar=k;
            break
        end
        
        % 10. The new k is guessed from the weight still needed, p-L, and
        %     the mean weight in the window, Wa/(hi-lo+1). The sentinels of
        %     quickselectFS are set to the window.
        k     = min(max(lo + floor((p-L)/Wa*(hi-lo+1)), lo), hi);
        
        % 11. Halving rule: after 7 selections, k is the middle position.
        nsel  = nsel+1;
        if nsel >= 7, k = lo + floor((hi-lo)/2); end
        
        left  = lo;
        right = hi;
    end
    position=-1;
end

%% Post-processing, following Arce (1998)
% Assign to the weighted order statistic and the corresponding weight their
% original sign

% Reconstruct original sign at position kstar -- Maps: 1->1, 0->-1
original_sign = 2*sWb(kstar) - 1;    
%original_sign = (sWb(kstar) - not(sWb(kstar))); % ori

%   3b: final order statistic, with the initial sign 
kD            = kD * original_sign;
%   3c: the weight of the order statistic, with the initial sign
kW            = kW * original_sign;

%% optional step to partially sort the array before the required order statistic 
if nargout == 4
    %D(1:kstar-1,:)  = sortrows(D(1:kstar-1,:));

    D = [D(:,1) .* (2*sWb - 1) , D(:,2) .* (2*sWb - 1)];
    %D = [D(:,1) .* (sWb - not(sWb)) , D(:,2) .* (sWb - not(sWb))]; % ori
    varargout{1} = D;
end

% -------------------------------------------------------------------------
function [opt, optOK] = chosen_option(ties, wirth, fast)
% option asked for (0 none, 1 ties, 2 wirth, 3 fast) and whether its mex exists.
% The mex files are searched only once per MATLAB session. It is called only if
% the options are given, so that the other calls do not pay for it.
persistent mex3OK mexWOK mexFOK
if isempty(mex3OK)
    mex3OK = ~isempty(which('aux.quickselectFSnw3waysmex'));
    mexWOK = ~isempty(which('aux.quickselectFSnwWirthmex'));
    mexFOK = ~isempty(which('aux.quickselectFSnwfastmex'));
end
opt = 0; optOK = false;
if ~isempty(fast) && fast
    opt = 3; optOK = mexFOK;
elseif ~isempty(wirth) && wirth
    opt = 2; optOK = mexWOK;
elseif ~isempty(ties) && ties
    opt = 1; optOK = mex3OK;
end

%FScategory:UTIGEN
