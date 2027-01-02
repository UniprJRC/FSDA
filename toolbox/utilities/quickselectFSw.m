function [kD , kW , kstar, varargout]  = quickselectFSw(D,W,p,nmex,nsort,kiniindex,ties,wirth,fast)
% quickselectFSw finds the 100*p-th weighted order statistic for $0<p<1$
%
%<a href="matlab: docsearchFS('quickselectFSw')">Link to the help function</a>
%
% quickselectFSw generalises the calculation of the weighted median to a
% generic percentile $100pth (0<p<1)$. It finds the p-th weighted order
% statistic in the elements of a data vector $D$ considering the associated
% weights $W$. More precisely, the algorithm finds the element $D_{k^{*}}$
% that make the following difference as small as possible:
% $\sum_{i=1}^{k^{*}_{p} - 1} w_{i} - \sum_{i=k^{*}_{p}+1}^{n} w_{i}$.
% The linear algorithm used for the computation extends quickselectFS.
% REMARK: we also provide the mex counterpart, quickselectFSwmex, with the
% same interface; see the last example to understand how it works. The two
% use different scans, and either of two valid solutions may be returned:
% see 'Choices made in this function' in the section More About.
%
%  Required input arguments:
%
%   D: Input data. Vector. A vector containing a set of $n$ data elements.
%      Data Types - double
%
%   W: Weights.  Vector. The vector contains a set of n positive weights.
%      It is not necessary that the weights sum to 1. 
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
%      The mex function quickselectFSwmex is used when numel(D) >= nmex,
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
%      with the mex function quickselectFSw3waysmex, which partitions the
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
%      Example - true
%      Data Types - logical
%
%  wirth: selection of Wirth. Boolean. If true, the weighted order statistic
%      is found with the mex function quickselectFSwWirthmex, where the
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
%      quickselectFSwfastmex is used: in windows with more than 400 elements
%      the pivot is a weighted quantile of a small sample, in place of the
%      element in position k. This is the idea of Floyd and Rivest (1975),
%      extended to weights; see also Rauh and Arce (2012). It is faster on
%      large unsorted arrays and is not slowed down by ties. It is another
%      algorithm, not quickselectFSw, and it is available only as mex: fast is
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
%   Choices made in this function:
%   - The scan. The mex uses the scan of quickselectFS, which exchanges all the
%     elements without an 'if' and is faster. The interpreted code keeps the
%     scan with the 'if' of the first version: here the rows of D are exchanged,
%     and in our tests on two computers the scan without 'if' was slower in most
%     cases when interpreted by MATLAB.
%   - Two valid solutions. If the weight up to an element is exactly 100*p per
%     cent of the total, that element and the next one both satisfy the
%     definition of weighted order statistic, and either of them may be
%     returned. The interpreted code and the mex can return different ones, and
%     their reordered arrays can be different.
%   - Nearly sorted data. The mex has the protection described in REMARK 3 of
%     quickselectFS. The interpreted code does not have it, and its time can
%     grow quadratically with n on nearly sorted data.
%   - Halving rule. The new k is guessed from the weights, supposing that they
%     are similar on the two sides of the solution. If they are not, as when
%     each element is weighted by its own size, a guess can discard only a few
%     elements. After 7 selections that have not found the solution, k is
%     therefore the middle position of the window, as in Croux and Rousseeuw
%     (1992), and each selection discards at least half of it. With data in
%     random order the expected number of comparisons is then linear in n for
%     any weights. The rule is a safeguard: usually fewer than 7 selections are
%     enough. Similar safeguards are known for other algorithms (Musser, 1997).
%     It is not used by options ties, wirth and fast.
%   - Simplicity. Longer versions, which check the weights after each scan and
%     collect the repeated values, were faster as mex and often also when
%     interpreted. They were left out in the name of simplicity, in the spirit
%     of Azzini, Perrotta and Torti (2023). Options ties, wirth and fast are available, as mex, when
%     the time is critical.
%
%   quickselectFSw builds on quickselectFS, the algorithm used to find
%   order statistics. Data and weights are collapsed to a single vector
%   D=[D(:),W(:)] (point 2). The core part of quickselectFS is called on D
%   assuming that the weighted percentile is in position k=ceil(n*p) (point
%   3). This step permutes vector D so that the elements in positions
%   (1:k-1,:) are smaller than the element at position k. At this point we
%   check if the array fulfills the weighted median condition by Bleich and
%   Overton (1983) (point 5). If so, we stop computation (point 6). If
%   not, as in Bleich and Overton (1983), the part of the array that cannot
%   contain the solution is discarded: D(1:k,:) if weight must be added
%   (point 8), D(k:n,:) if weight must be removed (point 9). The remaining
%   part is a window D(lo:hi,:) that always contains the solution, and the
%   weight L of the elements discarded on its left is kept, so that the
%   weight on the left of k is L+sum(D(lo:k-1,2)). The core part of
%   quickselectFS is then applied again on the window, with a new k guessed
%   from the weight still needed and the mean weight in the window (point
%   10) or, after 7 selections, in the middle of the window (point 11). The
%   process is iterated till success.
%
%   With respect to the first version, which moved k by one position at a
%   time (k+1 or k-1) on D(k:n,:) or D(1:k,:) and summed again all the
%   weights on the left of k, only three things change in the external
%   loop: the window, the sum of the weights restricted to it and the
%   guess of k. The cost becomes linear in practice for any p, while it
%   could grow up to O(n^2) when the weighted and unweighted order
%   statistics were far apart.
%
% See also: quickselectFS, quickselectFSnw
%
% References:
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
% Copyright 2008-2025.
% Written by FSDA team
%
%
%<a href="matlab: docsearchFS('quickselectFSw')">Link to the help function</a>
%
%$LastChangedDate::                      $: Date of the last commit

% Examples:

%{
    %% quickselectFSw without optional parameter p, giving the weighted median.
    % The median is 3 but the weighted one is 4, corresponding to the weight 0.3.
    A = [1 2 3 4 5];
    W = [0.15 0.1 0.2 0.3 0.25];
    [kD, kW , kstar] = quickselectFSw(A,W);
%}

%{
    %% quickselectFSw with sum of weights taking any positive value.
    % The weights usually are forced to sum to 1. However, our algorithm
    % does not have this limitation.
    %
    % Case of sum of weights greater than 1.
    % This is equivalent to the previous example, but the weights have been
    % multiplied by 10. Therefore, results should be identical even if the
    % sum of the weights is not one. 
    A = [1 2 3 4 5];
    W = [0.15 0.1 0.2 0.3 0.25];
    [kD, kW , kstar] = quickselectFSw(A,W);
    W2 = [1.5 1 2 3 2.5];
    [kD2, kW2 , kstar2] = quickselectFSw(A,W2);
    %
    % Case of sum of weights positive, but smaller than 1
    W3 = [0.015 0.01 0.02 0.03 0.025];
    [kD3, kW3 , kstar3] = quickselectFSw(A,W3);
    W4 = [0.0015 0.001 0.002 0.003 0.0025];
    [kD4, kW4 , kstar4] = quickselectFSw(A,W4);
%}

%{
    %% quickselectFSw with negative weights. 
    % This is an atypical case, but may find interesting applications,
    % for example in the simplex algorithm for the choice of the pivot.
    % quickselectFSw cannot be applied directly with the negative weights, 
    % but a trivial change of the 
    % observations and weights can lead to the solution.
    %
    % The approach proposed in this example is taken from 
    % G. R. Arce, "A general weighted median filter structure admitting
    % negative weights," in IEEE Transactions on Signal Processing, vol. 46,
    % no. 12, pp. 3195-3205, Dec. 1998, doi: 10.1109/78.735296. 
    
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

%}

%{
    % quickselectFSw with negative weights - example 2. 
    % This is another atypical case, with negative weights, taken from
    % Gonzalo R. Arce (2002) Recursive Weighted Median Filters Admitting
    % Negative Weights and Their Optimization, IEEE TRANSACTIONS ON SIGNAL 
    % PROCESSING, VOL. 48, NO. 3, MARCH 2000, pp 768-779.
    % Note that Arce (2002), being this an even sample, takes the mean 
    % of two middle values with a different approach using sorting.
    
    p    = 0.5;
    A    = [-2 2 -1 3 6 8];
    W    = [0.2 0.4 0.6 -0.4 0.2 0.2];
    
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
%}

%{
    % quickselectFSw for computing a generic weighted percentile.
    A=[1 2 3 4 5];
    W=[0.15 0.1 0.2 0.3 0.25];
    perc = 25;
    p    = perc/100;
    [kD, kW , kstar] = quickselectFSw(A,W,p);
%}

%{
    % quickselectFSw with the optional output array partially sorted.
    A=randperm(10);
    W=abs(randn(10,1));
    W=W/sum(W);
    perc = 30;
    p    = perc/100;
    [~, ~ , ~, As] = quickselectFSw(A,W,p);
    disp(As(:,1));
%}

%{
    %% quickselectFSw when the weights are all equal.
    % The weighted order statistic may logically reduce to the simple
    % order statistic, but pay attention to the different wy to treat even
    % and odd arrays.

    n=1000;
    D=randperm(n);
    W=ones(1,n)./n;
    p=0.2;

    % Very fast way to check if elements of vector are all equal
    allequal=true; e=2;
    while allequal && e<n
        if W(1)==W(e), e=e+1; else , allequal=false; end
    end

    if allequal
        % Option 1: apply the standard quickselectFS. Note that if the array
        % has an even number of elements, we need to apply quickselectFS
        % twice and take the average of the two contiguous order statistics.
        k = floor(p*n);
        kD = quickselectFS(D,k+1);
        if mod(n,2) == 0
            kD2 = quickselectFS(D,k);
            kD  = (kD+kD2)/2;
        end
    end

    % Option2: apply quickselectFSw. No need to check for equal weights,
    % but the weighted order statistic with percentile p may produce a
    % different result if the number of elements in the array is even.
    kDw = quickselectFSw(D,W,p);

    disp(['quickselectFS  -> ' num2str(kD)]);
    disp(['quickselectFSw -> ' num2str(kDw)]);
%}

%{
    %% Verify the definition of weighted order statistic.
    % Check the weighted median, that is p=0.5.
    % The weighted median is the value $x$ which minimizes the weighted
    % mean absolute deviation $\sum w_{i} | x_{i} - x |$.

    N  = 10000;
    D  = randperm(N);
    W  = abs(randn(1,N));
    W1 = W/sum(W);

    p = 0.5;
    [wm , ww , kstar, wdSort] = quickselectFSw(D,W,p);
    kstar_D = find(D==wm);
    kstar_W = find(W==ww);
    disp(['this is the weighted median  = ' num2str(wm)]);
    disp(['this is kstar                = ' num2str(kstar)]);
    disp(['this is the index of wm in D = ' num2str(kstar_D)]);
    disp(['this is the index of ww in W = ' num2str(kstar_W)]);

    % compute the objective function with the definition
    obj = sum(W.*abs(D-wm));

    disp('check if there are elements with smaller/equal objective function');
    check = false;
    for i = 1 : N
            obj_i = sum(W.*abs(D-D(i)));
            if (i ~= kstar_D) && (obj_i <= obj)
                disp(['this is i = ' num2str(i)  ' - this is D(i) = ' num2str(D(i))]);
                check = true;
            end
    end
    if check
        disp('optimal obj is not unique');
    else
        disp('optimal obj is unique');
    end
%}

%{
    % Use the mex function quickselectFSwmex.
    % The mex function has the same interface as quickselectFSw. By default
    % D and W are passed by value: the function works on internal copies,
    % so D and W are not changed. The optional fourth argument inplace=1
    % makes the function work directly on D and W, which are reordered.
    % REMARK: for speed, the mex function only checks what avoids crashes:
    % D and W must be double arrays of the same length, and 0 < p <= 1.

    N = 10000;
    D = randperm(N);
    W = abs(randn(N,1));
    W = W/sum(W);
    p = 0.5;

    [wm , ww , kstar, wdSort]  = quickselectFSw(D,W,p);
    [wm_mex, ww_mex, kstar_mex] = aux.quickselectFSwmex(D,W,p);   % D, W not changed

    disp('  ');
    disp(['this is wm      = ' num2str(wm)]);
    disp(['this is wm_mex  = ' num2str(wm_mex)]);

    % in place: D and W are reordered as in the second output of quickselectFSw
    D = D(:);
    aux.quickselectFSwmex(D,W,p,1);
    % if zero, the reordered arrays are equal.
    sum(W - wdSort(:,2))
    sum(D - wdSort(:,1))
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
        n = nvec(i); D = rand(n,1); W = rand(n,1);
        r = max(20, round(1e6/n));      % repetitions
        t = tic; for j=1:r, quickselectFSw(D,W,0.5,0,Inf); end; T(i,1) = toc(t)/r;
        t = tic; for j=1:r, quickselectFSw(D,W,0.5,0,0);   end; T(i,2) = toc(t)/r;
        t = tic; for j=1:r, quickselectFSw(D,W,0.5,Inf,0); end; T(i,3) = toc(t)/r;
    end
    loglog(nvec, 1e6*T, '-o'); grid on;
    xlabel('n'); ylabel('time per call (\mus)');
    legend('sort','mex','interpreted','Location','northwest');
    % Choose nmex where the mex line crosses the interpreted one, e.g.
    % nmex = 500, and call quickselectFSw(D,W,0.5,nmex).
%}

%{
    %% Effect of nsort: fast path for small samples using sort.
    % When numel(D) <= nsort the algorithm sorts the data rather than
    % using quickselect. For small n the sort path is faster and also
    % returns the data fully ordered in the optional fourth output.
    % Here we verify that the sort path gives the same weighted order
    % statistic as the default quickselect path, and show that the fourth
    % output is fully sorted when nsort is active.
    rng(1);
    n = 15;
    D = randn(n,1);
    W = abs(randn(n,1));
    W = W / sum(W);
    p = 0.3;

    % Default path (quickselect, no sorting)
    [kD_qs, kW_qs, kstar_qs] = quickselectFSw(D, W, p);

    % Sort path: nsort >= n forces sorting
    [kD_s, kW_s, kstar_s, Ds] = quickselectFSw(D, W, p, Inf, n);

    fprintf('Weighted %.0f-th percentile:\n', p*100);
    fprintf('  quickselect path : kD = %.6f\n', kD_qs);
    fprintf('  sort path        : kD = %.6f\n', kD_s);
    fprintf('Results agree: %d\n', abs(kD_qs - kD_s) < 1e-12);

    % Ds(:,1) is fully sorted when the sort path is active
    fprintf('Output Ds is fully sorted: %d\n', issorted(Ds(:,1)));
%}

%{
    %% Oracle via kiniindex: supplying a good initial pivot.
    % The optional argument kiniindex tells quickselectFSw to use the
    % element at position kiniindex as the first pivot, instead of the
    % default position ceil(n*p). When the guess is close to the true
    % weighted order statistic, fewer iterations of the internal loop are
    % needed. A natural oracle arises in iterative algorithms (e.g. the
    % simplex) where the solution from the previous step is a reliable
    % starting point for the current one. Here we show that providing a
    % perfect oracle (the position of the true answer) produces the same
    % result as the default call.
    rng(0);
    n = 500;
    D = randn(n, 1);
    W = abs(randn(n, 1));
    W = W / sum(W);
    p = 0.4;

    % Default call: pivot starts at ceil(n*p)
    [kD_def, kW_def, kstar_def] = quickselectFSw(D, W, p);

    % Oracle call: supply the position of the true answer as kiniindex.
    % In practice the oracle is an educated guess; here we use the exact
    % position to illustrate the interface. Note that kstar_def cannot be
    % used, because it is a position in the reordered array, not in D.
    kini = find(D == kD_def, 1);
    [kD_ora, kW_ora, kstar_ora] = quickselectFSw(D, W, p, Inf, 0, kini);

    fprintf('Default call : kD = %.6f,  kstar = %d\n', kD_def, kstar_def);
    fprintf('Oracle call  : kD = %.6f,  kstar = %d\n', kD_ora, kstar_ora);
    fprintf('Results agree: %d\n', kD_def == kD_ora);
%}

%{
    %% quickselectFSw with tied data: options ties and wirth.
    % With few distinct values many elements of D are equal, and the default
    % algorithm, which moves them one at a time, becomes slow. With
    % ties=true all of them are moved together, and with wirth=true they do
    % not slow down the selection (sort is used, if the mex
    % files quickselectFSw3waysmex and quickselectFSwWirthmex are not
    % available). The solutions are the same, but kW and kstar can refer to
    % different elements among those equal to kD.
    n = 50000;
    D = ceil(5*rand(n,1));          % 5 distinct values
    W = rand(n,1);
    t0 = tic; [kD0, kW0, kstar0] = quickselectFSw(D,W,0.3);
    t0 = toc(t0);
    t1 = tic; [kD1, kW1, kstar1] = quickselectFSw(D,W,0.3,0,0,[],true);
    t1 = toc(t1);
    t2 = tic; [kD2, kW2, kstar2] = quickselectFSw(D,W,0.3,0,0,[],false,true);
    t2 = toc(t2);
    fprintf('default   : kD = %d, kstar = %d, %.5f seconds\n', kD0, kstar0, t0);
    fprintf('ties=true : kD = %d, kstar = %d, %.5f seconds\n', kD1, kstar1, t1);
    fprintf('wirth=true: kD = %d, kstar = %d, %.5f seconds\n', kD2, kstar2, t2);
%}

%% Beginning of code

% 0. Input data size, sentinels and position as in quickselectFS
n        = length(D);
left     = 1;
right    = n;
position = -1;

% 1. Default is to compute the weighted median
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
                    [kD, kW, kstar] = aux.quickselectFSwWirthmex(D,W,p,0,kiniindex);
                elseif opt == 3
                    [kD, kW, kstar] = aux.quickselectFSwfastmex(D,W,p,0,kiniindex);
                else
                    [kD, kW, kstar] = aux.quickselectFSw3waysmex(D,W,p,0,kiniindex);
                end
            else
                if opt == 2
                    [kD, kW, kstar, D, W] = aux.quickselectFSwWirthmex(D,W,p,0,kiniindex);
                elseif opt == 3
                    [kD, kW, kstar, D, W] = aux.quickselectFSwfastmex(D,W,p,0,kiniindex);
                else
                    [kD, kW, kstar, D, W] = aux.quickselectFSw3waysmex(D,W,p,0,kiniindex);
                end
                D = [D(:) , W(:)];
                D(1:kstar-1,:) = sortrows(D(1:kstar-1,:));
                varargout{1} = D;
            end
            return
        end
        if opt < 3, nsort = Inf; end     % the next block is executed
    end
end

% Small samples: sort.
if n <= nsort
    [D, idx] = sort(D(:));
    W     = W(idx);
    W     = W(:);
    cW    = cumsum(W);
    kstar = find(cW >= p*cW(end) - eps(cW(end))*100, 1);
    kD    = D(kstar);
    kW    = W(kstar);
    varargout{1} = [D , W];
    return
end

% Check only once per MATLAB session whether the mex file exists.
persistent mexOK
if isempty(mexOK)
    mexOK = ~isempty(which('aux.quickselectFSwmex'));
end

% Mex: D and W are passed by value, their reordered copies are returned.
if mexOK && n >= nmex && isa(D,'double') && isa(W,'double')
    if nargout < 4
        [kD, kW, kstar] = aux.quickselectFSwmex(D,W,p,0,kiniindex);
    else
        [kD, kW, kstar, D, W] = aux.quickselectFSwmex(D,W,p,0,kiniindex);
        D = [D(:) , W(:)];
        D(1:kstar-1,:) = sortrows(D(1:kstar-1,:));
        varargout{1} = D;
    end
    return
end

% Interpreted code.

% 2. Data values and weights collapse in a nx2 column vector and move in pairs
D = [D(:) , W(:)];

% 3a. The pivot k is set to get elements partially ordered in D(1:k,:)
k = ceil(n*p);

% 3a'. Oracle (optional): the first pivot is the element in position
%      kiniindex, as in quickselectFS.
if ~isempty(kiniindex) && kiniindex ~= k
    Dk = D(k,:); D(k,:) = D(kiniindex,:); D(kiniindex,:) = Dk;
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
        
        position   = left;
        for i=left:right
            if D(i,1)<pivot(1)
                
                for s=1:2
                    buffer = D(i,s);
                    D(i,s) = D(position,s);
                    D(position,s) = buffer;
                end
                             
                position = position+1;
                
            end
        end
        
        D(right,:)    = D(position,:);
        D(position,:) = pivot;
        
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

if nargout == 4
    D(1:kstar-1,:)  = sortrows(D(1:kstar-1,:));
    varargout{1} = D;
end

% -------------------------------------------------------------------------
function [opt, optOK] = chosen_option(ties, wirth, fast)
% option asked for (0 none, 1 ties, 2 wirth, 3 fast) and whether its mex exists.
% The mex files are searched only once per MATLAB session. It is called only if
% the options are given, so that the other calls do not pay for it.
persistent mex3OK mexWOK mexFOK
if isempty(mex3OK)
    mex3OK = ~isempty(which('aux.quickselectFSw3waysmex'));
    mexWOK = ~isempty(which('aux.quickselectFSwWirthmex'));
    mexFOK = ~isempty(which('aux.quickselectFSwfastmex'));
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
