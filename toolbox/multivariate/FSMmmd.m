function [mmd,Un,varargout] = FSMmmd(Y,bsb,varargin)
%FSMmmd monitors minMD
%
%<a href="matlab: docsearchFS('FSMmmd')">Link to the help function</a>
%
% Required input arguments:
%
% Y :           Input data matrix.
%               n x v matrix, where n is the number of observations and
%               v is the number of variables. Each row corresponds to an
%               observation and each column to a variable.
%               Missing values (NaNs) are allowed.
%               For observations containing missing entries, Mahalanobis
%               distances are computed using the observed components only
%               (partial Mahalanobis distances) and subsequently rescaled
%               to make them comparable across different missingness patterns.
%               Data Types - single | double
%
% bsb :         Units forming subset. Vector. List of units forming the initial subset.
%               If bsb=0 (default) then the procedure starts with p units randomly
%               chosen else if bsb is not 0 the search will start with
%               m0=length(bsb)
%               Data Types - single | double
%
%
% Optional input arguments:
%
% bsbmfullrank : Dealing with a singular centered subset matrix. Boolean.
%               This option controls what to do when the matrix of
%               deviations from the subset mean at step m is not full
%               rank. If bsbmfullrank=true (default), the units producing
%               the singularity are returned so that the calling routine
%               can constrain them to enter in the final steps of the
%               search. If bsbmfullrank=false, the search continues and
%               Mahalanobis distances at step m are computed using the
%               location and covariance estimates from the previous
%               full-rank step.
%               Example - 'bsbmfullrank',false
%               Data Types - logical
%
%   bsbsteps :  Save the units forming subsets. Vector. It specifies for
%               which steps of the fwd search it
%               is necessary to save the units forming subsets. If bsbsteps
%               is 0 we store the units forming subset in all steps. The
%               default is store the units forming subset in all steps if
%               n<=5000, else to store the units forming subset at steps
%               init and steps which are multiple of 100. For example, as
%               default, if n=7530 and init=6,
%               units forming subset are stored for
%               m=init, 100, 200, ..., 7500.
%               Example - 'bsbsteps',[100 200] stores the unis forming
%               subset in steps 100 and 200.
%               Data Types - double
%
% constr :      Constrained search. Vector. Vector containing the units
%               which are forced to join the search in the final
%               length(constr) steps. The default is constr=[], that is no
%               constraint is imposed. This option is used internally by
%               FSM when bsbmfullrank=true.
%               Example - 'constr',1:10
%               Data Types - double
%
% init :       Point where to start monitoring
%               required diagnostics. Scalar. Note that if bsb is supplied,
%               init>=length(bsb). If init is not specified it will
%               be set equal to floor(n*0.6).
%                 Example - 'init',50
%                 Data Types - double
%
%  msg  :     It controls whether to display or not messages
%               about great interchange on the screen. Scalar.
%               If msg==1 (default) messages are displyed on the screen
%               else no message is displayed on the screen.
%                 Example - 'msg',0
%                 Data Types - double
%
% nocheck :   It controls whether to perform checks on
%               matrix Y. Boolean. If nocheck is equal to true no check is
%               performed on matrix Y. As default nocheck=false.
%                 Example - 'nocheck',false
%                 Data Types - logical
%
%
% plots :     It specify whether it is necessary to produce the plots of minimum Mahalanobis
%                 distance. Scalar. If plots=1, a plot of the monitoring of minMD among
%               the units not belonging to the subset is produced on the
%               screen with 1% 50% and 99% confidence bands
%               else (default) no plot is produced.
%                 Example - 'plots',0
%                 Data Types - double
%
%
% Remark :      The user should only give the input arguments that have to
%               change their default value.
%               The name of the input arguments needs to be followed by
%               their value. The order of the input arguments is of no
%               importance.
%
%               Missing values (NaN's) and infinite values (Inf's) are
%               allowed, since observations (rows) with missing or infinite
%               values will automatically be excluded from the
%               computations. y can be both a row of column vector.
%
% Output:
%
% mmd :         (n-init) x 2 matrix which contains the monitoring of minimum
%               Mahalanobis distance each step of the forward search.
%               1st col = fwd search index (from init to n-1);
%               2nd col = minimum Mahalanobis distance.
%               REMARK: if a later subset is singular and
%               bsbmfullrank=true, mmd is returned as a column vector
%               containing the units which produce the singular centered
%               subset matrix. If the initial subset is singular, mmd is
%               NaN because no previous estimates are available.
% Un :          (n-init) x 11 Matrix which contains the unit(s) included
%               in the subset at each step of the search.
%               REMARK: in every step the new subset is compared with the
%               old subset. Un contains the unit(s) present in the new
%               subset but not in the old one.
%               Un(1,2) for example contains the unit included in step
%               init+1.
%               Un(end,2) contains the units included in the final step
%               of the search.
%
%  Optional Output:
%
% BB :   n x (n-init+1) matrix containing units belonging to subset in
%               each step of the search. Each row is associated to a unit
%               while each colum is associated to a step of the fwd search.
%
% See also FSMenvmmd.m, FSM.m, FSMmmdeasy, quickselectFS.m
%
% References:
%
% Atkinson, A.C., Riani, M. and Cerioli, A. (2004), "Exploring multivariate
% data with the forward search", Springer Verlag, New York.
%
% Required Toolboxes: Statistics and Machine Learning Toolbox
%
% Copyright 2008-2025.
% Written by FSDA team
%
%<a href="matlab: docsearchFS('FSMmmd')">Link to the help function</a>
%
%$LastChangedDate::                      $: Date of the last commit


% Examples:

%{
    %% Minimum Mahalanobis distance.
    % Personalized initial subset (small n). Create an initial subset with
    % the 4 observations which fell the smallest
    % number of times outside the robust bivariate ellipses and with the
    % lowest Mahalanobis Distance.
    rng('default')
    n=200;
    v=3;
    m0=4;
    randn('state',123456);
    Y=randn(n,v);
    %Contaminated data
    Ycont=Y;
    Ycont(1:5,:)=Ycont(1:5,:)+3;
    [fre]=unibiv(Y);
    fre=sortrows(fre,[3 4]);
    bs=fre(1:m0,1);
    mmd=FSMmmd(Ycont,bs);
    plot(mmd(:,1),mmd(:,2))
%}

%{
    %% FSMmmd with optional arguments.
    % Plotting the envelope of the minimum Mahalanobis distance
    n=200;
    v=3;
    m0=4;
    randn('state',123456);
    Y=randn(n,v);
    %Contaminated data
    Ycont=Y;
    Ycont(1:5,:)=Ycont(1:5,:)+3;
    [fre]=unibiv(Y);
    fre=sortrows(fre,[3 4]);
    bs=fre(1:m0,1);
    [mmd]=FSMmmd(Ycont,bs,'plots',1);
    % The output is exactly the same as that of FSMmmdeasy
    % mmd1=FSMmmdeasy(Ycont,bs,'plots',1);
%}

%{
    % Checking the unit(s) included in the subset at each step of the
    % search.
    % Un contains the unit(s) present in the new subset but not in the old one.
    n=200;
    v=3;
    m0=4;
    randn('state',123456);
    Y=randn(n,v);
    %Contaminated data
    Ycont=Y;
    Ycont(1:5,:)=Ycont(1:5,:)+3;
    [fre]=unibiv(Y);
    fre=sortrows(fre,[3 4]);
    bs=fre(1:m0,1);
    [mmd,Un]=FSMmmd(Ycont,bs,'plots',1);
    % The output is exactly the same as that of FSMmmdeasy
    % [mmd1,Un]=FSMmmdeasy(Ycont,bs,'plots',1);
%}

%{
    % Checking the units belonging to subset in each step of the search.
    % Personalized initial subset (large n). Each row of BB matrix
    % is associated to a unit while each column is associated to a step of the fwd search.
    n=20000;
    v=3;
    m0=10;
    randn('state',123456);
    Y=randn(n,v);
    % 25 per cent of Contaminated data
    Ycont=Y;
    Ycont(1:5000,:)=Ycont(1:5000,:)+3;
    [fre]=unibiv(Y);
    fre=sortrows(fre,[3 4]);
    bs=fre(1:m0,1);
    [mmd,Un,BB]=FSMmmd(Ycont,bs,'plots',1);
%}


%% Beginning of code

% Input parameters checking
% chkinputM does not do any check if option nocheck=true
nnargin=nargin;
vvarargin=varargin;
[Y,n,v] = aux.chkinputM(Y,nnargin,vvarargin);
M=ismissing(Y);
if any(M,"all")
    hasMiss=true;
    if v<=8
     [Patterns, ~, idxPatterns] = unique(M, 'rows', 'stable');
    else
        Patterns=[];
        idxPatterns=[];
    end
else
    hasMiss=false;
end

% Input parameters checking

initdef=floor(n*0.6);

bsbstepdef='';

if nargin<2
    error('FSDA:FSMmmd:missingInputs','Initial subset is missing')
end

if coder.target('MATLAB')
    options=struct('init',initdef,'plots',0,'msg',1,'nocheck',0,...
        'bsbmfullrank',true,'bsbsteps',bsbstepdef,'constr',[]);

    [varargin{:}] = convertStringsToChars(varargin{:});
    UserOptions=varargin(1:2:length(varargin));
    if ~isempty(UserOptions)
        % Check if number of supplied options is valid
        if length(varargin) ~= 2*length(UserOptions)
            error('FSDA:FSMmmd:WrongInputOpt','Number of supplied options is invalid. Probably values for some parameters are missing.');
        end
        % Check if user options are valid options
        aux.chkoptions(options,UserOptions)
    end
end

%init1=options.init;
if nargin > 2
    % Write in structure 'options' the options chosen by the user
    for i=1:2:length(varargin)
        options.(varargin{i})=varargin{i+1};
    end
end

% And check if the optional user parameters are reasonable.

if bsb==0
    Ra=true; nwhile=1;
    while and(Ra,nwhile<100)
        % Extract a random sample of size v+1
        bsb=randsample(n,v+1);
        if hasMiss ==true
            Ra=false;
        else
            % Check if the var-cov matrix of the random sample is full (i.e =v)
            Ra=(rank(cov(Y(bsb,:)))<v);
            nwhile=nwhile+1;
        end
    end
    if nwhile==100
        if coder.target('MATLAB')
            warning('FSDA:FSMmmd:NoFullRank','Unable to randomly sample full rank matrix');
        else
            disp('FSDA:FSMmmd:NoFullRank','Unable to randomly sample full rank matrix');
        end
    end
else
    bsb=bsb(:);
end

% percn = scalar which controls up to which point of the search it is
% better to use linear indexing to extract the units forming subset. For
% example percn=0.85*n means that units belonging to susbet are found using
% linear indexing up to step m=0.85*n. After m=0.85*n units belonging to
% subset are found using a n-by-1 logical vector
percn=.85*n;
% nrepmin = scalar which controls the maximum number of repeated minima
% which must be taken in order to find new subset
nrepmin=10;

if coder.target('MATLAB')

    if n<32768
        bsb=int16(bsb);
        seq=int16((1:n)');
        minMDindex=zeros(1,1,'int16');

        % unitadd and bsbradd will be vectors which contain the k units which
        % are added using k repeated minima. More precisely the units which
        % were not in the previous subset are included in vector unitadd, those
        % which were in the previous subset are included in vector bsbradd
        unitadd=zeros(nrepmin,1,'int16');
        bsbradd=unitadd;


    else
        bsb=int32(bsb);
        seq=int32((1:n)');
        minMDindex=zeros(1,1,'int32');

        % unitadd and bsbradd will be vectors which contain the k units which
        % are added using k repeated minima. More precisely the units which
        % were not in the previous subset are included in vector unitadd, those
        % which were in the previous subset are included in vector bsbradd
        unitadd=zeros(nrepmin,1,'int32');
        bsbradd=unitadd;

    end
else
    seq=(1:n)';
    minMDindex=zeros(1,1);
    unitadd=zeros(nrepmin,1);
    bsbradd=unitadd;
end


zeron1=false(n,1);

% Initialization of the n x 1 Boolean vector which contains a true in
% correspondence of the units belonging to subset in each step
bsbT=zeron1;
bsbT(bsb)=true;

% Initialization for Matlab coder
if ~coder.target('MATLAB')
    rankgap=0;
    S=zeros(v,v);
    meoldbsb=zeros(1,v);
    oldbsbT=bsbT;
    bsbr=zeros(n,1);
    unitout=bsbr;
    bsbriniT=bsbT;
    bsbrini=bsbr;
end

ini0=length(bsb);

% check init
init1=options.init;
msg=options.msg;
bsbmfullrank=options.bsbmfullrank;
constr=options.constr(:);
constr=constr(constr>=1 & constr<=n);
constr=unique(constr);

if  init1 <v+1
    mess=sprintf(['Attention : init1 should be larger than v. \n',...
        'It is set to v+1.']);
    fprintf('%s\n',mess);
    init1=v+1;
elseif init1<ini0
    if coder.target('MATLAB')
        mess=sprintf(['Attention : init1 should be >= length of supplied subset. \n',...
            'It is set equal to ' num2str(length(bsb)) ]);
        fprintf('%s\n',mess);
    else
        disp('Attention : init1 should be >= length of supplied subset. It is set equal to size of supplied subset')
    end
    init1=ini0;
elseif init1>=n
    mess=sprintf(['Attention : init1 should be smaller than n. \n',...
        'It is set to n-1.']);
    fprintf('%s\n',mess);
    init1=n-1;
end


if nargout==3
    bsbsteps=options.bsbsteps;
    % Matrix BB will contain the units forming subset in each step (or in
    % selected steps) of the forward search. The first column contains
    % information about units forming subset at step init1.
    if isempty(bsbsteps)
        % Default for vector bsbsteps which indicates for which steps of the fwd
        % search units forming subset have to be saved
        if n<=5000
            bsbsteps = (init1:1:n)';
        else
            bsbsteps = [init1 init1+100-mod(init1,100):100:100*floor(n/100)]';
        end
        if coder.target('MATLAB')
            BB = NaN(n,length(bsbsteps),'single');
        else
            BB = NaN(n,length(bsbsteps));
        end
    elseif bsbsteps==0
        bsbsteps=(init1:n)';
        if coder.target('MATLAB')
            BB = NaN(n,n-init1+1,'single');
        else
            BB = NaN(n,n-init1+1);
        end
    else
        if min(bsbsteps)<init1
            if coder.target('MATLAB')
                warning('FSDA:FSMmmd:WrongInit','It is impossible to monitor the subset for values smaller than init');
            else
                disp('FSDA:FSMmmd:WrongInit','It is impossible to monitor the subset for values smaller than init');
            end
        end

        bsbsteps=bsbsteps(bsbsteps>=init1);

        if coder.target('MATLAB')
            BB = NaN(n,length(bsbsteps),'single');
        else
            BB = NaN(n,length(bsbsteps));
        end
    end
end


%  Un is a Matrix whose 2nd column:11th col contain the unit(s) just
%  included.
Un = cat(2 , (init1+1:n)' , NaN(n-init1,10));

%  mmd has two columns
%  1st col = dimension of the subset
%  2nd col min. Mahalanobis distances among the units
%  which do not belong to the subset
mmd=[(init1:n-1)' zeros(n-init1,1)];

% unit is the vector which will contain the units which enter subset at each
% step. It is initialized as a vector of zeros
if coder.target('MATLAB')
    unit=zeros(ini0,1,'int16');
else
    unit=zeros(ini0,1);
end

lunit=length(unit);

% If the centered initial subset is not full rank, there are no previous
% estimates which can be used and therefore the search cannot start.
if hasMiss==false
    Ybini=Y(bsb,:);
    Ybinic=bsxfun(@minus,Ybini,sum(Ybini,1)/ini0);
else
    Ybinic=zeros(ini0,v);
end
if hasMiss==false && rank(Ybinic)<v
    if coder.target('MATLAB')
        warning('FSDA:FSMmmd:NoFullRank','The supplied initial subset does not produce a full rank matrix');
    else
        disp('FSDA:FSMmmd:NoFullRank','The supplied initial subset does not produce a full rank matrix');
    end

    disp('FS loop will not be performed')
    mmd=NaN;
    Un=NaN;
    varargout={NaN};
else
    % ij = index which is linked with the columns of matrix BB. During the
    % search every time a subset is stored inside matrix BB ij increases by one
    ij=1;

    % Store the estimates and the distances from the latest full-rank
    % subset. They are used when bsbmfullrank=false and a later subset is
    % singular.
    lastym=zeros(1,v);
    lastMD=zeros(n,1);
    lastS=zeros(v,v);
    previousRankProblem=false;

    for mm = ini0:n
        % disp(mm)
        % Extract units forming subset
        if mm<=percn
            Yb=Y(bsb,:);
        else
            Yb=Y(bsbT,:);
        end

        % If required, store units forming subset at each step
        if (mm>=init1) && nargout==3

            if min(abs(mm-bsbsteps))==0
                % intersect(mm,bsbsteps)==mm
                if mm<=percn
                    BB(bsb,ij)=bsb;
                else
                    BB(bsbT,ij)=seq(bsbT);
                end
                ij=ij+1;
            end
        end
        if hasMiss==true

            % Run trimmed EM with missingness to estimate mu and Sigma.
            if mm<=percn
                idxPatternsb=idxPatterns(bsb);
            else
                idxPatternsb=idxPatterns(bsbT);
            end
            tem = mdEM(Yb,'Patterns',Patterns,'idxPatterns',idxPatternsb);
            ymCurrent=tem.loc;
            covYb=tem.cov;
            NoRankProblem=all(isfinite(covYb(:))) && rank(covYb)==v;

            if NoRankProblem
                ym=ymCurrent;
                a=chi2inv(mm/n,v);
                corr=(n./mm).*(chi2cdf(a,v+2));
                covYbRescaled=covYb/corr;

                % Compute adjusted partial squared distances for all units.
                [d2p, poss] = mdPartialMD(Y,ym,covYbRescaled);
                d2_adj1 = mdPartialMD2full(d2p,v,poss);

                % For monitoring use squared distances without the
                % consistency factor, as in the traditional implementation.
                MD=d2_adj1/corr;
            end

        else

            % ymCurrent and YbCentered refer to the actual subset at step mm.
            ymCurrent=sum(Yb,1)/mm;
            YbCentered=bsxfun(@minus,Yb,ymCurrent);
            NoRankProblem=rank(YbCentered)==v;

            if NoRankProblem
                ym=ymCurrent;
                Ym=bsxfun(@minus,Y,ym);

                % After a singular step S does not correspond to the subset
                % at step mm-1. Recompute it directly at the first subsequent
                % full-rank step; otherwise retain the fast updating formulae.
                if mm-lunit>v+1 && previousRankProblem==false

                    % Try the fast Sherman-Morrison updating/downdating
                    % formulae. In samples with repeated observations (for
                    % example, nonparametric bootstrap samples), the
                    % intermediate subset obtained after removing outgoing
                    % units can be singular even though the final subset at
                    % step mm is full rank. In that case a downdate
                    % denominator 1-z*S*z' is zero (or numerically too close
                    % to zero). The inverse of the intermediate cross-product
                    % matrix does not exist, so regularizing the denominator
                    % would not be a valid Sherman-Morrison update. Instead,
                    % abandon the fast update and recompute S directly from
                    % the current full-rank subset.
                    fastUpdateOK=true;
                    smTol=sqrt(eps);

                    % Find new S.
                    if lunit>1
                        if mm>percn || rankgap>nrepmin
                            unitoutT=oldbsbT & ~bsbT;
                            unitout=seq(unitoutT);
                        end

                        lunitout=length(unitout);
                        mi=sum(Y(unitout,:),1)/lunitout;

                        if mm>percn || rankgap>nrepmin
                            bsbrT=oldbsbT & bsbT;
                            mibsbr=sum(Y(bsbrT,:),1)/(mm-1-lunitout);
                        else
                            mibsbr=sum(Y(bsbr,:),1)/(mm-1-lunitout);
                        end

                        zi=sqrt(lunitout*(mm-1-lunitout)/(mm-1))*(mi-mibsbr);
                        Szi=S*zi';
                        smDen=1-zi*Szi;
                        if ~isfinite(smDen) || smDen<=smTol
                            fastUpdateOK=false;
                        else
                            S=S+Szi*(Szi')/smDen;
                        end

                        if fastUpdateOK && lunitout>1
                            for i=1:lunitout
                                zi=Y(unitout(i),:)-mi;
                                Szi=S*zi';
                                smDen=1-zi*Szi;
                                if ~isfinite(smDen) || smDen<=smTol
                                    fastUpdateOK=false;
                                    break
                                end
                                S=S+Szi*(Szi')/smDen;
                            end
                        end
                    else
                        lunitout=0;
                        mibsbr=meoldbsb;
                    end

                    % Add the units which entered the subset. The addition
                    % denominator 1+z*S*z' is positive for a positive-
                    % definite S, but guard it as well because S may have
                    % become numerically unstable during a preceding update.
                    if fastUpdateOK
                        mi=sum(Y(unit,:),1)/lunit;
                        zi=sqrt(lunit*(mm-1-lunitout)/(mm-1-lunitout+lunit))*(mi-mibsbr);
                        Szi=S*zi';
                        smDen=1+zi*Szi;
                        if ~isfinite(smDen) || smDen<=smTol
                            fastUpdateOK=false;
                        else
                            S=S-Szi*(Szi')/smDen;
                        end
                    end

                    if fastUpdateOK && lunit>1
                        for i=1:lunit
                            zi=Y(unit(i),:)-mi;
                            Szi=S*zi';
                            smDen=1+zi*Szi;
                            if ~isfinite(smDen) || smDen<=smTol
                                fastUpdateOK=false;
                                break
                            end
                            S=S-Szi*(Szi')/smDen;
                        end
                    end

                    % A finite Sherman-Morrison denominator is not by itself
                    % sufficient if accumulated roundoff has made S invalid.
                    if fastUpdateOK && all(isfinite(S(:)))
                        if n<30000
                            MD=(mm-1)*sum((Ym*S).*Ym,2);
                        else
                            MD=(mm-1)*sum(bsxfun(@times,mtimes(Ym,S),Ym),2);
                        end
                        if any(~isfinite(MD))
                            fastUpdateOK=false;
                        end
                    else
                        fastUpdateOK=false;
                    end

                    if ~fastUpdateOK
                        % Current YbCentered has already been verified to be
                        % full rank. Recompute the inverse and distances from
                        % this final subset rather than from a singular
                        % intermediate downdate.
                        if mm>percn
                            Ymb=Ym(bsbT,:);
                        else
                            Ymb=Ym(bsb,:);
                        end
                        [~,R]=qr(Ymb,0);
                        S=R\(R'\eye(v));
                        S=(S+S')/2;
                        u=Ym/R;
                        MD=(mm-1)*sum(u.^2,2);
                    end

                else
                    % Initial step, or first full-rank step following a
                    % singular subset: compute the inverse directly.
                    if mm>percn
                        Ymb=Ym(bsbT,:);
                    else
                        Ymb=Ym(bsb,:);
                    end
                    [~,R]=qr(Ymb,0);
                    S=R\(R'\eye(v));
                    S=(S+S')/2;
                    u=Ym/R;
                    MD=(mm-1)*sum(u.^2,2);
                end
            end
        end

        if NoRankProblem==false
            if mm==ini0
                if coder.target('MATLAB')
                    warning('FSDA:FSMmmd:NoFullRank',...
                        'The supplied initial subset does not produce a full rank covariance matrix');
                else
                    disp('FSDA:FSMmmd:NoFullRank','The supplied initial subset does not produce a full rank covariance matrix');
                end
                mmd=NaN;
                Un=NaN;
                varargout={NaN};
                return
            elseif bsbmfullrank==true
                % Find the block of units which keeps the centered subset
                % singular. Units outside the subset are considered in the
                % order induced by the latest valid Mahalanobis distances.
                bsbsing=seq;
                if mm>percn
                    bsbsing(1:mm)=seq(bsbT);
                else
                    bsbsing(1:mm)=bsb;
                end
                nsing=mm;

                if hasMiss==false
                    nclx=seq(~bsbT);
                    [~,ordnclx]=sort(lastMD(nclx));
                    nclx=nclx(ordnclx);
                    Ybx=Y(bsbsing(1:nsing),:);
                    for ix=1:length(nclx)
                        Ybb=[Ybx;Y(nclx(ix),:)];
                        ymbb=sum(Ybb,1)/size(Ybb,1);
                        if rank(bsxfun(@minus,Ybb,ymbb))==v
                            break
                        else
                            nsing=nsing+1;
                            bsbsing(nsing)=nclx(ix);
                            Ybx=Ybb;
                        end
                    end
                end
                bsbsing=bsbsing(1:nsing);

                if msg==1
                    if coder.target('MATLAB')
                        warning('FSDA:FSMmmd:NoFullRank','Rank problem in step %d.',mm);
                    else
                        fprintf('FSDA:FSMmmd: rank problem in step %.0f.\n',mm);
                    end
                    disp('The following observations produce a singular centered subset matrix:')
                    disp(bsbsing')
                end
                mmd=bsbsing;
                Un=NaN;
                varargout={NaN};
                return
            else
                if msg==1
                    fprintf('Centered subset matrix without full rank at step m=%.0f.\n',mm);
                    disp('Location and covariance estimates from the previous full-rank step are used.')
                end
                ym=lastym;
                S=lastS;
                MD=lastMD;
            end
        else
            % Update the stored estimates only after a valid fit.
            lastym=ym;
            lastMD=MD;
            if hasMiss==false
                lastS=S;
            end
        end
        previousRankProblem=~NoRankProblem;

        if mm<n

            % minMDmonitor is the minimum distance outside the actual
            % subset and is stored in mmd. It is not affected by eventual
            % constraints on the order in which units may enter.
            MDmod=MD;

            if mm>percn
                MDmod(bsbT)=Inf;
            else
                MDmod(bsb)=Inf;
            end
            minMDmonitor=min(MDmod);

            % MDsearch contains the distances used to construct the next
            % subset. Constrained units cannot enter before the final
            % length(constr) steps.
            MDsearch=MD;
            if ~isempty(constr) && mm<n-length(constr)
                MDsearch(constr)=Inf;
            end
            MDmod=MDsearch;
            if mm>percn
                MDmod(bsbT)=Inf;
            else
                MDmod(bsb)=Inf;
            end


            % oldbsbF=bsbF;
            oldbsb=bsb;
            oldbsbT=bsbT;
            % Take minimum distance of the units not belonging to subset
            [minMD,minMDindex(:)]=min(MDmod);

            % MDltminT = n x 1 Boolean vector which is true if corresponding MD is
            % smaller or equal minMD
            MDltminT=MDsearch<=minMD;

            % MDltminbsb = n x 1 Boolean vector (if m>percn) or
            % int32 vector containing the units which certainly remain inside subset
            % i.e. those which have a true in MDltminT and belong to previous subset
            if mm>percn
                MDltminbsb=MDltminT & oldbsbT;
            else
                MDltminbsb=MDltminT(oldbsb);
            end


            % Find number of units of old subset which have a MD <= minMD
            mmtry=sum(MDltminbsb);

            % rankgap is the difference between m+1 (size of new size) and
            % the number of units of old subset which have a distance <=
            % minMD. For example if rankgap is =3, three more units must be
            % added.
            rankgap=mm+1-mmtry;

            if rankgap==1
                % Just one new unit entered subset
                unit= minMDindex;

                % Compute new bsbT and new bsb
                if mm<=percn
                    % new bsb is equal to oldbsb plus unit which just entered
                    bsb=[oldbsb;unit];
                end
                % bsbT is equal to old bsbT after adding a single true in
                % correspondence of the unit which entered subset
                bsbT(minMDindex)=true;

            elseif rankgap>1 && rankgap <=nrepmin

                % MDmod is the vector of Mahalanobis distance which will have
                % a Inf in correspondence of the units of old subset which
                % had a MD smaller than minMD
                MDmod=MDsearch;


                % Find bsbrini, i.e. the vector which will contain the
                % units which remain in the subset in the next step
                % Note that bsbrini is defined using Boolean vector bsbT
                % when mm is greater than percn otherwise it uses numerical
                % vector bsb
                if mm<=percn
                    % bsbrini = vector containing the list of the units
                    % which certainly remain inside subset (i.e. those
                    % which have a MD smaller than minMD). In order to find
                    % bsbr we must check whether the k units which will be
                    % included were or not in the previous subset
                    bsbini=MDltminT(bsb);
                    bsbrini=bsb(bsbini);
                    % unitout = list of the units which potentially left
                    % subset. We say potentially because there are still k
                    % units to be included
                    % unitout=bsb(~bsbini);
                    unitout=bsb(~bsbini);
                    MDmod(bsbrini)=Inf;

                else
                    % bsbriniT = Boolean vector which is true if the
                    % corresponding unit belonged to previous subset and
                    % has a MD smaller than minMD. This vector is nothing
                    % but the Boolean version of bsbrini.
                    % bsbriniT=MDltminT & bsbT;
                    bsbriniT= MDltminbsb;
                    MDmod(bsbriniT)=Inf;

                end


                kk=1; zz=1;
                % In the following loop we add k units to form the new
                % subset of m+1 units Note that if the difference between
                % m+1 and the rank of the min outside subset is equal to rankgap,
                % than at most rankgap minima must be calculated to find
                % the the (m+1)-th order statistic
                for jj=1:rankgap

                    [~,minMDindex(:)]=min(MDmod);
                    % minMDindex = index of the unit which is about to
                    % enter subset. We check whether unit minMDindex
                    % belonged or not to previous subset If unit minMDindex
                    % belonged to previous subset than a true is added into
                    % vector bsbriniT and the unit is included in vector
                    % bsbradd If unit minMDindex did not belong to previous
                    % subset, than minMDindex is included in vector unitadd
                    if bsbT(minMDindex)
                        if mm<=percn
                            bsbradd(zz)=minMDindex;
                            zz=zz+1;
                            % Delete from vector unitout (containing the
                            % list of the units which went out of the
                            % subset) element minMDindex
                            unitout=unitout(unitout~=minMDindex);
                        else
                            bsbriniT(minMDindex)=true;
                        end
                    else
                        unitadd(kk)=minMDindex;
                        kk=kk+1;
                    end
                    % disp(posunit(posncl1))
                    MDmod(minMDindex)=Inf;
                end

                % unit = vector containing all units which enter the new subset
                % but did not belong to previous subset
                unit=unitadd(1:kk-1);
                % bsbr = vector containing all units which enter the new
                % subset and were also in the previous subset
                % bsb = units forming new subset.
                if mm<=percn
                    bsbr=[bsbrini;bsbradd(1:zz-1)];
                    bsb=[bsbr;unit];
                else
                    % After the instruction which follows bsbriniT
                    % will be exactly equal to bsbT
                    % Note that bsbT has been computed through the 3 following instructions
                    % -----------    bsbriniT=MDltminT & bsbT;
                    % -----------    bsbriniT(minMDindex)=true;
                    % -----------    bsbriniT(unit)=true;
                    bsbriniT(unit)=true;
                end



                % Compute bsbT (Boolean vector which identifies new subset)
                if mm<=percn
                    bsbT=zeron1;
                    bsbT(bsb)=true;
                else
                    bsbT=bsbriniT;
                end

            else %  rankgap>nrepmin

                % Old sorting
                %                 [~,MDsor]=sort(MD);
                %                 bsb=MDsor(1:mm+1);
                %                 bsbT=zeron1;
                %                 bsbT(bsb)=true;


                % New sorting based on quickselectFS
                [ksor]=quickselectFS(MDsearch,mm+1,minMDindex);
                bsbT=MDsearch<=ksor;

                if sum(bsbT)==mm+1
                    if mm<=percn
                        bsb=seq(bsbT);
                    end
                else
                    bsbmin=seq(MDsearch<ksor);
                    bsbeq=seq(MDsearch==ksor);

                    bsb=[bsbmin;bsbeq(1:mm+1-length(bsbmin))];

                    bsbT=zeron1;
                    bsbT(bsb)=true;
                end

                % unit = vector containing units which just entered subset;
                unit=find(bsbT & ~oldbsbT);

            end



            if (mm>=init1)

                % mmd contains minimum of Mahalanobis distances among
                % the units which are not in the subset at step m
                mmd(mm-init1+1,2)=sqrt(minMDmonitor);
            end


            % store mean of units forming old subset
            meoldbsb=ym;

            lunit=length(unit);

            if (mm>=init1)
                if (lunit<=10)
                    Un(mm-init1+1,2:(lunit+1))=unit;
                else
                    if msg==1
                        disp(['Warning: interchange greater than 10 when m=' int2str(mm)]);
                        disp(['Number of units which entered=' int2str(lunit)]);
                    end
                    Un(mm-init1+1,2:end)=unit(1:10);
                end
            end
        else
        end
    end

    if nargout==3
        varargout={BB};
    end

    if coder.target('MATLAB')

        % Plot minimum Mahalanobis distance with 1%, 50% and 99% envelopes
        if options.plots==1
            quant=[0.01;0.5;0.99];
            % Compute theoretical envelops for minimum Mahalanobis distance based on all
            % the observations for the above quantiles.
            [gmin] = FSMenvmmd(n,v,'prob',quant,'init',init1);
            plot(mmd(:,1),mmd(:,2));

            % Superimpose 1%, 99%, 99.9% envelopes based on all the observations
            lwdenv=2;
            % Superimpose 50% envelope
            line(gmin(:,1),gmin(:,3),'LineWidth',lwdenv,'LineStyle','--','Color','g','tag','env');
            % Superimpose 1% and 99% envelope
            line(gmin(:,1),gmin(:,2),'LineWidth',lwdenv,'LineStyle','--','Color',[0.2 0.8 0.4],'tag','env');
            line(gmin(:,1),gmin(:,4),'LineWidth',lwdenv,'LineStyle','--','Color',[0.2 0.8 0.4],'tag','env');

            xlabel('Subset size m');
            ylabel('Monitoring of minimum Mahalanobis distance');
        end
    end
end

end
%FScategory:MULT-Multivariate
