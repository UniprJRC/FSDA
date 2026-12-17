function out = FSMedaeasy(Y,bsb,varargin)
%FSMedaeasy is exactly equal to FSMeda but it is much less efficient
%
%
%<a href="matlab: docsearchFS('FSMedaeasy')">Link to the help function</a>
%
% Required input arguments:
%
% Y :           Input data. Matrix. n x v data matrix; n observations and v
%               variables. Rows of Y represent observations, and columns represent
%               variables. Missing values (NaN's) and infinite values
%               (Inf's) are allowed, since observations (rows) with missing
%               or infinite values will automatically be excluded from the
%               computations.
%               Data Types - single | double
% bsb :         Units forming subset. Vector. List of units forming the initial subset.
%               If bsb=0 (default) then the procedure starts with v units randomly
%               chosen else if bsb is not 0 the search will start with
%               m0=length(bsb).
%               Data Types - single | double
%
% Optional input arguments:
%
% init :       Point where to start monitoring required diagnostics. Scalar.
%              Note that if bsb is supplied, init>=length(bsb). If init is not
%              specified it will be set equal to floor(n*0.6).
%                 Example - 'init',50
%                 Data Types - double
%
% plots :    It specify whether it is necessary to produce the plots of the
%               monitoring of minMD.
%               Scalar. If plots=0 (default), all plots are suppressed.
%               If plots=1, a plot of the monitoring of minMD among
%               the units not belonging to the subset is produced on the
%               screen with 1 per cent, 50 per cent and 99 per cent
%               confidence bands.
%               If plots=2, the monitoring is also extended to the
%               centroid, which is tracked in the data scatterplot.
%               Example - 'plots',0
%               Data Types - double
%
%  msg  :       It controls whether to display or not messages
%               about great interchange on the screen. Scalar.
%               If msg==1 (default) messages are displyed on the screen
%               else no message is displayed on the screen.
%                 Example - 'msg',0
%                 Data Types - double
%
% scaled:     It controls whether to monitor scaled Mahalanobis distances.
%               Scalar.
%               If scaled=1  Mahalanobis distances
%               monitored during the search are scaled using ratio of determinant.
%               If scaled=2  Mahalanobis distances
%               monitored during the search are scaled using asymptotic consistency factor.
%               The default value is 0 that is Mahalanobis distances are
%               not scaled.
%                 Example - 'scaled',0
%                 Data Types - double
%
% nocheck     : It controls whether to perform checks on matrix Y.Scalar.
%               If nocheck is equal to 1 no check is performed on
%               matrix Y. As default nocheck=0.
%                 Example - 'nocheck',1
%                 Data Types - double
%
% Remark:       The user should only give the input arguments that have to
%               change their default value.
%               The name of the input arguments needs to be followed by
%               their value. The order of the input arguments is of no
%               importance.
%
%               Missing values (NaN's) and infinite values (Inf's) are
%               allowed, since observations (rows) with missing or infinite
%               values will automatically be excluded from the
%               computations.
%
% Output:
%
%         out:   structure which contains the following fields
%
%   out.MAL=        n x (n-init+1) = matrix containing the monitoring of
%               Mahalanobis distances.
%               1st row = distance for first unit;
%               ...;
%               nth row = distance for nth unit.
%    out.BB=        n x (n-init+1) matrix containing the information about the units belonging
%               to the subset at each step of the forward search.
%               1st col = indexes of the units forming subset in the
%               initial step;
%               ...;
%               last column = units forming subset in the final step (all
%               units).
%   out.mmd=        n-init x 3 matrix which contains the monitoring of minimum
%               MD or (m+1)th ordered MD  at each step of
%               the forward search.
%               1st col = fwd search index (from init to n-1);
%               2nd col = minimum MD;
%               3rd col = (m+1)th-ordered MD.
%   out.msr=        n-init+1 x 3 = matrix which contains the monitoring of
%               maximum MD or mth ordered MD.
%               1st col = fwd search index (from init to n);
%               2nd col = maximum MD;
%               3rd col = mth-ordered MD.
%    out.gap=       n-init+1 x 3 = matrix which contains the monitoring of
%               the gap (difference between minMD outside subset and max.
%               inside).
%               1st col = fwd search index (from init to n);
%               2nd col = min MD - max MD;
%               3rd col = (m+1)th ordered MD - mth ordered distance.
%   out.Loc=        (n-init+1) x (v+1) matrix containing the monitoring of
%               estimated of the means for each variable in each step of
%               the forward search.
%  out.S2cov=       (n-init+1) x (v*(v+1)/2+1) matrix containing the monitoring
%               of the elements of the covariance matrix in each step
%               of the forward search.
%               1st col = fwd search index (from init to n);
%               2nd col = monitoring of S(1,1);
%               3rd col = monitoring of S(1,2);
%               ...;
%               end col = monitoring of S(v,v).
%  out.detS=        (n-init+1) x (2) matrix containing the monitoring of
%               the determinant of the covariance matrix
%               in each step of the forward search.
%    out.Un=        (n-init) x 11 Matrix which contains the unit(s)
%               included in the subset at each step of the fwd search.
%               REMARK: in every step the new subset is compared with the
%               old subset. Un contains the unit(s) present in the new
%               subset but not in the old one Un(1,2) for example contains
%               the unit included in step init+1 Un(end,2) contains the
%               units included in the final step of the search
%     out.Y=        Original data input matrix
% out.class=    'FSMeda'
%
% See also FSMeda, FSMmmd.m, FSM.m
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
%
%<a href="matlab: docsearchFS('FSMedaeasy')">Link to the help function</a>
%
%$LastChangedDate:: 2018-06-08 01:27:40 #$: Date of the last commit

% Examples:


%{
    % FSMeda with all default options.
    % Run the FS on a simulated dataset by choosing an initial subset
    % formed by the three observations with the smallest Mahalanobis
    % Distance.
    n=100;
    v=3;
    m0=3;
    Y=randn(n,v);
    % Contaminated data
    Ycont=Y;
    Ycont(1:5,:)=Ycont(1:5,:)+3;
    [fre]=unibiv(Y);
    %create an initial subset with the 3 observations with the lowest
    %Mahalanobis Distance
    fre=sortrows(fre,4);
    bs=fre(1:m0,1);
    [out]=FSMedaeasy(Ycont,bs);
%}

%{
    %% FSMeda with optional arguments (minimum Mahalanobis distance monitoring).
    % Monitoring the evolution of minimum Mahalanobis distance.
    n=100;
    v=3;
    m0=3;
    Y=randn(n,v);
    % Contaminated data
    Ycont=Y;
    Ycont(1:5,:)=Ycont(1:5,:)+3;
    [fre]=unibiv(Y);
    %create an initial subset with the 3 observations with the lowest
    %Mahalanobis Distance
    fre=sortrows(fre,4);
    bs=fre(1:m0,1);
    [out]=FSMedaeasy(Ycont,bs,'plots',1);
%}

%{
    %% FSMeda with optional arguments (centroid position monitoring).
    % Monitoring the minimum Mahalanobis distance and the centroid position.
    % In this example the figures of minimum Mahalanobis distance are closed.

    Y=load('sixty_eighty.txt');
    G = 60*ones(140,1); 
    G(1:80)=80;
    n = size(Y,1);
    init = floor(n/2);

    % start from G80
    bs80 = [1,2,3];
    [out80]=FSMedaeasy(Y,bs80,'plots',2,'init',init,'scaled',1);
    close(findobj('tag','pl_mmd'));
    title('Start from G80','Fontsize',14);

    % start from G60
    bs60 = [81,82,83];
    [out60]=FSMedaeasy(Y,bs60,'plots',2,'init',init,'scaled',1);
    close(findobj('tag','pl_mmd'));
    title('Start from G60','Fontsize',14);

    % start in an optimal way automatically
    [fre]=unibiv(Y,'plots',0,'rf',0.5);
    fre=sortrows(fre,4);
    init=2;
    bs=fre(1:init,1);
    [out]=FSMedaeasy(Y,bs,'plots',2,'init',init,'scaled',1);
    close(findobj('tag','pl_mmd'));
    title('Start carefully chosen using unibiv','Fontsize',14);

%}

%{
    %% Example with the Swiss bank notes data.
    load('swiss_banknotes');
    Y=swiss_banknotes{:,:};
    [fre]=unibiv(Y);
    %create an initial subset with the 3 observations with the lowest
    %Mahalanobis Distance
    fre=sortrows(fre,4);
    m0=20;
    bs=fre(1:m0,1);
    [out]=FSMedaeasy(Y,bs,'plots',1,'init',30);
%}

%{
    % Example with the Emilia Romagna data.
    load('emilia2001')
    Y=emilia2001{:,:};
    [fre]=unibiv(Y);
    %create an initial subset with the 30 observations with the lowest
    %Mahalanobis Distance
    fre=sortrows(fre,4);
    m0=30;
    bs=fre(1:m0,1);
    [out]=FSMedaeasy(Y,bs,'init',100);
    % Minimum Mahalanobis distance
    % Compare the plot with Figure 1.12 p. 21, ARC (2004)
    mmdplot(out,'ylimy',[6 14])
    % Analysis of the last 16 units to enter the forward search
    % Compare the results with Table 1.3 p. 21
    disp(out.Un(end-15:end,:));
%}


%{
    % Example with the Emilia Romagna data (all variables).
    load('emilia2001')
    Y=emilia2001{:,:};
    % Replace zeros with min values for variables specified in sel
    sel=[6 10 12 13 19 21];
    for i=sel
        Y(Y(:,i)==0,i)=min(Y(Y(:,i)>0,i));
    end
    % Modify variables y16 y23 y25 y26
    sel=[16 23 25 26];
    sel=[25 26];
    Y1=Y;
    Y1(:,sel)=100-Y1(:,sel);
                        
    la0demo=[0.5,0.25,0,1,0.25,0,0,0.25,0.5];
    la0weal=[0.25,0.5,0.5,1,1,0.5,-1/3,0.25,0.25,-1];
    la0work=[0.25,0,1,0,0,0.25,1,1,1];
    la0C2=[la0demo(1:5) la0work(1:4) la0demo(6:9) la0weal la0work(5:9)];
    Y1tr=normBoxCox(Y1,1:28,la0C2);
    [fre]=unibiv(Y1tr);
    %create an initial subset with the 30 observations with the lowest
    %Mahalanobis Distance
    fre=sortrows(fre,4);
    m0=30;
    bs=fre(1:m0,1);
    [out]=FSMeda(Y1tr,bs,'init',100,'scaled',1);
    % Minimum Mahalanobis distance
    [out]=FSMedaeasy(Y1tr,bs,'init',100);
    mmdplot(out,'ylimy',[5 26])
    
    standard=struct;
    standard.ylim=[4 17];
    malfwdplot(out,'standard',standard);
%}


%% Beginning of code

% Input parameters checking
%chkinputM does not do any check if option nocheck=1
nnargin=nargin;
vvarargin=varargin;
[Y,n,v] = aux.chkinputM(Y,nnargin,vvarargin); 

if any(ismissing(Y),"all")
    hasMiss=true;
else
    hasMiss=false;
end


if nargin<2
    error('FSDA:FSMeda:missingInputs','Initial subset is missing')
end

seq=(1:n)';
one=ones(n,1);

hdef=floor(n*0.6);
options=struct('init',hdef,'plots',0,'msg',1,'scaled',0,'nocheck',0);

[varargin{:}] = convertStringsToChars(varargin{:});
UserOptions=varargin(1:2:length(varargin));
if ~isempty(UserOptions)
    % Check if number of supplied options is valid
    if length(varargin) ~= 2*length(UserOptions)
        error('FSDA:FSMeda:WrongInputOpt','Number of supplied options is invalid. Probably values for some parameters are missing.');
    end
    % Check if user options are valid options
    aux.chkoptions(options,UserOptions)
end

%init1=options.init;
if nargin > 2
    % Write in structure 'options' the options chosen by the user
    for i=1:2:length(varargin)
        options.(varargin{i})=varargin{i+1};
    end
end

scaled=options.scaled;

% And check if the optional user parameters are reasonable.

if bsb==0
    Ra=1; nwhile=1;
    while and(Ra,nwhile<100)
        % Extract a random sample of size v+1
        bsb=randsample(n,v+1);
        % Check if the var-cov matrix of the random sample is full (i.e =v)
        Ra=(rank(cov(Y(bsb,:)))<v);
        nwhile=nwhile+1;
    end
    if nwhile==100
        warning('FSDA:FSMeda:NoFullRank','Unable to randomly sample full rank matrix');
    end
else
end

ini0=length(bsb);

% check init
init1=options.init;
msg=options.msg;

if  init1 <v+1
    mess=sprintf(['Attention : init1 should be larger than v. \n',...
        'It is set to v+1.']);
    fprintf('%s\n',mess);
    init1=v+1;
elseif init1<ini0
    mess=sprintf(['Attention : init1 should be >= length of supplied subset. \n',...
        'It is set equal to ' num2str(length(bsb)) ]);
    fprintf('%s\n',mess);
    init1=ini0;
elseif init1>=n
    mess=sprintf(['Attention : init1 should be smaller than n. \n',...
        'It is set to n-1.']);
    fprintf('%s\n',mess);
    init1=n-1;
end


% Initialize matrix which will contain the units forming subset in each
% step of the fwd search
BB=NaN(n,n-init1+1);

% Initialize matrix which will contain the MD monitored in each
% step of the fwd search
MAL=NaN(n,n-init1+1);

% Initialize matrix which will contain the means of the variables monitored in
% each step
loc=cat(2,(init1:n)',NaN(n-init1+1,v));

%  Un is a Matrix whose 2nd column:11th col contains the unit(s) just
%  included.
Un = cat(2,(init1+1:n)',NaN(n-init1,10));

%  mmd has three columns
%  1st col = dimension of the subset
%  2nd col min. MD among the units ont belonging to the subset
%  3rd col (m+1) ordered MD
mmd=[(init1:n-1)' zeros(n-init1,2)];

%  msr has three columns
%  1st col = dimension of the subset
%  2nd col max. MD among the units  belonging to the subset
%  3rd col m-th ordered MD
msr=[(init1:n)' zeros(n-init1+1,2)];

%  msr has three columns
%  1st col = dimension of the subset
%  2nd col min. MD among the units not belonging to the subset - max inside
%  3rd col (m+1)-th ordered MD - m-th ordered MD
gap=mmd;

% Initialize matrix which contains the monitoring of the elements of the
% covariance matrix in each step
S2cov=[(init1:n)' zeros(n-init1+1,0.5*v*(v+1))];

% Initialize matrix which contains the monitoring of the determinant and of the
% trace of the covariance matrix in each step
% 2nd col = determinant
% 3rd col = trace
detS=msr;

% Initialize the matrix which contains the values of MD
mala=[seq zeros(n,1)];

% if (rank(Y(bsb,:))<v) TODO
%     warning('FSDA:FSMedaeasy:NoFullRank','The supplied initial subset is not full rank matrix');
%     disp('FSMedaeasy:message: FS loop will not be performed');
%     out=struct;
% else
    % this is to monitor the centroid position
    if options.plots==2 && v==2
        figure;
        plot(Y(:,1),Y(:,2),'o');

        % include specified tag in the current plot
        set(gcf,'tag','pl_centroid');
        set(gcf,'Name', 'Monitoring the centroid position', 'NumberTitle', 'off');

        hold on;
    end

    for mm = ini0:n

        % select subset
        Yb=Y(bsb,:);

        if hasMiss==true
   
            % run EM with missingness to estimate mu and Sigma
            tem = mdEM(Yb);

            ym  = tem.loc;
            covYb = tem.cov;

                        a=chi2inv(mm/n,v);
            corr=(n./mm).*(chi2cdf(a,v+2));
            covYbRescaled=covYb/corr;

            % compute adjusted partial squared distances for ALL units
            [d2p, poss] = mdPartialMD(Y, ym, covYbRescaled);
            % rescaled MD for all units
            d2_adj1 = mdPartialMD2full(d2p, v, poss);
            
            d2_adj=d2_adj1/corr;
            %% MD distances without consistency factor
            % d2_adj=d2_adj*corr;

            % For monitoring we use sqrt distance like FSMeda
            % Note that similarly to traditional implementation we do not use a
            % rescaled cov. matrix
            mala(:,2) = sqrt(d2_adj);

            if scaled==1
                covYb=covYb*corr;
                detcovYb=det(covYb);
                mala(:,2)=mala(:,2)*(detcovYb^(1/(2*v)));
            end
        else

            % Find vector of means inside subset.
            % Note that ym is a row vector
            ym=mean(Yb);

            % this is to monitor the centroid position
            if options.plots==2 && v==2
                if ~mod(mm,20) || mm==1
                    text(ym(1),ym(2),num2str(mm),'FontSize',18);
                else
                    plot(ym(1),ym(2),'r*');
                end
            end

            % Squared Mahalanobis distances computed using QR decomposition
            Ym=Y-one*ym;
            [~,R]=qr(Ym(bsb,:),0);


            % Remark: u=(Ym/R)' should be much faster than u=inv(R')*Ym';
            u=(Ym/R)';
            % Compute Mahalanobis distances
            mala(:,2)=sqrt(((mm-1)*sum(u.^2,1)))';
         
            covYb=cov(Yb);

            if scaled==1
                detcovYb=det(covYb);
                mala(:,2)=mala(:,2)*(detcovYb^(1/(2*v)));
            end
        end


        if (mm>=init1)
            BB(bsb,mm-init1+1)=bsb;

            % Store the means
            loc(mm-init1+1,2:end)=ym;

            % Store the trace and the determinant
            if scaled==1
                detS(mm-init1+1,2:end)=[detcovYb sum(diag(covYb))];
            else
                               detS(mm-init1+1,2:end)=[det(covYb) sum(diag(covYb))];
            end

            % Store the elements of the covariance matrix
            aco=triu(covYb);
            aco=aco(abs(aco(:))>1e-15);
            S2cov(mm-init1+1,2:end)=aco';

            % Store MD inside matrix MAL
            MAL(:,mm-init1+1)=mala(:,2);
        end

        zs=sortrows(mala,2);

        if mm>=init1
            % Store max and mmth ordered MD
            msr(mm-init1+1,2:3)= [max(mala(bsb,2)) zs(mm,2)];
        end


        if mm<n
            % eval('mm');

            if (mm>=init1)
                ncl=setdiff(seq,bsb);
                sncl=sortrows(mala(ncl,2));
                % store minMD and (m+1)th MD
                mmd(mm-init1+1,2:3)=[sncl(1) zs(mm+1,2)];
                % store gap
                gap(mm-init1+1,2:3)=mmd(mm-init1+1,2:3)-msr(mm-init1+1,2:3);
            end



            % store units forming old subset in vector oldbsb
            oldbsb=bsb;

            % the dimension of subset increases by one unit.
            % vector bsb contains the indexes corresponding to the units of
            % the new subset
            bsb=zs(1:mm+1,1);

            if (mm>=init1)
                unit=setdiff(bsb,oldbsb);
                if (length(unit)<=10)
                    Un(mm-init1+1,2:(length(unit)+1))=unit;
                else
                    if msg==1
                        disp(['Warning: interchange greater than 10 when m=' int2str(mm)]);
                        disp(['Number of units which entered=' int2str(length(unit))]);
                    end
                    Un(mm-init1+1,2:end)=unit(1:10);
                end
            end
        end
    end % close FS loop


    if scaled==1
        % Scale distances with ratio of determinants
        detcovY=(detcovYb^(1/(2*v)));
        % Rescale MD
        MAL=MAL/detcovY;
        % Rescale minimum MD
        mmd(:,2:3)=mmd(:,2:3)/detcovY;
        % Rescale max MD
        msr(:,2:3)=msr(:,2:3)/detcovY;
    elseif scaled==2
        % Scale distances with asymptotic consistency factor
        mm=init1:n;
        a=chi2inv(mm/n,v);
        corr=sqrt((n./mm).*(chi2cdf(a,v+2)));
        MAL=bsxfun(@times,MAL,corr);
        mmd(:,2:3)=bsxfun(@times,mmd(:,2:3),corr(2:end)');
        % Rescale max MD
        msr(:,2:3)=bsxfun(@times,msr(:,2:3),corr');

    end


    % Plot minimum Mahalanobis distance with 1%, 50% and 99% envelopes
    if options.plots==1 || options.plots==2
        figure;
        quant=[0.01;0.5;0.99];
        % Compute theoretical envelops for minimum Mahalanobis distance based on all
        % the observations for the above quantiles.
        [gmin] = FSMenvmmd(n,v,'prob',quant,'init',init1,'scaled',scaled);
        plot(mmd(:,1),mmd(:,2),'tag','data_mmd');

        % include specified tag in the current plot
        set(gcf,'tag','pl_mmd');
        set(gcf,'Name', 'Monitoring of Minimum Mahalnobis distance', 'NumberTitle', 'off');

        % Superimpose 1%, 99%, 99.9% envelopes based on all the observations
        lwdenv=2;
        % Superimpose 50% envelope
        line(gmin(:,1),gmin(:,3),'LineWidth',lwdenv,'LineStyle','--','Color','g','tag','env');
        % Superimpose 1% and 99% envelope
        line(gmin(:,1),gmin(:,2),'LineWidth',lwdenv,'LineStyle','--','Color',[0.2 0.8 0.4],'tag','env');
        line(gmin(:,1),gmin(:,4),'LineWidth',lwdenv,'LineStyle','--','Color',[0.2 0.8 0.4],'tag','env');

        xlabel('Subset size m');
        if scaled==1
            ylabel('Monitoring of scaled minimum Mahalanobis distance');
        else
            ylabel('Monitoring of minimum Mahalanobis distance');
        end

    end



    % Divide each column of detS by the final value at the end of the search
    detS(:,2)=detS(:,2)/detS(end,2);
    detS(:,3)=detS(:,3)/detS(end,3);

    out.MAL=MAL;
    out.BB=BB;
    out.msr=msr;
    out.mmd=mmd;
    out.gap=gap;
    out.S2cov=S2cov;
    out.detS=detS;
    out.Un=Un;
    out.Y=Y;
    out.Loc=loc;
    out.class='FSMeda';
%end

end
%FScategory:MULT-Multivariate
