function buildmexQuickselect(outdir, files)
%buildmexQuickselect compiles C files of FSDA on this computer, and checks those of quickselectFS
%
%   buildmexQuickselect                 all the C files, compiled next to their sources
%   buildmexQuickselect(outdir)         all the C files, compiled in outdir
%   buildmexQuickselect(outdir, files)  only these: a cell of paths from the main folder of FSDA,
%                                       for example {'toolbox/+aux/quickselectFSmex.c'}
%
% "All the C files" are those of toolbox/+aux, and DfM.C of toolbox/utilities_stat/private.
% It stops with an error if a file does not compile or gives a wrong result.
% The files of the quickselectFS family are checked by the function checkmex below.
% Another file, say newmex.c, is checked by check_newmex.m, if it is in the folder
% of this function. Without it the file is only compiled, and "NOT CHECKED" is printed.
% Used by .github/workflows/build-mex.yml; it also runs on a Mac.

root = fileparts(fileparts(mfilename('fullpath')));
if nargin < 2
    d = dir(fullfile(root, 'toolbox', '+aux', '*.c'));
    files = [strcat('toolbox/+aux/', {d.name}), {'toolbox/utilities_stat/private/DfM.C'}];
end

tmp = tempname;
mkdir(tmp);
clear mex %#ok<CLMEX>

for i = 1:numel(files)
    [folder, name] = fileparts(files{i});
    src = fullfile(root, files{i});
    inaux = strcmp(folder, 'toolbox/+aux');

    % Folder of the compiled file. It is +aux, so that the mex can be called as aux.name
    if nargin < 1
        dest = fileparts(src);
    elseif inaux
        dest = fullfile(outdir, '+aux');
    else
        dest = outdir;
    end
    if ~exist(dest, 'dir')
        mkdir(dest);
    end

    % The extension .C would be taken as C++ by some compilers
    if ~strcmp(src(end-1:end), '.c')
        csrc = fullfile(tmp, [name '.c']);
        copyfile(src, csrc);
        src = csrc;
    end

    % Compile
    mex('-outdir', dest, src);
    file = fullfile(dest, [name '.' mexext]);
    if ~exist(file, 'file')
        error('%s was not created.', file);
    end

    % Check the compiled file
    if inaux
        addpath(fileparts(dest));
    end
    rehash
    if strncmp(name, 'quickselectFS', 13)
        checkmex(name);
        result = 'compiled and checked';
    elseif exist(['check_' name], 'file')
        feval(['check_' name]);
        result = 'compiled and checked';
    else
        result = 'compiled, NOT CHECKED';
    end

    % The files to download are all in outdir
    if nargin > 0 && inaux
        copyfile(file, outdir);
    end
    fprintf('%-28s %s\n', name, result);
end
rmdir(tmp, 's');
end

% -------------------------------------------------------------------------
function checkmex(name)
% Compares the mex with the solution found by sort, in 2000 random problems
f = str2func(['aux.' name]);
signed = ~isempty(strfind(name, 'FSnw')); %#ok<STREMP>

for i = 1:2000
    n = ceil(200*rand);
    D = randn(n,1);
    if mod(i,2) == 1
        D = round(2*D);                        % repeated values
    end
    W = rand(n,1) + 1e-3;
    if mod(i,3) == 0
        W = exp(5*D);                          % weights that activate the halving rule
    end
    k = ceil(n*rand);
    kini = ceil(n*rand);
    p = 0.01 + 0.98*rand;
    D0 = D + 0;                                % copy, to check that D is not changed

    switch name
        case {'quickselectFSmex', 'quickselectFSfastmex'}
            s = sort(D);
            [a, Dr] = f(D, k);
            a1 = f(D, k, kini);
            ok = a == s(k) && a1 == s(k) && Dr(k) == a && isequal(sort(Dr), s);

        case 'quickselectFSEasymex'            % it reorders its input, so it receives a copy
            s = sort(D);
            a = f(D+0, n, k-1);
            ok = a == s(k);

        case 'quickselectFSwEasymex'           % the same, and the weights must sum to 1
            W = W/sum(W);
            a = f(D+0, W+0, p, n);
            ok = any(D == a) && sum(W(D < a)) <= p + 1e-10 && sum(W(D <= a)) >= p - 1e-10;

        otherwise                              % weighted selection, also with negative weights
            if signed
                W = W.*sign(rand(n,1) - 0.4);
            end
            % Solution from the definition of weighted quantile
            [z, j] = sort(sign(W).*D);
            c = cumsum(abs(W(j)));
            sol = z(find(c >= p*c(end), 1));
            [a, b, k, Dr, Wr] = f(D, W, p);
            [a1, b1] = f(D, W, p, 0, kini);
            ok = sign(b)*a == sol && sign(b1)*a1 == sol && Dr(k) == a && Wr(k) == b && ...
                isequal(sortrows([Dr Wr]), sortrows([D W]));
    end

    if ~ok || ~isequal(D, D0)
        error('%s: wrong result in test %d (n = %d).', name, i, n);
    end
end
end
