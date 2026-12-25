function buildmexQuickselect(outdir)
%buildmexQuickselect compiles and checks toolbox/+aux/quickselect*mex.c on this computer.
%
%   buildmexQuickselect           writes the mex files in toolbox/+aux
%   buildmexQuickselect(outdir)   writes them in outdir/+aux and copies them in outdir
%
% It stops with an error if a file does not compile or gives a wrong result.
% Used by .github/workflows/build-mex.yml; it also runs on a Mac.

src = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'toolbox', '+aux');
if nargin < 1, dest = src; else, dest = fullfile(outdir, '+aux'); end
if ~exist(dest, 'dir'), mkdir(dest); end

files = dir(fullfile(src, 'quickselect*mex.c'));
if isempty(files), error('No source file in %s', src); end
clear mex %#ok<CLMEX>
for i = 1:numel(files)
    mex('-outdir', dest, fullfile(src, files(i).name));
end
addpath(fileparts(dest)); rehash

for i = 1:numel(files)
    [~, name] = fileparts(files(i).name);
    file = fullfile(dest, [name '.' mexext]);
    if ~exist(file, 'file'), error('%s was not created.', file); end
    checkmex(name);
    if nargin > 0, copyfile(file, outdir); end
    fprintf('%-28s compiled and checked: %s\n', name, file);
end
end

% -------------------------------------------------------------------------
function checkmex(name)
% Compares the mex with the solution found by sort, with and without ties.
f = str2func(['aux.' name]);
signed = ~isempty(strfind(name, 'FSnw')); %#ok<STREMP>
for i = 1:2000
    n = ceil(200*rand); D = randn(n,1); kini = ceil(n*rand);
    if mod(i,2), D = round(2*D); end           % ties
    D0 = D + 0;                                % copy, to check that D is not changed
    if strcmp(name, 'quickselectFSmex')
        k = ceil(n*rand); s = sort(D);
        [a, Dr] = f(D, k);
        ok = a == s(k) && f(D, k, kini) == a && Dr(k) == a && isequal(sort(Dr), s);
    else
        W = rand(n,1) + 1e-3; p = rand;
        if signed, W = W.*sign(rand(n,1) - 0.4); end
        [z, j] = sort(sign(W).*D); c = cumsum(abs(W(j)));
        sol = z(find(c >= p*c(end), 1));       % definition of weighted quantile
        [a, b, k, Dr, Wr] = f(D, W, p);
        [a1, b1] = f(D, W, p, 0, kini);
        ok = sign(b)*a == sol && sign(b1)*a1 == sol && Dr(k) == a && Wr(k) == b && ...
            isequal(sortrows([Dr Wr]), sortrows([D W]));
    end
    if ~ok || ~isequal(D, D0), error('%s: wrong result in test %d (n = %d).', name, i, n); end
end
end
