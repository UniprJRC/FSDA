function out=CorAna(N, varargin)
%CorAna performs correspondence analysis
%
% Correspondence analysis is a statistical technique that provides a
% graphical representation of contingency tables.
% The function also deals with "supplementary points", that is, additional
% rows and columns that have meaningful profiles that are projected onto
% the low-dimensional subspace, and their positions relative to the active
% elements are determined. The typical results consist of a set of
% eigenvalues, a table with the row coordinates, and a table with the
% column coordinates. The eigenvalues provide information of the
% variability in the data. The row coordinates provide information about
% the structure of the rows in the analyzed table. The column coordinates
% provide information about the structure of the columns in the analyzed
% table.
%
%<a href="matlab: docsearchFS('CorAna')">Link to the help function</a>
%
%  Required input arguments:
%
%       N    :    Contingency table (default) or n-by-2 input dataset.
%                 2D Array or Table.
%                 2D array or table or timetable which contains the input contingency
%                 table (say of size I-by-J) or the original data matrix X.
%                 In this last case N=crosstab(X(:,1),X(:,2)), as default
%                 procedure assumes that the input is a contingency table.
%
%  Optional input arguments:
%
%       k    :  Number of dimensions to retain. Scalar.
%               Scalar which contains the number of dimensions to retain.
%               The default value of k is 2.
%               Example - 'k',3
%               Data Types - double
%
%       Lr   :  Vector of row labels. Cell.
%               Cell containing the labels of the rows of the input
%               contingency matrix N. This option is unnecessary if N is a
%               table, because in this case Lr=N.Properties.RowNames;
%               Example - 'Lr',{'a' 'b' 'c'}
%               Data Types - cell array of strings
%
%       Lc   :  Vector of column labels. Cell.
%               Cell containing the labels of the columns of the input
%               contingency matrix N. This option is unnecessary if N is a
%               table, because in this case Lc=N.Properties.VariableNames;
%               Example - 'Lc',{'c1' c2' 'c3' 'c4'}
%               Data Types - cell array of strings
%
%       Sup  :  Structure containing indexes or names of supplementary rows
%               or columns. Structure. Structure with the following fields.
%               Sup.r = vector containing row indexes or vector of cell
%                       array of strings or table or 2D numeric array,
%                       containing supplementary rows.
%                       If indexes or cell array of strings are supplied in
%                       a vector, we assume that supplementary rows belong
%                       to contingency table N. For example:
%                       - if Sup.r=[2 5] (that is, Sup.r is a numeric vector
%                         which contains row indexes) we use rows 2 and 5
%                         of the input contingency table as supplementary
%                         rows.
%                       - if Sup.r={'Junior-Managers' 'Senior-Employees'}
%                         (that is, Sup.r is a cell array of strings) we use
%                         rows named 'Junior-Managers' and
%                         'Senior-Employees' of the input contingency table
%                         as supplementary rows. Of course the length of
%                         Sup.r must be smaller than the number of rows of
%                         the contingency matrix divided by 2.
%                      - if Sup.r is a table, or a 2D array,
%                         supplementary rows do not belong to N. Note that
%                         if Sup.r is a table, the labels of the rows are
%                         taken directly from the table. If, on the other
%                         hand, Sup.r is a matrix, the names of the rows
%                         of the supplementary units can be given using
%                         Sup.Lr as a cell array of strings.
%              Sup.Lr = cell array of strings containing the labels of the
%                       supplementary units if Sup.r is a 2D numeric array.
%               Sup.c = vector containing column indexes or vector of cell
%                       array of strings or table or 2D numeric array
%                       used as supplementary columns, or table or 2D
%                       numeric array containing supplementary rows.
%                       If indexes or cell array of strings are supplied in
%                       a vector, we assume that supplementary columns belong
%                       to contingency table N. For example:
%                       - If Sup.c = [2 3] (that is, Sup.c is a
%                       numeric vector that contains column indexes), we use
%                       columns 2 and 3 of the input contingency table as
%                       supplementary columns.
%                       - If Sup.c = {'Smokers' 'NonSmokers'}
%                        (that is, Sup.c is a cell array of strings), we use
%                        columns of the contingency table labeled
%                        'Smokers' and 'NonSmokers' of the input
%                        contingency table N as supplementary columns.
%                        Of course the length of Sup.c must be smaller than
%                        the number of columns of the contingency matrix
%                        divided by 2.
%                       - If Sup.c is a table, or a 2D array,
%                         supplementary columns do not belong to N. Note that
%                         if Sup.c is a table, the labels of the columns are
%                         taken directly from the table. If, on the other
%                         hand, Sup.c is a matrix, the names of the columns
%                         of the supplementary units can be given using
%                         Sup.Lc as a cell array of strings.
%              Sup.Lc = cell array of strings containing the labels of the
%                       supplementary units, if Sup.c is a 2D numeric array.
%                       Example - 'Sup', Sup=struct; Sup.c={'c2' 'c4'}
%                       Data Types - struct
%                       REMARK: The default value of Sup is a missing
%                       value;
%                       that is, we assume that there are no supplementary
%                       rows or columns.
%
% datamatrix  : Data matrix or contingency table. Boolean. If
%               datamatrix is true, the first input argument N is forced to
%               be interpreted as a data matrix; else, if the input argument
%               is false, N is treated as a contingency table. The default
%               value of datamatrix is false; that is, the procedure
%               automatically considers N as a contingency table (in array
%               or table format). If datamatrix is true, N can be an array
%               or a table of size n-by-2. Note that if N has more than two
%               columns, correspondence analysis is based on the first two
%               columns of N (and a warning is produced).
%               Example - 'datamatrix',true
%               Data Types - logical
%
%       plots : Plot on the screen. Scalar or structure.
%               If plots = 1, a plot that shows the principal
%               coordinates of rows and columns is shown on the screen. If
%               plots is a structure, it may contain the following fields:
%               plots.alpha = type of plot, scalar in the interval [0 1] or
%               a string identifying the type of coordinates to use in the
%               plot.
%               If $plots.alpha='rowprincipal'$ the row points are in
%                   principal coordinates and the column coordinates are
%                   standard coordinates. Distances between row points are
%                   (approximated) chi-squared distances
%                   (row-metric-preserving). The position of the row points
%                   is at the weighted average of the column points.
%                   Note that 'rowprincipal' can also be specified by setting
%                   plots.alpha=1.
%               If $plots.alpha='colprincipal'$, the column
%                   coordinates are referred to as principal coordinates
%                   and the row coordinates as standard coordinates.
%                   Distances between column points are (approximated)
%                   chi-squared distances (column-metric-preserving). The
%                   position of the column points is at the weighted
%                   average of the row points.
%                   Note that 'colprincipal' can also be
%                   specified by setting plots.alpha=0.
%               If $plots.alpha='symbiplot'$, the row and column coordinates
%                   are scaled similarly. The sum of weighted squared
%                   coordinates for each dimension is equal to the
%                   corresponding singular values. These coordinates are often
%                   called symmetrical coordinates. This representation is
%                   particularly useful if one is primarily interested in
%                   the relationships between categories of row and column
%                   variables rather than in the distances among rows or
%                   among columns. 'symbiplot' can also be specified by
%                   setting plots.alpha=0.5;
%               If $plots.alpha='bothprincipal'$, both the rows and columns
%                   are depicted in principal coordinates. Such a plot is
%                   often referred to as a symmetrical plot or French
%                   symmetrical model. Note that such a symmetrical plot
%                   does not provide a feasible solution in the sense that
%                   it does not approximate matrix
%                   $D_r^{-0.5}(P-rc')D_c^{-0.5}$.
%              plots.FontSize = scalar, which specifies the font size of row
%                   (column) labels. The default value is 10.
%              plots.MarkerSize = scalar, which specifies the marker size
%                   of symbols associated with rows or columns. The default
%                   value is 10.
%                 Example - 'plots',1
%                 Data Types - scalar double | struct
%
%  dispresults :  Display results on the screen. Boolean.
%                 If dispresults is true (default), it is possible to see on the
%                 screen all the summary results of the analysis.
%                 Example - 'dispresults',false
%                 Data Types - Boolean
%        d1    :  Dimension to show on the horizontal axis. Positive
%                 integer. Positive integer in the range 1, 2, .., K which
%                 indicates the dimension to show on the x axis. The
%                 default value of d1 is 1.
%                 Example - 'd1',2
%                 Data Types - single | double
%        d2    :  Dimension to show on the vertical axis. Positive
%                 integer. Positive integer in the range 1, 2, .., K which
%                 indicates the dimension to show on the y axis. The
%                 default value of d2 is 2.
%                 Example - 'd2',3
%                 Data Types - single | double
%
%  Output:
%
%  out :     A structure containing the following fields:
%
%
% 		out.Lr         =  cell of length $I$ containing the labels of
%                         active rows (i.e., the rows that participated in
%                         the fit).
% 		out.Lc         =  cell of length $J$ containing the labels of
%                         active columns (i.e., the columns that participated in
%                         the fit).
% 		out.N         =   $I$-by-$J$-array containing contingency table
%                         referred to active rows and active columns (i.e.,
%                         referred to the rows/columns that participated
%                         in the fit). The $(i,j)$-th element is equal to
%                         $n_{ij}$,
%                         $i=1, 2, \ldots, I$ and $j=1, 2, \ldots, J$. The
%                         sum of the elements of out.P is $n$ (the grand
%                         total).
% 		out.Ntable    =   Same as out.N, but in table format (with row and
%                         column names).
%                         This output is present just if your MATLAB
%                         version is not<2013b.
% 		out.I         =   Number of active rows of contingency table.
% 		out.J         =   Number of active columns of contingency table.
% 		out.n         =   Grand total. out.n is equal to sum(sum(out.N)).
%                         This is the number of observations.
% 		out.Nhat      =   $I$-by-$J$-array containing contingency table
%                         referred to active rows (i.e., referred to the rows that
%                         participated in the fit) under the independence hypothesis.
%                         The $(i,j)$-th element is equal to $n_{i.}n_{.j}/n$,
%                         $i=1, 2, \ldots, I$ and $j=1, 2, \ldots, J$. The
%                         sum of the elements of out.Nhat is $n$ (the grand
%                         total).
% 		out.Nhattable =   Same as out.Nhat, but in table format (with row and
%                         column names).
% 		out.P         =   $I$-by-$J$-array containing correspondence matrix
%                         (proportions). The $(i,j)$-th element is equal to
%                         $n_{ij}/n$, $i=1, 2, \ldots, I$ and $j=1, 2,
%                         \ldots, J$. The sum of the elements of out.P is 1.
% 		out.Ptable    =   Same as out.P, but in table format (with row and
%                         column names).
%                         This output is present just if your MATLAB
%                         version is not<2013b.
% 		out.r         =   Vector of length $I$ containing row masses.
%                         \[
%                           r=(f_{1.},	f_{2.}, \ldots, f_{I.})'
%                         \]
%                         $r$ is also the centroid of column profiles.
% 		out.Dr        =   Square matrix of size $I$ containing on the
%                         diagonal the row masses. This is matrix $D_r$.
%                         \[
%                           D_r=diag(r)
%                         \]
% 		out.c         =   Vector of length $J$ containing column masses.
%                         \[
%                           c=(f_{.1},	f_{.2}, \ldots, f_{.J})'
%                         \]
%                         $c$ is also the centroid of row profiles.
% 		out.Dc        =   Square matrix of size $J$ containing on the
%                         diagonal the column masses. This is matrix $D_c$.
%                         \[
%                           D_c=diag(c)
%                         \]
% 	 out.ProfilesRows =   $I$-by-$J$-matrix containing row profiles.
%                         The $i,j$-th element of this matrix is given by
%                         $f_{ij}/f_{i.}=n_{ij}/n_{i.}$.
%                         Written in matrix form:
%                         \[
%                         ProfilesRows = D_r^{-1} \times P
%                         \]
% 	out.ProfilesCols  =   $I$-by-$J$-matrix containing column profiles.
%                         The $i,j$-th element of this matrix is given by
%                         $f_{ij}/f_{.j}=n_{ij}/n_{.j}$.
%                         Written in matrix form:
%                         \[
%                         ProfilesCols = P \times D_c^{-1}
%                         \]
% 		out.K         =   Scalar integer containing the maximum number of
%                         dimensions. $K = \min(I-1,J-1)$.
% 		out.k         =   Scalar integer containing the number of retained
%                         dimensions.
% 		out.Residuals =   $I$-by-$J$-matrix containing standardized residuals.
%                         \[
%                         Residuals = D_r^{1/2}  (D_r^{-1}  P - r  c')  D_c^{-1/2} =
%                         D_r^{-1/2}  (P - r  c')  D_c^{-1/2}
%                         \]
%                         With the singular value decomposition (SVD) we
%                         obtain that:
%                         \[
%                         Residuals = U \Gamma V'
%                         \]
% 	out.TotalInertia  =   Scalar containing total inertia. Total inertia
%                         is equal (for example) to the sum of the
%                         squares of the elements of matrix
%                         out.Residuals.
% 		out.Chi2stat  =   Scalar containing Chi-square statistic for the
%                         contingency table. $Chi2stat= TotalInertia \times n$.
% 		out.CramerV   =   Scalar containing Cramer's $V$ index.
%                         \[
%                         V=\sqrt{Chi2stat/(n (\min(I,J)-1))}
%                         \]
%                         Cramer's index goes between 0 and 1.
% out.InertiaExplained =  matrix with 4 columns.
%                         - First column contains the singular values (the
%                           sum of the squared singular values is the total
%                           inertia).
%                         - Second column contains the eigenvalues (the sum
%                           of the eigenvalues is the total inertia).
%                         - Third column contains the variance explained by
%                           each latent dimension.
%                         - Fourth column contains the cumulative variance
%                           explained by each dimension.
% 		out.RowsPri   =   $I$-by-$K$ matrix containing principal coordinates
%                         of rows.
%                         \[
%                         RowsPri = D_r^{-1/2} \times U \times \Gamma;
%                         \]
% 		out.ColsPri   =   $J$-by-$K$ matrix containing Principal coordinates
%                         of columns.
%                         \[
%                         ColsPri = D_c^{-1/2} \times V \times \Gamma;
%                         \]
% 		out.RowsSta   =   $I$-by-$K$ matrix containing standard coordinates
%                         of rows.
%                         \[
%                         RowsSta = RowsPri \times \Gamma^{-1} = D_r^{-1/2} U
%                         \Gamma \Gamma^{-1}= D_r^{-1/2}  U
%                         \]
% 		out.ColsSta   =   $J$-by-$K$ matrix containing standard coordinates
%                         of columns.
%                         \[
%                         ColsSta = ColsPri \times \Gamma^{-1} = D_c^{-1/2} V
%                         \Gamma \Gamma^{-1}= D_c^{-1/2}  V
%                         \]
% 		out.RowsSym   =   $I$-by-$K$ matrix containing symmetrical coordinates
%                         of rows.
%                         \[
%                         RowsSym = D_r^{-1/2} \times U \times \Gamma^{1/2}
%                         \]
% 		out.ColsSym   =   $J$-by-$K$ matrix containing symmetrical coordinates
%                         of columns.
%                         \[
%                         ColsSym = D_c^{-1/2} \times V \times \Gamma^{1/2}
%                         \]
%                         Symmetric plot represents the row and column
%                         profiles simultaneously in a common space
%                         (Bendixen, 2003). In this case, only the distance
%                         between row points or the distance between column
%                         points can be really interpreted.
%                         The distance between any row and column items is
%                         not meaningful! You can only make general
%                         statements about the observed pattern. In order to
%                         interpret the distance between column and row
%                         points, the column profiles must be presented in
%                         row space or vice versa. This type of map is called
%                         asymmetric biplot.
% out.InertiaRows     =   $I$-by-$2$ matrix containing absolute and relative
%                         contribution of each row to total inertia.
%                         The inertia of a point is the squared distance
%                         of point $d_i^2$ to the centroid. The absolute
%                         contribution of a point to total inertia is the
%                         inertia of the point multiplied by the point
%                         mass.
%                         1st column = absolute contribution of each row
%                         to TotalInertia. The sum of values of the first
%                         column is equal to TotalInertia;
%                         2nd column = relative contribution of each row
%                         to TotalInertia. The sum of the values of the
%                         second column is equal to 1.
% out.InertiaCols     =   $J$-by-$2$ matrix containing absolute and relative
%                         contribution of each column to total inertia.
%                         The inertia of a point is the squared distance
%                         of point $d_i^2$ to the centroid. The absolute
%                         contribution of a point to total inertia is the
%                         inertia of the point multiplied by the point
%                         mass.
%                         1st column = absolute contribution of each
%                         column to TotalInertia. The sum of values of the
%                         first column is equal to TotalInertia;
%                         2nd column = relative contribution of each
%                         column to TotalInertia. The sum of values of the
%                         second column is equal to 1.
% out.Point2InertiaRows = $I$-by-$K$ matrix containing relative
%                         contributions of rows to inertia of the
%                         dimension. The inertia of first latent dimension
%                         is given by $\lambda_1=\gamma_{11}^2$. The
%                         inertia of second latent dimension is given by
%                         $\lambda_2=\gamma_{22}^2$ .... The sum of each
%                         column of matrix Point2InertiaRows is equal to 1.
%                           Remark: the points with the larger value of
%                           Point2Inertia are those that contribute the
%                           most to the definition of the dimension. If the
%                           row contributions were uniform, the expected
%                           value would be 1/size(contingeny_table,1). For a
%                           given dimension, any row with a contribution
%                           larger than this threshold could be considered
%                           as important in contributing to that dimension.
% out.Point2InertiaCols = $J$-by-$K$ matrix containing relative
%                         contributions of columns to inertia of the
%                         dimension. The sum of each column of matrix
%                         Point2InertiaCols is equal to 1.
% out.Dim2InertiaRows  =  $I$-by-$K$ matrix containing relative
%                         contributions of latent dimensions to the inertia of
%                         the row points. These numbers can be
%                         interpreted as squared correlations and measure
%                         the degree of association between row points
%                         and a particular axis. The sum of
%                         each row of matrix Dim2InertiaRows is equal to 1.
% out.Dim2InertiaCols  =  $J$-by-$K$ matrix containing relative
%                         contributions of latent dimensions to the inertia of
%                         the column points. These numbers can be
%                         interpreted as squared correlations and measure
%                         the degree of association between columns points
%                         and a particular axis. The sum of each row of
%                         matrix Dim2InertiaCols is equal to 1.
% out.cumsumDim2InertiaRows  =  $I$-by-$K$ matrix containing cumulative
%                         sum of the contributions of latent dimensions to
%                         the inertia of the row points. These cumulative sums
%                         are equivalent to the communalities in PCA.
%                         The last column of matrix cumsumDim2InertiaRows
%                         is equal to 1.
% out.cumsumDim2InertiaCols  =  $J$-by-$K$ matrix containing cumulative
%                          sum of the contributions of latent dimensions to
%                          the inertia of the column points. These cumulative sums
%                          are equivalent to the communalities in PCA.
%                          The last column of matrix cumsumDim2InertiaCols
%                          is equal to 1.
% out.sqrtDim2InertiaRows = $I$-by-$K$ matrix containing correlation of
%                          rows points with latent dimension axes. Similar
%                          to component loadings in PCA.
% out.sqrtDim2InertiaCols = $I$-by-$K$ matrix containing correlation of
%                          column points with latent dimension axes. Similar
%                          to component loadings in PCA.
%      out.Summary    =   $K$-times-4 table containing summary results
%                         for correspondence analysis.
%                         First column contains the singular values (the
%                         sum of the squared singular values is the total
%                         inertia).
%                         Second column contains the eigenvalues (the
%                         sum of the eigenvalues is the total inertia).
%                         Third column contains the variance explained by
%                         each latent dimension. Fourth column contains
%                         the cumulative variance explained by each
%                         dimension.
%                         This output is present just if your MATLAB
%                         version is not<2013b.
%   out.OverviewRows  =   $I$-times-(k*3+2) table containing an overview
%                         of row points. More precisely, if we suppose that
%                         $k=2$,
%                         First column contains the row masses (vector
%                         $r$).
%                         The second column contains the scores of the first dimension.
%                         The third column contains the scores of the second dimension.
%                         The fourth column contains the inertia of each
%                         point, where the inertia of a point is the squared
%                         distance of point $d_i^2$ to the centroid.
%                         The fifth column contains the relative contribution
%                         of each point to the explanation of the inertia
%                         of the first dimension. The sum of the elements
%                         of this column is equal to 1.
%                         The sixth column contains the relative contribution
%                         of each point to the explanation of the inertia
%                         of the second dimension. The sum of the elements
%                         of this column is equal to 1.
%                         The seventh column contains the relative
%                         contribution of the first dimension to the
%                         explanation of the inertia of the point.
%                         The eighth column contains the relative
%                         contribution of the second dimension to the
%                         explanation of the inertia of the point.
%   out.OverviewCols  =   $J$-times-(k*3+2) table containing an overview
%                         of row points. More precisely if we suppose that $k=2$
%                         First column contains the column masses (vector
%                         $c$).
%                         The second column contains the scores of the first dimension.
%                         The third column contains the scores of the second dimension.
%                         The fourth column contains the inertia of each
%                         point, where the inertia of a point is the squared
%                         distance of point $d_i^2$ to the centroid.
%                         The fifth column contains the relative contribution
%                         of each point to the explanation of the inertia
%                         of the first dimension. The sum of the elements
%                         of this column is equal to 1.
%                         The sixth column contains the relative contribution
%                         of each point to the explanation of the inertia
%                         of the second dimension. The sum of the elements
%                         of this column is equal to 1.
%                         The seventh column contains the relative
%                         contribution of the first dimension to the
%                         explanation of the inertia of the point.
%                         The eighth column contains the relative
%                         contribution of the second dimension to the
%                         explanation of the inertia of the point.
% 		out.LrSup         =  cell containing the labels of the
%                         supplementary rows (i.e. the rows which did not
%                         participate to the fit).
% 		out.LcSup         =  cell containing the labels of
%                         supplementary columns (i.e. the columns which did
%                         not participate to the fit).
% 		out.SupRowsN   =  matrix of size length(LrSup)-by-c
%                         referred to supplementary rows. If there are no
%                         supplementary rows this field is not present.
%  out.SupRowsNtable   =  Same as out.SupRowsN but in table format (with row and
%                         column names). This is the contingency table referred
%                         to supplementary rows. If there are no
%                         supplementary rows this field is not present.
%                         This output is present just if your MATLAB
%                         version is not<2013b.
% 		out.SupColsN  =   matlab of size r-by-length(LcSup) referred to
%                         supplementary columns.
%                         If there are no supplementary columns this field
%                         is not present.
% out.SupColsNtable  =    Same as out.SupColsN but in table format (with row and
%                         column names). This is the contingency table referred
%                         to supplementary columns.
%                         If there are no supplementary columns this field
%                         is not present.
%                         This output is present just if your MATLAB
%                         version is not<2013b.
% 	out.RowsPriSup    =   Principal coordinates of supplementary rows.
%                         If there are no supplementary rows this field
%                         is not present.
% 	out.RowsStaSup    =   Standard coordinates of supplementary rows.
%                         If there are no supplementary rows this field
%                         is not present.
%   out.RowsSymSup    =   Symmetrical coordinates of supplementary rows.
%                         If there are no supplementary rows this field
%                         is not present.
% 	out.ColsPriSup    =   Principal coordinates of supplementary columns.
%                         If there are no supplementary columns this field
%                         is not present.
% 	out.ColsStaSup    =   Standard coordinates of of supplementary columns.
%                         If there are no supplementary columns this field
%                         is not present.
%   out.ColsSymSup    =   Symmetrical coordinates of supplementary columns.
%                         If there are no supplementary columns this field
%                         is not present.
%
% See also crosstab, rcontFS, CressieRead, CorAnaplot
%
% References:
%
% Benzecri, J.-P. (1992), "Correspondence Analysis Handbook", New-York,
% Dekker.
%
% Benzecri, J.-P. (1980), "L'analyse des donnees tome 2: l'analyse des
% correspondances", Paris, Bordas.
%
% Greenacre, M.J. (1993), "Correspondence Analysis in Practice", London,
% Academic Press.
%
% Gabriel, K.R. and Odoroff, C. (1990), Biplots in biomedical research,
% "Statistics in Medicine", Vol. 9, pp. 469-485.
%
% Greenacre, M.J. (1993), Biplots in correspondence Analysis, "Journal of
% Applied Statistics", Vol. 20, pp. 251-269.
% Urbano, L.-S., van de Velden, M. and Kiers, H.A.L. (2009),
% CAR: A MATLAB Package to Compute Correspondence Analysis with Rotations,
% "Journal of Statistical Software", Vol. 31.
%
% Riani, M, Atkinson A.C., Torti, F., Corbellini A. (2023), Robust
% Correspondence Analysis, "Journal of the Royal Statistical Society Series
% C: Applied Statistics", Vol. 71, pp. 1381–1401,
% https://doi.org/10.1111/rssc.12580
%
% Riani, M., Atkinson, A.C., Torti, F., Corbellini, A., Morelli, G. (2026), Calibrated Robust
% Correspondence Analysis with Applications, "Journal of Classification",
% https://doi.org/10.1007/s00357-026-09566-1
% 
% Acknowledgements:
%
% This function has been inspired by the code developed by:
% Urbano Lorenzo-Seva (Rovira i Virgili University, Tarragona, Spain),
% Michel van de Velden (Erasmus University, Rotterdam, The Netherlands),
% and Henk A.L. Kiers (University of Groningen, Groningen, The Netherlands)
% (See References).
%
% Required Toolboxes: Statistics and Machine Learning Toolbox
%
% Copyright 2008-2025.
% Written by FSDA team
%
%
%<a href="matlab: docsearchFS('CorAna')">Link to the help function</a>
%
%
%$LastChangedDate::                      $: Date of the last commit
%
% Examples:

%{
    % CorAna with all the default options.
    load smoke
    [N,~,~,labels] =crosstab(smoke{:,1},smoke{:,2});
    [I,J]=size(N);
    if verLessThan('matlab','8.2.0')==0
    % Contingency table is supplied to CorAna in table format
        Ntable=array2table(N,'RowNames',labels(1:I,1),'VariableNames',labels(1:J,2))
        out=CorAna(Ntable);
    else
        out=CorAna(N);
    end
%}

%{
    %% CorAna with name pairs.
    % Input is the contingency table, labels for rows and columns are
    % supplied.
    % Data are read from the txt file
    load('smoke.txt')
    labels_rows= {'Senior-Managers' 'Junior-Managers' 'Senior-Employees' 'Junior-Employees' 'Secretaries'};
    labels_columns= {'None' 'Light' 'Medium' 'Heavy'};
    N=crosstab(smoke(:,1),smoke(:,2));
    out=CorAna(N,'Lr',labels_rows,'Lc',labels_columns);
%}

%{
    % CorAna with original data matrix as input.
    load smoke
    out=CorAna(smoke,'datamatrix',true);
%}

%{
    %% CorAna with supplementary rows and supplementary columns.
    % Children data
    % Active rows = 1:15
    % Active columns = 1:5
    N=[51	64	32	29	17	59	66	70;
    53	90	78	75	22	115	117	86;
    71	111	50	40	11	79	88	177;
    1	7	5	5	4	9	8	5;
    7	11	4	3	2	2	17	18;
    7	13	12	11	11	18	19	17;
    21	37	14	26	9	14	34	61;
    12	35	19	6	7	21	30	28;
    10	7	7	3	1	8	12	8;
    4	7	7	6	2	7	6	13;
    8	22	7	10	5	10	27	17;
    25	45	38	38	13	48	59	52;
    18	27	20	19	9	13	29	53;
    35	61	29	14	12	30	63	58;
    2	4	3	1	4	nan  nan	nan	  ;
    2	8	2	5	2	nan  nan	nan;
    1	5	4	6	3	nan  nan	nan;
    3	3	1	3	4	nan  nan	nan];
    % rowslab = cell containing row labels
    rowslab={'money','future','unemployment','circumstances',...
    'hard','economic','egoism','employment','finances',...
    'war','housing','fear','health','work','comfort','disagreement',...
    'world','to_live'};
    % colslab = cell containing column labels
    colslab={'unqualified','cep','bepc','high_school_diploma','university',...
    'thirty','fifty','more_fifty'};
    tableN=array2table(N,'VariableNames',colslab,'RowNames',rowslab);
    % Extract just active rows and active columns
    Nactive=tableN(1:14,1:5);
    % Define tables containing supplementary rows and supplementary cols
    Nsupr=tableN(15:18,1:5);
    Nsupc=tableN(1:14,6:8);
    Sup=struct;
    Sup.r=Nsupr;
    Sup.c=Nsupc;
    out=CorAna(Nactive,'Sup',Sup);
%}

%{
    %% Example of interpretation of values close to the center.
    N=[80	20	90	90	5	100	40
        50	40	40	70	10	100	40
        10	70	20	90	80	99	40
        0	80	2	20	95	20	40
        35	52	38	47	48	80	40];
    rl=["Dog" "Cat" "Rat" "Cockroach" "Wallaby"];
    cl=["Big" "Athletic" "Friendly"	"Trainable" "Resourceful" "Animal" "Lucky"];
    Ntable=array2table(N,"RowNames",rl,"VariableNames",cl);
    out=CorAna(Ntable);
    % In the center of the map, we have Wallaby and Lucky. Does this mean
    % wallabies are lucky animals? No. Wallaby is pretty average on all the
    % variables being measured. As it has nothing that differentiates it, the
    % result is that it is in the middle of the map (i.e., near the origin).
    % Similarly, Lucky does not differentiate, so it is also near the center.
    % That they are both in the center tells us that they are both indistinct,
    % and that is all that they have in common (in the data).
%}

%% Beginning of code

% Check MATLAB version. If it is not smaller than 2014a, output is
% also shown in table format.
verMatlab=verLessThan('matlab','8.3.0');

% Check whether N is a contingency table or a n-by-p input dataset (in this
% last case the contingency table is built using the first two columns of the
% input dataset).
if ~isempty(varargin)
    [varargin{:}] = convertStringsToChars(varargin{:});
    UserOptions=varargin(1:2:length(varargin));
    checkdatamatrix = strcmp(UserOptions,'datamatrix');
    if sum(checkdatamatrix)
        datamatrix = varargin{2*find(checkdatamatrix)};
    else
        datamatrix=false;
    end
else
    datamatrix=false;
end

% If input is a datamatrix it is necessary to construct the contingency
% table.
if datamatrix == true
    if size(N,2)>2
        warning('FSDA:CorAna:TooManyVars','Input array or table has more than 2 columns. CorAna uses the first two');
    end
    if istable(N)
        [N,~,~,labelsTab] =crosstab(N{:,1},N{:,2});
    else
        [N,~,~,labelsTab] =crosstab(N(:,1),N(:,2));
    end
    [I,J]=size(N);
    % default labels for rows of contingency table.
    Lr=labelsTab(1:I,1);
    % default labels for columns of contingency table.
    Lc=labelsTab(1:J,2);
    if ~verMatlab
        % Make valid names.
        Lr=matlab.lang.makeValidName(Lr);
        Lc=matlab.lang.makeValidName(Lc);
    end
else
    [I,J]=size(N);
    % Size of N
    % default labels for rows of contingency table.
    Lr=cellstr(strcat('r',num2str((1:I)')));
    % default labels for columns of contingency table.
    Lc=cellstr(strcat('c',num2str((1:J)')));
end

% default value for supplementary units.
Sup='';
k=2;
plots=1;

% Default font size for labels of rows or columns to add to the plot
FontSizedef=10;
MarkerSizedef=10;
dispresults=true;

% Dimensions to show in the plot. The default is to show the first two
% dimensions.
% d1= dimension to show in the x axis of correspondence analysis plot.
d1=1;
% d2= dimension to show in the y axis of correspondence analysis plot.
d2=2;

options=struct('Lr',{Lr},'Lc',{Lc},'k',k,'Sup',Sup,'plots',plots,'datamatrix',false,...
    'dispresults',dispresults,'d1',d1,'d2',d2);

[varargin{:}] = convertStringsToChars(varargin{:});
UserOptions=varargin(1:2:length(varargin));
if ~isempty(UserOptions)
    UserOptions=varargin(1:2:length(varargin));
    if ~isempty(UserOptions)
        % Check if number of supplied options is valid.
        if length(varargin) ~= 2*length(UserOptions)
            error('FSDA:CorAna:WrongInputOpt','Number of supplied options is invalid. Probably values for some parameters are missing.');
        end
        % Check if user options are valid options.
        aux.chkoptions(options,UserOptions)
    end

    % Write in structure 'options' the options chosen by the user.
    if nargin > 2
        for i=1:2:length(varargin)
            options.(varargin{i})=varargin{i+1};
        end
    end
    k   = options.k;
    Lr  = options.Lr;
    Lc  = options.Lc;
    Sup = options.Sup;
    plots=options.plots;
    dispresults=options.dispresults;
    d1  = options.d1;
    d2  = options.d2;
    if ~verMatlab
        Lr=matlab.lang.makeValidName(Lr);
        Lc=matlab.lang.makeValidName(Lc);
    end

end

% Extract labels for rows and columns.
if ~verMatlab && (istable(N) || istimetable(N))
    Lc=N.Properties.VariableNames;
    if istimetable(N)
        Lr=string(N.Properties.RowTimes);
    else
        Lr=N.Properties.RowNames;
    end
    Ntable=N;
    N=table2array(N);
else
    if isempty(Lr)
        Lr=cellstr(num2str((1:I)'));
    else
        % Check that the length of Lr is equal to I.
        if length(Lr)~=I
            error('FSDA:CorAna:WrongInputOpt','Wrong length of row labels');
        end
    end

    if isempty(Lc)
        Lc=cellstr(num2str((1:J)'));
    else
        % Check that the length of Lc is equal to J.
        if length(Lc)~=J
            error('FSDA:CorAna:WrongInputOpt','Wrong length of column labels');
        end
    end
    if ~verMatlab
        Ntable=array2table(N,'RowNames',Lr,'VariableNames',Lc);
    end
end

% Nred will contain the contingency table after removing supplementary rows
% and columns (if supplementary rows and columns belong to the table).
Nred = N;

if ~verMatlab
    Nredtable = Ntable;
end



if ~isempty(Sup)

    % If Sup.r (Sup.c) is a cell or a character or it is a numeric vector,
    % then the supplementary rows (columns) belong to the actual
    % contingency table; else, if Sup.r (Sup.c) is a Matlab table, then the
    % supplementary units do not belong to the actual contingency table N.

    if isfield(Sup,'r')

        if iscell(Sup.r) || ischar(Sup.r)
            % Find the indexes of the rows of matrix N to delete (rows to
            % use as supplementary rows).
            if ~verMatlab
                Sup.r=matlab.lang.makeValidName(Sup.r);
            end

            Indexesr=zeros(length(Sup.r),1);
            for i=1:length(Sup.r)
                if iscell(Sup.r)
                    Indexesr(i)=find(strcmp(Sup.r{i},Lr),1);
                else
                    Indexesr(i)=find(strcmp(Sup.r(i),Lr),1);
                end
            end

            LrSup = Lr;
            LrSup = LrSup(Indexesr);
            % Delete the labels of contingency table associated to
            % supplementary rows.
            Lr(Indexesr) = [];

        elseif ~verMatlab && istable(Sup.r)
            Indexesr='';
            SupRowsN=table2array(Sup.r);
            LrSup=Sup.r.Properties.RowNames;
            SupRowsNtable=Sup.r;
        elseif  ~isvector(Sup.r)
            Indexesr='';
            % In this case, there is a matrix (not a table) and labels are supplied separately.
            SupRowsN=Sup.r;
            LrSup=Sup.Lr;
            if ~verMatlab
                SupRowsNtable=array2table(SupRowsN,'RowNames',LrSup,'VariableNames',Lc);
            end

        else
            Indexesr=Sup.r;
            if min(Indexesr)<1 || max(Indexesr)> size(N,1)
                error('FSDA:CorAna:wrongInput',['Numeric indexes of supplementary rows must be integers between 1 and ' num2str(size(N,1))])
            end
            LrSup=Lr;
            LrSup = LrSup(Indexesr);
            % Delete the labels of contingency table associated to supplementary rows.
            Lr(Indexesr)=[];
        end
    else
        Indexesr='';
        LrSup='';
    end
    % end of part referred to labels for supplementary rows.

    % beginning of the part referred to labels for supplementary columns.
    if isfield(Sup,'c')
        if iscell(Sup.c) || ischar(Sup.c)
            if ~verMatlab
                Sup.c=matlab.lang.makeValidName(Sup.c);
            end

            % Find the indexes of the rows to delete (rows to use as
            % supplementary rows).
            Indexesc=zeros(length(Sup.c),1);
            for i=1:length(Sup.c)
                if iscell(Sup.c)
                    Indexesc(i)=find(strcmp(Sup.c{i},Lc),1);
                else
                    Indexesc(i)=find(strcmp(Sup.c(i),Lc),1);
                end
            end
            LcSup=Lc;
            LcSup = LcSup(Indexesc);
            % Delete the labels of contingency table associated to
            % supplementary rows.
            Lc(Indexesc)=[];

        elseif ~verMatlab && istable(Sup.c)
            Indexesc='';
            SupColsN=table2array(Sup.c);
            LcSup=Sup.c.Properties.VariableNames;
            SupColsNtable=Sup.c;

        elseif  ~isvector(Sup.c)
            Indexesc='';
            % In this case, there is a matrix (not a table) and labels are supplied separately.
            SupColsN=Sup.c;
            LcSup=Sup.Lc;
            if ~verMatlab
                SupColsNtable=array2table(SupColsN,'RowNames',Lr,'VariableNames',LcSup);
            end
        else

            Indexesc=Sup.c;
            if min(Indexesc)<1 || max(Indexesc)> size(N,2)
                error('FSDA:CorAna:wrongInput',['Numeric indexes of supplementary columns must be integers between 1 and ' num2str(size(N,2))])
            end
            LcSup=Lc;
            LcSup = LcSup(Indexesc);
            % Delete the labels of contingency table associated to
            % supplementary rows.
            Lc(Indexesc)=[];

        end
    else
        Indexesc='';
        LcSup='';
    end


    % if ~isempty(Indexesr), means that supplementary rows belong to
    % matrix N.
    if ~isempty(Indexesr)
        % Contingency table referred to supplementary rows.
        if ~isempty(Indexesc)
            selcols=setdiff(1:J,Indexesc);
            SupRowsN=N(Indexesr,selcols);
            if ~verMatlab
                SupRowsNtable=Ntable(Indexesr,selcols);
            end
        else
            SupRowsN=N(Indexesr,:);
            if ~verMatlab
                SupRowsNtable=Ntable(Indexesr,:);
            end
        end

        Nred(Indexesr,:)=[];
        if ~verMatlab
            Nredtable(Indexesr,:)=[];
        end
    end


    % if ~isempty(Indexesc), means that supplementary columns belong to
    % matrix N.
    if ~isempty(Indexesc)
        % Contingency table referred to supplementary columns.
        if ~isempty(Indexesr)
            selrows=setdiff(1:I,Indexesr);

            SupColsN=N(selrows,Indexesc);
            if ~verMatlab
                SupColsNtable=Ntable(selrows,Indexesc);
            end
        else
            SupColsN=N(:,Indexesc);
            if ~verMatlab
                SupColsNtable=Ntable(:,Indexesc);
            end
        end

        Nred(:,Indexesc)=[];
        if ~verMatlab
            Nredtable(:,Indexesc)=[];
        end
    end
else
    LrSup='';
    LcSup='';
end
out.Lr=string(Lr);
out.Lc=Lc;

% Store contingency table (in 2D array format).
out.N=Nred;

if ~verMatlab
    % Store contingency table (in Matlab table format).
    out.Ntable = Nredtable;
end

[I,J]=size(Nred);

%vectors of ones.
onesI = ones(I,1);
onesJ = ones(J,1);

%grand total.
n=sum(sum(Nred));

out.I=I;        %number of active rows (excluding supplementary rows).
out.J=J;        %number of active columns (excluding supplementary columns).
out.n=n;        %grand total.

% P = correspondence matrix containing relative frequencies.
P = (1/n) * Nred;

% r = vector which contains row masses = centroids of the column profiles.
r  = P * onesJ ;

% Column masses = centroids of the row profiles r' * Dr^(-1) * P = 1' * P = c'
c  = (onesI' * P)';

% Nhat = expected frequencies under the independence hypothesis.
Nhat=(r*c')*n;
out.Nhat=Nhat;

if verMatlab==0
    % Store Nhat in a table or a timetable format.
    if isdatetime(Lr)
        Nhattable=array2timetable(Nhat,'RowTimes',Lr,'VariableNames',Lc);
    else
        Nhattable=array2table(Nhat,'RowNames',Lr,'VariableNames',Lc);
    end
    out.Nhattable=Nhattable;
end

out.P=P;
if verMatlab==0
    % Store P in a table format.
    if isdatetime(Lr)
        Ptable=array2timetable(P,'RowTimes',Lr,'VariableNames',Lc);
    else
        Ptable=array2table(P,'RowNames',Lr,'VariableNames',Lc);
    end
    out.Ptable=Ptable;
end

Dr = diag(r);
out.r = r;          %row masses (vector)
out.Dr = Dr;        %row masses (diagonal matrix)

Dc = diag(c);
out.c = c;          %column masses (vector); c is the centroid of row profiles
out.Dc = Dc;        %column masses (diagonal matrix)

% Row profiles (equation 4.14)
ProfilesRows = Dr^(-1) * P;
out.ProfilesRows = ProfilesRows;

% Column profiles (equation 4.14)
ProfilesCols = P * Dc^(-1);
out.ProfilesCols = ProfilesCols;

% K = minimum number of dimensions.
K = min(I-1,J-1);
out.K = K;

% k = number of retained dimensions.
out.k = k;

% Standardized residuals.
%
% Residuals = Dr^(1/2) * (Dr^(-1) * P - Ir * c') * Dc^(-1/2) = Dr^(-1/2) * (P - r * c') * Dc^(-1/2);
% Residualsij = sqrt( (p_{ij} - r_ic_j)^2 /r_ic_j ) =(p_{ij} - r_ic_j)/sqrt(r_ic_j)
% Chi-square distances
Residuals = Dr^(-1/2) * (P - r * c') * Dc^(-1/2);
out.Residuals = Residuals;

% SVD of Residuals = U*Gam*V'
[U,Gam,V] = svd(Residuals);
Gam = Gam(1:K,1:K);
U = U(:,1:K);
V = V(:,1:K);

% Total inertia.
% TotalInertia = sum_i sum_j (pij - ricj)^2 / ricj = chis/n
TotalInertia     = sum(sum(Residuals.^2));
out.TotalInertia = TotalInertia;

% Chi-square statistic for the contingency table.
%
% chi2     = n * sum_i sum_j (pij - ricj)^2 / ricj
% Chi2stat = onesI'* (Residuals.*Residuals) * onesJ * n;
Chi2stat     = n*TotalInertia;
out.Chi2stat = Chi2stat;

% Cramer's V.
out.CramerV = sqrt(Chi2stat/(n*(min(I,J)-1)));

% Principal inertias
% eigenvalues of Residuals'*Residuals
% percentages of the total inertia

% cumsumTotalInertia = cumulative proportion of explained inertia.
Gam2 = Gam.^2;
cumsumTotalInertia = cumsum(diag(Gam2))/TotalInertia;

% InertiaExplained is a matrix with 4 columns.
% - First column contains the singular values (the sum of the squared
%   singular values is the total inertia)
% - Second column contains the eigenvalues (the sum of the eigenvalues is
%   the total inertia)
% - Third column contains the variance explained by each latent dimension.
% - Fourth column contains the cumulative variance explained by each
%   dimension.
InertiaExplained=[diag(Gam) diag(Gam2) diag(Gam2 / TotalInertia) cumsumTotalInertia];
out.InertiaExplained=InertiaExplained;

% Principal coordinates of rows  (alpha=1 for the rows) F=...
RowsPri     = Dr^(-1/2) * U*Gam;
out.RowsPri = RowsPri;

% Principal coordinates of columns G= (Dc^(-1/2)*V*Gamma)
ColsPri     = Dc^(-1/2) * V*Gam;
out.ColsPri = ColsPri;

% Standard coordinates of rows
% RowsSta (X) = RowsPri * Gam^(-1) = Dr^(-1/2) * U * Gam * Gam^(-1) = Dr^(-1/2) * U
RowsSta     = Dr^(-1/2) * U ;
out.RowsSta = RowsSta;

% Standard coordinates of columns
% ColsSta (Y) = ColsPri * Gam^(-1) = Dc^(-1/2) * V * Gam * Gam^(-1) = Dc^(-1/2) * V
ColsSta     = Dc^(-1/2) * V ;
out.ColsSta = ColsSta;

% Symmetrical coordinates of rows
RowsSym     = Dr^(-1/2) * U*Gam^(1/2);
out.RowsSym = RowsSym;

% Symmetrical coordinates of columns
ColsSym     = Dc^(-1/2) * V*Gam^(1/2);
out.ColsSym = ColsSym;

%Inertia of each row
InertiaRows = Dr*sum(RowsPri.*RowsPri,2);

% Relative inertia of each row
InertiaRows_relative=InertiaRows / TotalInertia;
out.InertiaRows = [InertiaRows InertiaRows_relative];

% Inertia of each column
% InertiaCols = Dc*(ColsPri.*ColsPri)*ones(K,1);
InertiaCols = Dc*sum(ColsPri.*ColsPri,2);

% Relative inertia of each column
InertiaCols_relative=InertiaCols / TotalInertia;
out.InertiaCols = [InertiaCols InertiaCols_relative];

% Contributions of rows to the inertia of the dimension
% Absolute row contributions: contributions of points to axes.
Point2InertiaRows = Dr*RowsSta.*RowsSta;
out.Point2InertiaRows = Point2InertiaRows;

% Contributions of columns to inertia of the dimension
% Absolute column contributions: Contributions of points to axes.
Point2InertiaCols = Dc*ColsSta.*ColsSta;
out.Point2InertiaCols = Point2InertiaCols;

% Squared correlations of row points with axes.
Dim2InertiaRows = diag(InertiaRows)^(-1)*Dr*(RowsPri.*RowsPri);
% Relative row contributions: contributions of axes (latent dimension) to
% points; squared correlations of rows with axes.
out.Dim2InertiaRows=Dim2InertiaRows;

% Squared correlations of column points with axes. Relative columns
% contributions: contributions of axes to points; squared correlations of
% points with axes.
Dim2InertiaCols = diag(InertiaCols)^(-1)*Dc*(ColsPri.*ColsPri);
out.Dim2InertiaCols=Dim2InertiaCols;

% Cumulative sum of quality of display for each row in the reduced space.
% The qualities are equivalent to the communalities in PCA.
cumsumDim2InertiaRows = cumsum(Dim2InertiaRows,2);
out.cumsumDim2InertiaRows = cumsumDim2InertiaRows;

% Cumulative sum of quality of display for each column in the reduced space.
% The qualities are equivalent to the communalities in PCA.
cumsumDim2InertiaCols = cumsum(Dim2InertiaCols,2);
out.cumsumDim2InertiaCols = cumsumDim2InertiaCols;

% Correlation of rows points with axes. Similar to component loadings in PCA
sqrtDim2InertiaRows = sign(RowsPri).*sqrt(Dim2InertiaRows);
out.sqrtDim2InertiaRows = sqrtDim2InertiaRows;

% Correlation of columns points with axes. Similar to component loadings in PCA
sqrtDim2InertiaCols = sign(ColsPri).*sqrt(Dim2InertiaCols);
out.sqrtDim2InertiaCols = sqrtDim2InertiaCols;

if exist('Sup','var')
    %Supplementary rows.
    if isfield(Sup,'r')

        % The sum of each row of h must be equal to 1
        % h=Nsup(Indexesr,:)/(diag(sum(Nsup(Indexesr,:))));
        h=bsxfun(@rdivide,SupRowsN,sum(SupRowsN,2));

        RowsPriSup=h*ColsSta;             %Principal coordinates of supplementary rows
        RowsStaSup=h*ColsSta*Gam^(-1);    %Standard coordinates of supplementary rows
        RowsSymSup=h*ColsSta*Gam^(-1/2);  %Symmetrical coordinates of supplementary rows
        % rrc=(Gsup(:,1:k).*Gsup(:,1:k))/trace(Gsup(:,1:k)'*Gsup(:,1:k));
    end

    %Supplementary columns
    if isfield(Sup,'c')

        % The sum of each column of h must be equal to 1
        % h=SupColsN/(diag(sum(SupColsN)));
        h=bsxfun(@rdivide,SupColsN,sum(SupColsN,1));
        ColsPriSup=h'*RowsSta;                              %Principal coordinates of supplementary columns
        ColsStaSup=h'*RowsSta*Gam^(-1);                     %Standard coordinates of supplementary columns
        ColsSymSup=h'*RowsSta*Gam^(-1/2);                   %Symmetrical coordinates of supplementary columns
        %     rrc=(Gsup(:,1:k).*Gsup(:,1:k))/trace(Gsup(:,1:k)'*Gsup(:,1:k));
    end
end

d1str=num2str(d1);
d2str=num2str(d2);
    Lr=string(Lr);

if isstruct(plots) || plots==1
    CAplot=true;
    FontName='Times';
    FontSizeAxisLabels=12;

    if isstruct(plots)
        % This anonymous function enables to extract the variable name into a
        % string.
        ExtractVariableName=@(x) inputname(1);

        if isfield(plots,'alpha')
            if strcmp(plots.alpha,'rowprincipal')
                typeR='RowsPri'; % rows are in principal coordinates
                typeC='ColsSta'; % columns are in standard coordinates
                titl={'Rows principal coordinates, and column standard coordinates' , ...
                    '$\alpha=1$, $X=D_r^{-1/2}U\Gamma$ and $Y= D_c^{-1/2} V$'};
                typeRdesc='Row scores in principal coordinates';
                typeCdesc='Column scores in standard coordinates';
            elseif strcmp(plots.alpha,'colprincipal')
                typeR='RowsSta'; % rows are in standard coordinates
                typeC='ColsPri'; % columns are in principal coordinates
                titl={'Rows standard coordinates, and column principal coordinates' , ...
                    '$\alpha=0$, $X=D_r^{-1/2}U $ and $Y= D_c^{-1/2} V \Gamma$'};
                typeRdesc='Row scores in standard coordinates';
                typeCdesc='Column scores in principal coordinates';

            elseif strcmp(plots.alpha,'symbiplot')
                % equivalent to alpha=0.5
                typeR='RowsSym';        % rows are in symmetric coordinates
                typeC='ColsSym';        % columns are in symmetric coordinates
                titl='Biplot symmetrical model $\alpha=0.5$ $X=D_r^{-1/2}U\Gamma^{1/2} $ and $Y= D_c^{-1/2} \Gamma V^{1/2}$';

                typeRdesc='Row scores in symmetric coordinates';
                typeCdesc='Column scores in symmetric coordinates';

            elseif strcmp(plots.alpha,'bothprincipal')
                typeR='RowsPri';        % rows are in principal coordinates
                typeC='ColsPri';        % columns are in principal coordinates
                titl={'French symmetrical model: rows and cols in principal coordinates.' , ...
                    'Plot of $X=D_r^{-1/2}U \Gamma$ and $Y= D_c^{-1/2} V \Gamma$'};
                typeCdesc='Column scores in principal coordinates';
                typeRdesc='Row scores in principal coordinates';

            else
                if isnumeric(plots.alpha)
                    if plots.alpha>=0 && plots.alpha<=1
                        RowsAlpha= Dr^(-1/2) * U*Gam^plots.alpha;
                        ColsAlpha= Dc^(-1/2) * V*Gam^(1-plots.alpha);
                        typeR=ExtractVariableName(RowsAlpha);
                        typeC=ExtractVariableName(ColsAlpha);
                        titl=['$\alpha='  num2str(plots.alpha) '\qquad   X=D_r^{-1/2} U \Gamma^{' num2str(plots.alpha) '}$ and $Y= D_c^{-1/2} V \Gamma^{1-'  num2str(plots.alpha) '}$'];
                    else
                        error('FSDA:CorAna:WrongInputOpt','Value of plots.alpha must lie in the interval [0 1]')
                    end

                    typeRdesc='Row scores in standard coordinates * \Gamma^alpha';
                    typeCdesc='Column scores in standard coordinates*\Gamma^{1-alpha}';

                else
                    listStrings={'rowprincipal'; 'colprincipal'; 'symbiplot'; 'bothprincipal'; 'rowgab'; 'colgab'; 'rowgreen'; 'colgreen'};
                    warning('FSDA:CorAna:WrongInputOpt',['Input string ''' plots.alpha ''' is  not found'])
                    disp('Possible strings are')
                    disp(listStrings)
                    error('FSDA:CorAna:WrongInputOpt','Please use one of the strings above')
                end
            end
        else
            typeR='RowsPri';        % rows are in principal coordinates
            typeC='ColsPri';        % columns are in principal coordinates
            titl={'French symmetrical model: rows and cols in principal coordinates.' ...
                'Plot of $X=D_r^{-1/2}U \Gamma$ and $Y= D_c^{-1/2} V \Gamma$'};
            typeRdesc='Row scores in principal coordinates';
            typeCdesc='Column scores in principal coordinates';

        end

        if isfield(plots,'FontSize')
            FontSize=plots.FontSize;
        else
            FontSize=FontSizedef;
        end
        if isfield(plots,'MarkerSize')
            MarkerSize=plots.MarkerSize;
        else
            MarkerSize=MarkerSizedef;
        end

    else
        typeR='RowsPri';        % rows are in principal coordinates
        typeC='ColsPri';        % columns are in principal coordinates
        titl={'French symmetrical model: rows and cols in principal coordinates.'...
            'Plot of $X=D_r^{-1/2}U \Gamma$ and $Y= D_c^{-1/2} V \Gamma$'};
        FontSize=FontSizedef;
        MarkerSize=MarkerSizedef;
        typeRdesc='Row scores in principal coordinates';
        typeCdesc='Column scores in principal coordinates';

    end
    symbolrows='o';
    symbolcols='^';
    symbolsuprows='o';
    symbolsupcols='^';
    % Color for symbols and text for rows points
    colorrows='b';
    % Color for symbols and text for column rows
    colorcols='r';
    % Color for symbols and text for supplementary row points
    colorsuprows='b';
    % Color for symbols and text for supplementary column points
    colorsupcols='r';
    % Just in case Lr is of type datetime 

    figure('Tag', 'pl_CorAna')
    
    hold('on')
    % Plot row points
    propR=strcat('''LineStyle'',','''none''',',''Marker'',''', symbolrows ,''',''Color'',''', colorrows , ...
        ''',''MarkerSize'',', num2str(MarkerSize)   ,'');

    eval(['plot(' typeR '(:,' d1str '),' typeR '(:,' d2str '),' propR ')'])

    % Plot column points
    propC=strcat('''LineStyle'',','''none''',',''Marker'',''', symbolcols ,''',''Color'',''', colorcols, ...
        ''',''MarkerSize'',', num2str(MarkerSize)   ,'');

    eval(['plot(' typeC '(:,' d1str '),' typeC '(:,' d2str '),' propC ')'])

    % Add labels for row points and column points.
    % addx = adds a small right horizontal displacement for labels.
    % addx=0.04;
    ax=axis;
    addx=(ax(2)-ax(1))/50;
    eval(['text(' typeR '(:,' d1str ')+' num2str(addx) ',' typeR '(:,' d2str '),Lr,''Interpreter'',''None'',''FontSize'',' num2str(FontSize) ',''Color'',''' colorrows ''')'])
    eval(['text(' typeC '(:,' d1str ')+' num2str(addx) ',' typeC '(:,' d2str '),Lc,''Interpreter'',''None'',''FontSize'',' num2str(FontSize) ',''Color'',''' colorcols ''')'])

    title(titl,'Interpreter','Latex');

    % Labels for axes.
    xlabel(['Dimension ',sprintf('%2.0f',d1),' (',sprintf('%5.1f',InertiaExplained(d1,3)*100),'%)'],'FontName', FontName, 'FontSize', FontSizeAxisLabels);
    ylabel(['Dimension ',sprintf('%2.0f',d2),' (',sprintf('%5.1f',InertiaExplained(d2,3)*100),'%)'],'FontName', FontName, 'FontSize', FontSizeAxisLabels);

    % Add points and text associated to supplementary rows.
    if isstruct(Sup) && isfield(Sup,'r')
        propsupR=strcat('''LineStyle'',','''none''',',''Marker'',''', symbolsuprows ,''',''Color'',''', colorsuprows , ''',''MarkerFaceColor'',''', colorsuprows ,...
            ''',''MarkerSize'',', num2str(MarkerSize)   ,'');

        eval(['plot(' typeR 'Sup(:,d1),' typeR 'Sup(:,d2),' propsupR ')'])
        eval(['text(' typeR 'Sup(:,d1)+' num2str(addx) ',' typeR 'Sup(:,d2),LrSup,''Interpreter'',''None'',''FontSize'',' num2str(FontSize) ',''Color'',''' colorrows ''')'])

    end

    % Add points and text associated to supplementary columns.
    if isstruct(Sup) && isfield(Sup,'c')
        propsupC=strcat('''LineStyle'',','''none''',',''Marker'',''', symbolsupcols ,''',''Color'',''', colorsupcols , ''',''MarkerFaceColor'',''', colorsupcols ,...
            ''',''MarkerSize'',', num2str(MarkerSize)   ,'');

        eval(['plot(' typeC 'Sup(:,d1),' typeC 'Sup(:,d2),' propsupC ')'])
        eval(['text(' typeC 'Sup(:,d1)+' num2str(addx) ',' typeC 'Sup(:,d2),LcSup,''Interpreter'',''None'',''FontSize'',' num2str(FontSize) ',''Color'',''' colorcols ''')'])
    end

    % Make the axis equal and add Cartesian axes
    axis(gca,'equal')
    xline(0); yline(0);
 else
    typeR='RowsPri';        % rows are in principal coordinates
    typeC='ColsPri';        % columns are in principal coordinates
    CAplot=false;
end
% Score Rows and ScoreCols respectively, contain scores for rows and columns
ScoreRows=eval(typeR);
ScoreCols=eval(typeC);


% InertiaExplained is a matrix with 4 columns.
% First column contains the singular values (the sum of the squared singular values is the
% total inertia)
% Second column contains the eigenvalues (the sum of the eigenvalues is the
% total inertia)
% Third column contains the variance explained by each latent dimension.
% Fourth column contains the cumulative variance explained by each
% dimension.
ColNamesSummary={'Singular_value' 'Inertia' 'Accounted_for' 'Cumulative'};
RowNamesSummary=strcat(cellstr(repmat('dim_',K,1)), cellstr(num2str((1:K)')));
RowNamesSummary=regexprep(RowNamesSummary,' ','');

if verMatlab==0
    InertiaExplainedtable=array2table(InertiaExplained,'VariableNames',ColNamesSummary, ...);
        'RowNames',RowNamesSummary);
    out.Summary = InertiaExplainedtable;
else
    out.Summary =  InertiaExplained;
end


ColNames={'Mass' 'Score_1' 'Score_2' 'Inertia' ,...
    'CntrbPnt2In_1' 'CntrbPnt2In_2' ...
    'CntrbDim2In_1' 'CntrbDim2In_2'};

try
    OverviewRows=[out.r ScoreRows(:,1:k) InertiaRows Point2InertiaRows(:,1:k) Dim2InertiaRows(:,1:k)];
    OverviewCols=[out.c ScoreCols(:,1:k) InertiaCols Point2InertiaCols(:,1:k) Dim2InertiaCols(:,1:k)];
catch
    error('FSDA:CorAna:WrongInput','Minimum number of active rows (columns) must be >=3');
end

if verMatlab==0
    OverviewRowstable=array2table(OverviewRows,'VariableNames',ColNames,'RowNames',Lr);
    OverviewColstable=array2table(OverviewCols,'VariableNames',ColNames,'RowNames',Lc);
    out.OverviewRows=OverviewRowstable;
    out.OverviewCols=OverviewColstable;
else
    out.OverviewRows=OverviewRows;
    out.OverviewCols=OverviewCols;
end

if dispresults==true
    disp('Summary')

    if verMatlab==1
        disp(ColNamesSummary)
    end

    disp(out.Summary)

    VarNamesforTab={'Scores', 'CntrbPnt2In' 'CntrbDim2In'};
    % CntrbPnt2In = relative contribution of points to explain total Inertia
    % CntrbDim2In = relative contribution of latent dimension to explain total
    %               Inertia
    disp('ROW POINTS')
    disp(['Results for dimension: ' d1str])
    Tabresults=eval(strcat('[',typeR,'(:,', d1str ,') Point2InertiaRows(:,', d1str ,')    Dim2InertiaRows(:,', d1str ,')         ]'));
    if verMatlab==0
        Tabresultstable=array2table(Tabresults);
        Tabresultstable.Properties.RowNames=Lr;
        Tabresultstable.Properties.VariableNames=VarNamesforTab;
        disp(Tabresultstable)
    else
        disp(VarNamesforTab)
        disp(Tabresults)
    end

    disp(['Results for dimension: ' d2str])
    Tabresults=eval(strcat('[',typeR,'(:,', d2str ,') Point2InertiaRows(:,', d2str ,')    Dim2InertiaRows(:,', d2str ,')         ]'));

    if verMatlab==0
        Tabresultstable=array2table(Tabresults);
        Tabresultstable.Properties.RowNames=Lr;
        Tabresultstable.Properties.VariableNames=VarNamesforTab;
        disp(Tabresultstable)
    else
        disp(VarNamesforTab)
        disp(Tabresults)
    end

    disp('COLUMN POINTS')
    disp(['Results for dimension: ' d1str])
    Tabresults=eval(strcat('[',typeC,'(:,', d1str ,') Point2InertiaCols(:,', d1str ,')    Dim2InertiaCols(:,', d1str ,')         ]'));
    if verMatlab==0
        Tabresultstable=array2table(Tabresults);
        Tabresultstable.Properties.RowNames=Lc;
        Tabresultstable.Properties.VariableNames=VarNamesforTab;
        disp(Tabresultstable)
    else
        disp(VarNamesforTab)
        disp(Tabresults)
    end

    disp(['Results for dimension: ' d2str])
    Tabresults=eval(strcat('[',typeC,'(:,', d2str ,') Point2InertiaCols(:,', d2str ,')    Dim2InertiaCols(:,', d2str ,')         ]'));
    if verMatlab==0
        Tabresultstable=array2table(Tabresults);
        Tabresultstable.Properties.RowNames=Lc;
        Tabresultstable.Properties.VariableNames=VarNamesforTab;
        disp(Tabresultstable)
        disp('-----------------------------------------------------------')
        disp('Overview ROW POINTS')
        disp(OverviewRowstable)
        disp('Overview COLUMN POINTS')
        disp(OverviewColstable)
    else
        disp(VarNamesforTab)
        disp(Tabresults)
        disp('-----------------------------------------------------------')
        disp('Overview ROW POINTS')
        disp(ColNames)
        disp(OverviewRows)
        disp('Overview COLUMN POINTS')
        disp(ColNames)
        disp(OverviewCols)
    end

    disp('-----------------------------------------------------------')
    disp('Legend')
    if CAplot==true
        disp(typeRdesc)
        disp(typeCdesc)
    end

    disp('CntrbPnt2In = relative contribution of points to explain total Inertia of the latent dimension')
    disp('              The sum of the numbers in a column is equal to 1')
    disp('CntrbDim2In = relative contribution of latent dimension to explain total Inertia of a point')
    disp('              CntrbDim2In_1+CntrbDim2In_2+...+CntrbDim2In_K=1')



    % Point2Inertia= relative contribution on each point to the inertia of the
    % dimension.
    % The points with the larger value of Point2Inertia are those that contribute the
    % most to the definition of the dimension. If the row contributions
    % were uniform, the expected value would be 1/size(contingeny_table,1).
    % For a given dimension, any row with a
    % contribution larger than this threshold, could be considered as
    % important in contributing to that dimension.

    % Dim2Inertia= contribution of dimension to the inertia of point
    % (where inertia of point is the squared distance of point d_i^2 to the
    % centroid).
    % The quality of representation of the rows on the factor map is called
    % the squared cosine (cos2) or the squared correlations.
    % Dim2Inertia measures the degree of association between points
    % (rows/columns) and a particular axis.
    % The values of the cos2 are forced to be between 0 and 1.
    % If a row item is well represented by two dimensions, the sum of the
    % Dim2Inertia is close to one.


    %TODO
    % OverviewRowsSup
    % Overview for supplementary row points
    % OverviewColsSup
    % Overview for supplementary column points
end

% Store labels of supplementary rows and supplementary units.
out.LrSup = LrSup;
out.LcSup = LcSup;

% Store information for supplementary rows and columns (if they are present).
if exist('Sup','var')
    %Supplementary rows
    if isfield(Sup,'r')
        % Store supplementary rows in matrix format
        out.SupRowsN=SupRowsN;
        if ~verMatlab
            % Store supplementary rows in table format
            out.SupRowsNtable = SupRowsNtable;
        end
        out.RowsPriSup=RowsPriSup;
        out.RowsStaSup=RowsStaSup;
        out.RowsSymSup=RowsSymSup;
    end

    %Supplementary columns
    if isfield(Sup,'c')
        % Store supplementary columns in matrix format
        out.SupColsN=SupColsN;
        if ~verMatlab
            % Store table referred to supplementary columns
            out.SupColsNtable = SupColsNtable;
        end

        out.ColsPriSup=ColsPriSup;
        out.ColsStaSup=ColsStaSup;
        out.ColsSymSup=ColsSymSup;
    end
end

end
%FScategory:MULT-Categorical
