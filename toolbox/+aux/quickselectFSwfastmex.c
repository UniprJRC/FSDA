/*
 * quickselectFSwfastmex: weighted order statistic, used by quickselectFSw
 * when its option fast is true.
 *
 * Usage:   [kD, kW, kstar, Dr, Wr] = quickselectFSwfastmex(D, W, p, inplace, kiniindex)
 * Inputs and outputs are those of quickselectFSwmex; the last two inputs and
 * the last four outputs are optional. The order of the elements on the two
 * sides of kstar, hence also kstar, can be different.
 *
 * If the weight up to an element is exactly p of the total, two solutions are
 * valid: this function returns the smaller, quickselectFSwmex the first that it
 * finds. With ties, kW can refer to another of the elements equal to kD.
 *
 * It is not the algorithm of quickselectFSw: the main difference is [FAST 2].
 *
 * [FAST 1] No "if" in the scan, as in quickselectFSwmex.c.
 * [FAST 2] In large windows the pivot is a weighted quantile of a small
 *          sample, chosen so that the solution falls just inside the smaller
 *          side: Floyd and Rivest (1975), with weights. In small windows it
 *          is the median of three elements.
 * [FAST 3] The elements equal to the last pivot on the left are collected
 *          in one pass, as with the option ties.
 * [FAST 4] The conditions of Bleich and Overton (1983) are checked after every
 *          scan, as they do, and not only when position k is reached.
 * [FAST 5] The weights are added four at a time.
 *
 * With QS_SIGNED defined (see quickselectFSnwfastmex.c) the weights can be
 * negative. W keeps its signs while the data are reordered, and its absolute
 * value is taken in the sums: no additional array is needed for the signs, and
 * there is no "if" on the sign, which is as unpredictable as the comparisons.
 *
 * Compile: mex quickselectFSwfastmex.c
 */

#include <math.h>
#include <limits.h>

#ifdef QS_SIGNED
#define WGT(x) fabs(x)
/* 1 or -1, without "if"; +0.0 because a weight -0.0 counts as positive */
#define SIGN(x) copysign(1.0, (x) + 0.0)
#define QS_NAME "FSDA:quickselectFSnwfastmex:WrongInput"
#else
#define WGT(x) (x)
#define QS_NAME "FSDA:quickselectFSwfastmex:WrongInput"
#endif
#define NSAMPLE 400      /* sample only in windows larger than this */

static void swap2(double *D, double *W, int i, int j)
{
    double t;
    t = D[i]; D[i] = D[j]; D[j] = t;
    t = W[i]; W[i] = W[j]; W[j] = t;
}

/* [FAST 5] sum of the weights a..b-1 */
static double sumw(const double *W, int a, int b)
{
    double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
    int i = a;
    for (; i+3 < b; i += 4)
    {
        s0 += WGT(W[i]);   s1 += WGT(W[i+1]);
        s2 += WGT(W[i+2]); s3 += WGT(W[i+3]);
    }
    for (; i < b; i++) s0 += WGT(W[i]);
    return (s0 + s1) + (s2 + s3);
}

/* position of the median of the first, middle and last element */
static int median3(const double *A, int a, int c)
{
    int b = a + (c-a)/2;
    if (A[a] < A[b]) return A[b] < A[c] ? b : (A[a] < A[c] ? c : a);
    return A[a] < A[c] ? a : (A[b] < A[c] ? c : b);
}

/* Returns the position, after reordering, of the first element (in the order
 * of D) with cumulative weight >= T. sumW is the sum of the weights, first
 * the position of the first pivot, or -1. */
static int wselect_fast(double *D, double *W, int n, double T, double sumW, int first)
{
    /* The solution is in lo..hi. L is the weight on the left of lo, Wa the
     * weight in the window. */
    int lo = 0, hi = n-1, position, i, m, s, step, ip, haslv = 0;
    double L = 0.0, Wa = sumW, S, pivotD, pivotW, Di, Wi, q, e, sw, sw2, lv = 0.0;

    while (lo < hi)
    {
        m = hi - lo + 1;
        if (first >= 0)
        {
            ip = first; first = -1;
        }
        else if (m > NSAMPLE)
        {
            /* [FAST 2] s elements at regular steps go to the start of the
             * window; the pivot is their weighted quantile of order q */
            s    = (int)(0.5*exp(2.0/3.0*log((double)m)));
            step = m/s;
            sw = 0.0; sw2 = 0.0;
            for (i = 0; i < s; i++)
            {
                swap2(D, W, lo+i, lo+i*step);
                Wi = WGT(W[lo+i]); sw += Wi; sw2 += Wi*Wi;
            }
            q = (Wa > 0.0) ? (T - L)/Wa : 0.5;
            if (!(q > 0.0)) q = 0.0;
            if (q > 1.0)    q = 1.0;
            e = (sw > 0.0) ? 0.5*sqrt(log((double)m)*q*(1.0-q)*sw2)/sw : 0.0;
            q += (q < 0.5) ? e : -e;
            ip = lo + wselect_fast(D+lo, W+lo, s, q*sw, sw, -1);
        }
        else ip = median3(D, lo, hi);

        /* the pivot goes to the right end */
        pivotD = D[ip]; D[ip] = D[hi]; D[hi] = pivotD;
        pivotW = W[ip]; W[ip] = W[hi]; W[hi] = pivotW;
        position = lo;

        if (haslv && pivotD == lv)
        {
            /* [FAST 3] no element is smaller than lv: those equal to it go
             * to the left */
            for (i = lo; i <= hi; i++)
            {
                Di = D[i]; D[i] = D[position]; D[position] = Di;
                Wi = W[i]; W[i] = W[position]; W[position] = Wi;
                position += !(pivotD < Di);
            }
            S = L + sumw(W, lo, position);
            if (S >= T)
            {
                /* the solution is one of them */
                for (i = lo; i < position-1; i++)
                {
                    L += WGT(W[i]);
                    if (L >= T) break;
                }
                return i;
            }
            Wa -= S - L; L = S; lo = position;
            continue;
        }

        /* [FAST 1] the scan of quickselectFSw, without "if" */
        for (i = lo; i < hi; i++)
        {
            Di = D[i]; D[i] = D[position]; D[position] = Di;
            Wi = W[i]; W[i] = W[position]; W[position] = Wi;
            position += (Di < pivotD);
        }
        D[hi] = D[position]; D[position] = pivotD;
        W[hi] = W[position]; W[position] = pivotW;

        /* [FAST 4] the conditions on the weights */
        S = L + sumw(W, lo, position);
        if (S >= T)
        {
            Wa = S - L; hi = position - 1;
        }
        else if (S + WGT(pivotW) >= T) return position;
        else
        {
            S += WGT(pivotW);
            Wa -= S - L; L = S; lo = position + 1;
            haslv = 1; lv = pivotD;
        }
    }
    return lo < n ? lo : n-1;     /* n-1: only for rounding errors in the sums */
}

#ifndef QS_NO_MEX
#include "mex.h"

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
    double *D, *W, p, sumW, sg = 1.0;
    size_t nn;
    int n, i, k, inplace, kini = 0;
    mxArray *Dcopy = NULL, *Wcopy = NULL;

    /* Minimal checks, only to avoid crashes */
    if (nrhs < 3 || !mxIsDouble(prhs[0]) || mxIsComplex(prhs[0]) || mxIsSparse(prhs[0]) ||
        !mxIsDouble(prhs[1]) || mxIsComplex(prhs[1]) || mxIsSparse(prhs[1]))
        mexErrMsgIdAndTxt(QS_NAME, "D and W must be real, full, double arrays, and p is needed.");
    nn = mxGetNumberOfElements(prhs[0]);
    p  = mxGetScalar(prhs[2]);
    if (nn < 1 || nn > INT_MAX || mxGetNumberOfElements(prhs[1]) != nn || !(p > 0.0 && p <= 1.0))
        mexErrMsgIdAndTxt(QS_NAME, "D and W must have the same length, and 0 < p <= 1.");
    n = (int)nn;
    inplace = (nrhs > 3) && (mxGetScalar(prhs[3]) != 0);
    if (nrhs > 4 && !mxIsEmpty(prhs[4]))
    {
        kini = (int)mxGetScalar(prhs[4]);
        if (kini < 1 || kini > n)
            mexErrMsgIdAndTxt(QS_NAME, "kiniindex must be between 1 and numel(D).");
    }

    if (inplace) { D = mxGetPr(prhs[0]); W = mxGetPr(prhs[1]); }
    else
    {
        Dcopy = mxDuplicateArray(prhs[0]); D = mxGetPr(Dcopy);
        Wcopy = mxDuplicateArray(prhs[1]); W = mxGetPr(Wcopy);
    }

#ifdef QS_SIGNED
    /* Arce (1998): data with the sign of the weight */
    for (i = 0; i < n; i++) D[i] *= SIGN(W[i]);
#endif

    /* the tolerance is that of quickselectFSw, 100*eps(sumW) */
    sumW = sumw(W, 0, n);
    k = wselect_fast(D, W, n, p*sumW - sumW*2.2204460492503131e-16*100.0, sumW, kini-1);

#ifdef QS_SIGNED
    if (W[k] < 0.0) sg = -1.0;
#endif
    plhs[0] = mxCreateDoubleScalar(sg*D[k]);
    plhs[1] = mxCreateDoubleScalar(W[k]);
    plhs[2] = mxCreateDoubleScalar(k+1);

#ifdef QS_SIGNED
    /* the reordered data get back the original signs. In place, D and W are
     * left as quickselectFSnwmex leaves them if they are not returned */
    if (nlhs > 3)
        for (i = 0; i < n; i++) D[i] *= SIGN(W[i]);
    else if (inplace)
        for (i = 0; i < n; i++) W[i] = fabs(W[i]);
#endif

    if (nlhs > 3) plhs[3] = inplace ? mxDuplicateArray(prhs[0]) : Dcopy;
    else if (Dcopy != NULL) mxDestroyArray(Dcopy);
    if (nlhs > 4) plhs[4] = inplace ? mxDuplicateArray(prhs[1]) : Wcopy;
    else if (Wcopy != NULL) mxDestroyArray(Wcopy);
}
#endif
