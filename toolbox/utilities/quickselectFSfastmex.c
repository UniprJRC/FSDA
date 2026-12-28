/*
 * quickselectFSfastmex: k-th order statistic, used by quickselectFS when its
 * option fast is true.
 *
 * Usage:   [kE, Ysor] = quickselectFSfastmex(Y, k, kiniindex, inplace)
 * Inputs and outputs are those of quickselectFSmex; the last two inputs and
 * the last output are optional. Ysor(k) = kE, no element before k is larger and
 * no element after k is smaller.
 *
 * The scheme is that of quickselectFS: one scan from left to right, a loop
 * that continues on the side of k. But the pivot is not the element in position k.
 *
 * This is the approach of Floyd and Rivest (1975), not the algorithm of
 * quickselectFS: the main difference is [FAST 2].
 *
 * [FAST 1] No "if" in the scan, as in quickselectFSmex.c. The two elements are always exchanged, and
 *          position advances by the result of the comparison, 0 or 1.
 *          Reason: with random data the processor guesses the "if" wrong in
 *          a large part of the cases, and each error costs more than the
 *          exchange (Alexandrescu 2020, "Lomuto's comeback").
 * [FAST 2] In large windows the pivot is an order statistic of a small
 *          sample, chosen so that k falls just inside the smaller side
 *          (Floyd and Rivest 1975). Reason: about 1.5n comparisons for the
 *          median, instead of about 3.4n.
 *          In small windows it is the median of three elements.
 * [FAST 3] If the pivot is equal to the last pivot on the left, the elements
 *          equal to it are collected in one pass, as with the option ties.
 *          Reason: no quadratic cost with tied data.
 *
 * Compile: mex quickselectFSfastmex.c
 */

#include <math.h>
#include <limits.h>

#define NSAMPLE 400      /* sample only in windows larger than this */

static void swap1(double *A, int i, int j)
{
    double t = A[i]; A[i] = A[j]; A[j] = t;
}

/* position of the median of the first, middle and last element */
static int median3(const double *A, int a, int c)
{
    int b = a + (c-a)/2;
    if (A[a] < A[b]) return A[b] < A[c] ? b : (A[a] < A[c] ? c : a);
    return A[a] < A[c] ? a : (A[b] < A[c] ? c : b);
}

/* Reorders A[0..n-1] so that the element of position k is in place. first is
 * the position of the first pivot, or -1. */
static void select_fast(double *A, int n, int k, int first)
{
    int left = 0, right = n-1, position, i, m, s, step, j, ip, haslv = 0;
    double pivot, Ai, q, t, lv = 0.0;

    while (left < right)
    {
        m = right - left + 1;
        if (first >= 0)
        {
            ip = first; first = -1;
        }
        else if (m > NSAMPLE)
        {
            /* [FAST 2] s elements at regular steps go to the start of the
             * window; the pivot is their order statistic of rank t */
            s    = (int)(0.5*exp(2.0/3.0*log((double)m)));
            step = m/s;
            for (i = 0; i < s; i++) swap1(A, left+i, left+i*step);
            q = (k - left + 0.5)/m;
            t = 0.5*sqrt(log((double)m)*s*q*(1.0-q));
            t = q*s + (q < 0.5 ? t : -t);
            j = (int)t;
            if (j < 0) j = 0;
            if (j > s-1) j = s-1;
            select_fast(A+left, s, j, -1);
            ip = left + j;
        }
        else ip = median3(A, left, right);

        /* the pivot goes to the right end */
        pivot = A[ip]; A[ip] = A[right]; A[right] = pivot;
        position = left;

        if (haslv && pivot == lv)
        {
            /* [FAST 3] no element is smaller than lv: those equal to it go
             * to the left */
            for (i = left; i <= right; i++)
            {
                Ai = A[i]; A[i] = A[position]; A[position] = Ai;
                position += !(pivot < Ai);
            }
            if (k < position) return;
            left = position;
            continue;
        }

        /* [FAST 1] the scan of quickselectFS, without "if" */
        for (i = left; i < right; i++)
        {
            Ai = A[i]; A[i] = A[position]; A[position] = Ai;
            position += (Ai < pivot);
        }
        A[right] = A[position]; A[position] = pivot;

        if (position == k) return;
        if (position < k) { left = position + 1; haslv = 1; lv = pivot; }
        else              right = position - 1;
    }
}

#ifndef QS_NO_MEX
#include "mex.h"

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
    double *A;
    size_t n;
    int k, kini, inplace;
    mxArray *Acopy = NULL;

    /* Minimal checks, only to avoid crashes */
    if (nrhs < 2 || !mxIsDouble(prhs[0]) || mxIsComplex(prhs[0]) || mxIsSparse(prhs[0]))
        mexErrMsgIdAndTxt("FSDA:quickselectFSfastmex:WrongInput",
                "Y must be a real, full, double array, and k is needed.");
    n       = mxGetNumberOfElements(prhs[0]);
    k       = (int)mxGetScalar(prhs[1]);
    kini    = (nrhs > 2 && !mxIsEmpty(prhs[2])) ? (int)mxGetScalar(prhs[2]) : 0;
    inplace = (nrhs > 3) && (mxGetScalar(prhs[3]) != 0);
    if (n > INT_MAX || k < 1 || k > (int)n || kini < 0 || kini > (int)n)
        mexErrMsgIdAndTxt("FSDA:quickselectFSfastmex:WrongInput",
                "k and kiniindex must be between 1 and numel(Y).");
    /* k is the default value of kiniindex in quickselectFS.m: no oracle */
    if (kini == k) kini = 0;

    if (inplace) A = mxGetPr(prhs[0]);
    else { Acopy = mxDuplicateArray(prhs[0]); A = mxGetPr(Acopy); }

    select_fast(A, (int)n, k-1, kini-1);
    plhs[0] = mxCreateDoubleScalar(A[k-1]);

    if (nlhs > 1) plhs[1] = inplace ? mxDuplicateArray(prhs[0]) : Acopy;
    else if (Acopy != NULL) mxDestroyArray(Acopy);
}
#endif
