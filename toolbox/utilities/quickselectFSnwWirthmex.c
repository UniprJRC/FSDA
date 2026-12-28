/*
 * quickselectFSnwWirthmex: weighted order statistic with the selection of
 * Wirth (used by quickselectFSnw when its option wirth is true).
 *
 * Usage:
 *   [kD, kW, kstar] = quickselectFSnwWirthmex(D, W, p)
 *   [kD, kW, kstar] = quickselectFSnwWirthmex(D, W, p, inplace)
 *   [kD, kW, kstar] = quickselectFSnwWirthmex(D, W, p, inplace, kiniindex)
 *   [kD, kW, kstar, Dr, Wr] = quickselectFSnwWirthmex(...)
 *
 * Inputs:
 *   D       - real double vector of data, n elements.
 *   W       - real double vector of weights, n elements.
 *   p       - order of the weighted quantile, 0 < p <= 1 (0.5: weighted median).
 *   inplace - (optional) default 0: D and W are passed by value, i.e. the
 *             function works on internal copies and D and W are not changed.
 *             1: the function works directly on D and W, which are reordered (D is
 *             also replaced by the W-signed data and W by |W|).
 *             Use it only when D and W can be overwritten: MATLAB variables
 *             that share their data with D or W are changed as well.
 *   kiniindex - (optional) oracle, as in quickselectFSmex: 1-based position
 *             in D of an element expected to be close to the solution. The
 *             first partition uses it as pivot. Default ([] or absent):
 *             position ceil(n*p).
 *
 * Outputs:
 *   kD, kW  - the weighted order statistic and its weight.
 *   kstar   - its natural (1-based) position in the reordered arrays.
 *   Dr, Wr  - (optional) the reordered data and weights, partitioned
 *             around kstar.
 *             As in quickselectFSnw, Dr and Wr have the original signs.
 *
 * Algorithm: the scheme is that of quickselectFSnwmex. The element of position k
 * is placed (first k = ceil(n*p)), the Bleich and Overton (1983) conditions
 * on the weights are checked and, if they are not met, the part of the array
 * that cannot contain the solution is discarded and k is guessed again from
 * the weights. Only the internal loop, which places the element of position
 * k, is different: it is the selection of
 *
 *   Wirth, N. (1976), Algorithms + Data Structures = Programs,
 *   Prentice-Hall
 *
 * as in the public domain function kth_smallest of N. Devillard, with the
 * weights moved together with the data. As in quickselectFS, the pivot is
 * the element in position k. The data are scanned from the two ends, and
 * two elements are exchanged when both are on the wrong side. The scans stop
 * on the elements equal to the pivot, which therefore go on both sides:
 * for this reason ties do not slow down the selection.
 *
 * Remark: n is taken from numel(D) and is no longer an input argument.
 * The only checks are those that avoid crashes: D and W must be double
 * arrays of the same length, and 0 < p <= 1.
 *
 * Compile: mex quickselectFSnwWirthmex.c
 */

#include "mex.h"
#include <math.h>
#include <stdbool.h>

// The gateway
void
        mexFunction (int nlhs, mxArray *plhs[],
        int nrhs, const mxArray *prhs[])
{
    
    // Input variables.
    double* D;
    double* W;
    double p;
    int n;
    
    int inplace;
    mxArray *Dcopy = NULL, *Wcopy = NULL;
    
    // Get n, p and the optional in-place flag.
    n = (int)mxGetNumberOfElements(prhs[0]);
    p = (double)mxGetScalar(prhs[2]);
    inplace = (nrhs > 3) && (mxGetScalar(prhs[3]) != 0);
    
    // Minimal checks, only to avoid crashes: non-double arrays, different
    // lengths or p out of (0,1] would make the function read and write
    // outside D and W.
    if (!mxIsDouble(prhs[0]) || mxIsComplex(prhs[0]) || mxIsSparse(prhs[0]) ||
        !mxIsDouble(prhs[1]) || mxIsComplex(prhs[1]) || mxIsSparse(prhs[1]))
        mexErrMsgIdAndTxt("FSDA:quickselectFSnwWirthmex:WrongInput",
                "D and W must be real, full, double arrays.");
    if ((int)mxGetNumberOfElements(prhs[1]) != n || !(p > 0.0 && p <= 1.0))
        mexErrMsgIdAndTxt("FSDA:quickselectFSnwWirthmex:WrongInput",
                "D and W must have the same length, and 0 < p <= 1.");
    
    // Pass by value (default): work on internal copies of D and W.
    if (inplace)
    {
        D = mxGetPr(prhs[0]);
        W = mxGetPr(prhs[1]);
    }
    else
    {
        Dcopy = mxDuplicateArray(prhs[0]);
        Wcopy = mxDuplicateArray(prhs[1]);
        D = mxGetPr(Dcopy);
        W = mxGetPr(Wcopy);
    }
    
    // Output variable.
    double kD;
    double kW;
    int kstar;
    
    // Pre-processing to apply Arce (1998)
    
    // Arce(1998) step 1a: take the sign of weights (zero weights
    // count as positive, so that the corresponding data are not set to zero)
    double* sW = (double*)mxMalloc(n * sizeof(double));
    for(int i = 0; i < n; i++)
    {
        if (W[i] < 0.0) sW[i] = -1.0;
        else sW[i] = 1.0;
    }
    
    // Boolean array representing the position of the positive weights
    bool* sWb = (bool*)mxMalloc(n * sizeof(bool));
    for(int i = 0; i < n; i++)
    {
        sWb[i] = (sW[i] == 1.0);
    }
    
    // Arce(1998) step 1b: take the absolute value of the weights
    // Arce(1998) step 1c: take the "W-signed" observations
    for(int i = 0; i < n; i++)
    {
        D[i] = sW[i] * D[i];  // W-signed observations
        W[i] = fabs(W[i]);     // Absolute weights
    }
    
    // Local variable declaration and initialization.
    int left            = 0;
    int right           = n-1;
    int k               = ceil(n*p)-1;
    int BleichOverton   = 1;
    
    double pivotD;
    double buffer;
    bool bufferBool;
    double Le;
    
    // Compute sum of weights for tolerance calculation
    double sumW = 0.0;
    for(int i = 0; i < n; i++)
    {
        sumW += W[i];
    }
    
    // Scale p by sum of weights
    p = p * sumW;
    
    // The window [lo,hi] always contains the solution. L is the weight of
    // the elements discarded on its left, Wa the weight in the window.
    int    lo = 0, hi = n-1;
    double L  = 0.0, Wa = sumW;
    
    // Numerical tolerance for Bleich-Overton condition
    double tol = fabs(sumW) * 2.2204460492503131e-16 * 100.0;  // 100 * eps(sumW)
    
    // Oracle (optional 5th input, 1-based, as in quickselectFSmex): the
    // first pivot is the element in position kiniindex.
    if (nrhs > 4 && !mxIsEmpty(prhs[4]))
    {
        int kini = (int)mxGetScalar(prhs[4]) - 1;
        if (kini < 0 || kini >= n)
            mexErrMsgIdAndTxt("FSDA:quickselectFSnwWirthmex:WrongInput",
                    "kiniindex must be between 1 and numel(D).");
        if (kini != k)
        {
            double t;
            t = D[k]; D[k] = D[kini]; D[kini] = t;
            t = W[k]; W[k] = W[kini]; W[kini] = t;
            bool sb = sWb[k]; sWb[k] = sWb[kini]; sWb[kini] = sb;
        }
    }
    
    while ( BleichOverton )
    {
        // Selection of Wirth: place the element of position k in the window
        // D[left..right].
        while ( left < right )
        {
            pivotD = D[k];
            int i  = left;
            int j  = right;
            
            do
            {
                while (D[i] < pivotD) i++;
                while (pivotD < D[j]) j--;
                if (i <= j)
                {
                    buffer = D[i];
                    D[i]   = D[j];
                    D[j]   = buffer;
                    
                    buffer = W[i];
                    W[i]   = W[j];
                    W[j]   = buffer;
                    
                    bufferBool  = sWb[i];     // sign of the weight
                    sWb[i]      = sWb[j];
                    sWb[j]      = bufferBool;
                    
                    i++;
                    j--;
                }
            } while (i <= j);
            
            // D[left..j] <= pivotD <= D[i..right]: continue on the side
            // that contains k. If k is between j and i, it is in place.
            if (j < k) left  = i;
            if (k < i) right = j;
        }
        
        // Checks on weights extends Bleich-Overton %%
        // Le is the weight on the left of k: the weight L of the elements
        // discarded on the left of the window (all smaller than D[k]) plus
        // the weight of D[lo..k-1].
        Le = L;            // Le = L + sum(W(lo:k-1));
        for(int j = lo; j < k; j++)
        {
            Le += W[j];
        }
        
        // Apply tolerance to Bleich-Overton condition
        if ((Le-p<=tol) && (p-Le-W[k]<=tol))
        {
            // The condition is met: stop computation.
            kD    = D[k];
            kW    = W[k];
            kstar = k+1;
            BleichOverton = 0;
        }
        else
        //    The conditions are not met. As in Bleich and Overton (1983),
        //    the part of the window that cannot contain the solution is
        //    discarded, and the selection is applied again on the
        //    remaining window with a new k.
        {
            if  (W[k] < 2*(p-Le))
            {
                // Need to add weight to reach the condition in point 5:
                // the solution is on the right of k. D[lo..k] is discarded
                // and its weight is added to L.
                Wa -= (Le-L) + W[k];
                L   = Le + W[k];
                lo  = k+1;
            }
            else
            {
                // Here, we have that W[k] > 2*(p-Le). Need to remove
                // weight: the solution is on the left of k. D[k..hi] is
                // discarded.
                Wa = Le - L;
                hi = k-1;
            }
            
            if (lo > hi)
            {
                // Safeguard against rounding errors in the sums of the
                // weights: no element is left in the window, k is the
                // solution.
                kD    = D[k];
                kW    = W[k];
                kstar = k+1;
                break;
            }
            
            // The new k is guessed from the weight still needed, p-L, and
            // the mean weight in the window, Wa/(hi-lo+1). The sentinels
            // of the selection are set to the window.
            double m = (double)(hi - lo + 1);
            double g = (Wa > 0.0) ? (p - L) / Wa * m : m;
            if (!(g < m))     k = hi;
            else if (g < 1.0) k = lo;
            else              k = lo + (int)g;
            left  = lo;
            right = hi;
        }
        
    }
    
    // Post-processing, following Arce (1998)
    // Reconstruct original sign at position kstar
    // Maps: true->1, false->-1
    double original_sign = sWb[kstar-1] ? 1.0 : -1.0;
    
    kD = kD * original_sign;
    kW = kW * original_sign;
    
    // If the reordered arrays are returned, give them the original signs
    if (nlhs > 3)
    {
        for(int i = 0; i < n; i++)
        {
            if (!sWb[i])
            {
                D[i] = -D[i];
                W[i] = -W[i];
            }
        }
    }
    
    // Free allocated memory
    mxFree(sW);
    mxFree(sWb);
    
    // Return the reordered arrays if requested, otherwise release the copies.
    if (nlhs > 3)
        plhs[3] = inplace ? mxDuplicateArray(prhs[0]) : Dcopy;
    else if (Dcopy != NULL)
        mxDestroyArray(Dcopy);
    if (nlhs > 4)
        plhs[4] = inplace ? mxDuplicateArray(prhs[1]) : Wcopy;
    else if (Wcopy != NULL)
        mxDestroyArray(Wcopy);
    
    // Return the values in output
    plhs[0]=mxCreateDoubleScalar(kD);
    plhs[1]=mxCreateDoubleScalar(kW);
    plhs[2]=mxCreateDoubleScalar(kstar);
    return;
}
