/*
 * quickselectFSnwmex: weighted order statistic (C mex version of quickselectFSnw).
 *
 * Usage:
 *   [kD, kW, kstar] = quickselectFSnwmex(D, W, p)
 *   [kD, kW, kstar] = quickselectFSnwmex(D, W, p, inplace)
 *   [kD, kW, kstar] = quickselectFSnwmex(D, W, p, inplace, kiniindex)
 *   [kD, kW, kstar, Dr, Wr] = quickselectFSnwmex(...)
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
 * Algorithm: the core part of quickselectFS places the element of position
 * k (first k = ceil(n*p)) and the Bleich and Overton (1983) conditions on
 * the weights are checked. If they are not met, the part of the array that
 * cannot contain the solution is discarded: the remaining window [lo,hi]
 * always contains it, and the weight L on its left is kept, so that the
 * weight on the left of k is L + sum(W(lo:k-1)). quickselectFS is applied
 * again on the window, with k guessed from the weight still needed and the
 * mean weight in the window. With respect to the previous version (k+1 or
 * k-1 on the whole array, and a new sum of all the weights on the left of
 * k), the cost becomes linear in practice for any p.
 *
 * Halving rule: the guess of k supposes that the weights in the window are
 * similar on the two sides of the solution. If they are not, a guess can
 * discard only a few elements. After 7 selections that have not found the
 * solution, k is therefore the middle position of the window, as in Croux and
 * Rousseeuw (1992), and each selection discards at least half of it. With data
 * in random order the expected cost is then linear for any weights.
 *
 * Remark: n is taken from numel(D) and is no longer an input argument.
 * The only checks are those that avoid crashes: D and W must be double
 * arrays of the same length, and 0 < p <= 1.
 *
 * Compile: mex quickselectFSnwmex.c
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
        mexErrMsgIdAndTxt("FSDA:quickselectFSnwmex:WrongInput",
                "D and W must be real, full, double arrays.");
    if ((int)mxGetNumberOfElements(prhs[1]) != n || !(p > 0.0 && p <= 1.0))
        mexErrMsgIdAndTxt("FSDA:quickselectFSnwmex:WrongInput",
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
    int position        = -1;
    int k               = ceil(n*p)-1;
    int BleichOverton   = 1;
    
    double pivotD;
    double pivotW;
    bool pivotSWb;
    double buffer;
    bool bufferBool;
    double Le;
    double last = INFINITY;
    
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
    int nsel  = 0;             // selections made, for the halving rule
    
    // Numerical tolerance for Bleich-Overton condition
    double tol = fabs(sumW) * 2.2204460492503131e-16 * 100.0;  // 100 * eps(sumW)
    
    // Oracle (optional 5th input, 1-based, as in quickselectFSmex): the
    // first pivot is the element in position kiniindex.
    if (nrhs > 4 && !mxIsEmpty(prhs[4]))
    {
        int kini = (int)mxGetScalar(prhs[4]) - 1;
        if (kini < 0 || kini >= n)
            mexErrMsgIdAndTxt("FSDA:quickselectFSnwmex:WrongInput",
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
        position=-1;
        last = INFINITY;    // a new selection starts: the length of the previous scan refers to another window
        
        //The internal loop is like in quickselectFS %%  
        while ( position != k )
        {
            // Ordered data: if the last scan discarded too little, move another element in k
            if (right-left > 0.875*last)
            {
                // + 2: as in quickselectFS.m, where positions start from 1
                int j = left + (int)((right-left+1.0)*fmod(0.618034*((double)left+right+2.0), 1.0));
                buffer = D[j]; D[j] = D[k]; D[k] = buffer;
                buffer = W[j]; W[j] = W[k]; W[k] = buffer;
                bufferBool = sWb[j]; sWb[j] = sWb[k]; sWb[k] = bufferBool;
            }
            last = right-left;
            
            pivotD   = D[k];
            D[k]     = D[right];
            D[right] = pivotD;
            
            pivotW   = W[k];
            W[k]     = W[right];
            W[right] = pivotW;
            
            // Swap sWb if signs are different (XOR logic)
            if (sWb[k] != sWb[right])
            {
                sWb[k] = !sWb[k];
                sWb[right] = !sWb[right];
            }
            
            position = left;
            
            for (int i = left; i <= right; i++)
            {
                int smaller = D[i]<pivotD;
                
                buffer = D[i];          // always, also when D[i] is not smaller
                D[i]   = D[position];
                D[position] = buffer;
                
                buffer = W[i];
                W[i]   = W[position];
                W[position] = buffer;
                
                bufferBool = sWb[i];    // sign of the weight
                sWb[i]     = sWb[position];
                sWb[position] = bufferBool;
                
                position=position+smaller;
            }
            // The last step, i=right, has put the pivot in D[position]
            
            if  (position < k)
            {
                left  = position + 1;
            }
            else
            {
                right = position - 1;
            }
            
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
        //    discarded, and quickselectFS is applied again on the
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
            // of quickselectFS are set to the window.
            double m = (double)(hi - lo + 1);
            double g = (Wa > 0.0) ? (p - L) / Wa * m : m;
            if (!(g < m))     k = hi;
            else if (g < 1.0) k = lo;
            else              k = lo + (int)g;
            
            // Halving rule: after 7 selections, the middle position.
            if (++nsel >= 7)  k = lo + (hi-lo)/2;
            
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
