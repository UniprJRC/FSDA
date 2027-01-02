/*
 * quickselectFSwEasymex: C mex version of quickselectFSwEasy, with the code of the
 * preprint of Azzini, Perrotta and Torti (arXiv 2302.05705, version 2).
 * For normal use see quickselectFSwmex.
 *
 * Usage:   [kD, kW, kstar] = quickselectFSwEasymex(D, W, p, n)
 *   D, W  real double vectors, data and positive weights that sum to 1. REMARK: they
 *         are reordered (passed by reference). See the last example of
 *         quickselectFSwEasy to pass a copy.
 *   p     order of the weighted percentile, 0 < p < 1.
 *   n     number of elements of D and W.
 *
 * With respect to the preprint only two checks are added, which avoid crashes: one on
 * the input, and one that stops if k goes out of the array (weights that do not sum to 1).
 *
 * Compile: mex quickselectFSwEasymex.c
 */

#include "mex.h"
#include <math.h>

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
    
    // Check, only to avoid crashes.
    if (nrhs < 4 || !mxIsDouble(prhs[0]) || mxIsComplex(prhs[0]) || mxIsSparse(prhs[0]) ||
        !mxIsDouble(prhs[1]) || mxIsComplex(prhs[1]) || mxIsSparse(prhs[1]) ||
        !(mxGetScalar(prhs[3]) >= 1) ||
        !(mxGetScalar(prhs[3]) <= mxGetNumberOfElements(prhs[0])) ||
        !(mxGetScalar(prhs[3]) <= mxGetNumberOfElements(prhs[1])) ||
        !(mxGetScalar(prhs[2]) > 0 && mxGetScalar(prhs[2]) <= 1))
        mexErrMsgIdAndTxt("FSDA:quickselectFSwEasymex:WrongInput",
                "Usage: quickselectFSwEasymex(D,W,p,n), with D and W double and 0 < p <= 1.");
    
    // Assign input variables to local variable.
    D = mxGetPr(prhs[0]);
    W = mxGetPr(prhs[1]);
    p = (double)mxGetScalar(prhs[2]);
    n = (int)mxGetScalar(prhs[3]);
    
    // Output variable.
    double kD;
    double kW;
    int kstar;
    
    // Local variable declaration and initialization.
    int left            = 0;
    int right           = n-1;
    int position        = -1;
    int k               = ceil(n*p)-1;
    int BleichOverton   = 1;
    
    double pivotD;
    double pivotW;
    double buffer;
    double Le;
    double last=INFINITY;
    
    while ( BleichOverton )
    {
        position=-1;
        
        //The internal loop is like in quickselectFS %%  
        while ( position != k )
        {
            
            // Ordered data: if the last scan discarded too little, move another element in k
            // (+2: the same element of the MATLAB code, where positions start from 1)
            if (right-left > 0.875*last)
            {
                int j = left + (int)((right-left+1.0)*fmod(0.618034*((double)left+right+2.0), 1.0));
                buffer = D[j]; D[j] = D[k]; D[k] = buffer;
                buffer = W[j]; W[j] = W[k]; W[k] = buffer;
            }
            last = right-left;

            pivotD   = D[k];
            D[k]     = D[right];
            D[right] = pivotD;
            
            pivotW   = W[k];
            W[k]     = W[right];
            W[right] = pivotW;
            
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
        double Le = 0;          // Le = sum(W(1:k-1));
        for(int j = 0; j < k; j++)
        {
            Le += W[j];
        }
        
        if ((Le-p<=0) && (p-Le-W[k]<=0))
        {
            // The condition is met: stop computation.
            kD    = D[k];
            kW    = W[k];
            kstar = k+1;
            BleichOverton = 0;
        }
        else
        //    The conditions not met: go back to quickselectFS with new
        //    sentinels - (k,n) or (1,k) - and new order statistics - 
        //    k+1 or k-1 (see point 8 and 9.).
        {
            if  (W[k] < 2*(p-Le))
            {
                // Need to add weight to reach the condition in point 5. 
                // Add an element (weight and data) to the left part.
                k     = k+1;
                left  = k;
                right = n-1;
            }
            else
            {
                // Here, we have that D(k,2)> 2*(p-Le). Need to remove an 
                // element (weight and data) from the right part.
                k     = k-1;
                left  = 0;
                right = k;
            }
            if (k < 0 || k > n-1)
                mexErrMsgIdAndTxt("FSDA:quickselectFSwEasymex:WrongWeights",
                        "No solution found: the weights must be positive and sum to 1.");
        }
        
    }
    
    // Return the values in output
    plhs[0]=mxCreateDoubleScalar(kD);
    plhs[1]=mxCreateDoubleScalar(kW);
    plhs[2]=mxCreateDoubleScalar(kstar);
    return;
}

