/*
 * quickselectFSEasymex: C mex version of quickselectFSEasy, with the code of the
 * preprint of Azzini, Perrotta and Torti (arXiv 2302.05705, version 2).
 * For normal use see quickselectFSmex.
 *
 * Usage:   kE = quickselectFSEasymex(A, n, k-1)
 *   A    real double vector. REMARK: it is reordered (passed by reference). See the
 *        last example of quickselectFSEasy to pass a copy.
 *   n    number of elements of A.
 *   k-1  position of the order statistic, starting from 0.
 *
 * With respect to the preprint only a check on the input is added, which avoids crashes.
 *
 * Compile: mex quickselectFSEasymex.c
 */

#include "mex.h"
#include <math.h>

// The gateway
void
        mexFunction (int nlhs, mxArray *plhs[],
        int nrhs, const mxArray *prhs[])
{
    
    // Input variables.
    double* A;
    int n,k;
    
    // Output variable.
    int kE=0;
    
    
    // Local variable declaration and initialization.
    int left=0;
    int right;
    
    int position=-1;
    
    double pivot;
    double buffer;
    double last=INFINITY;
    
    int i;
    
    
    // Check, only to avoid crashes.
    if (nrhs < 3 || !mxIsDouble(prhs[0]) || mxIsComplex(prhs[0]) || mxIsSparse(prhs[0]) ||
        !(mxGetScalar(prhs[1]) <= mxGetNumberOfElements(prhs[0])) ||
        !(mxGetScalar(prhs[2]) >= 0 && mxGetScalar(prhs[2]) < mxGetScalar(prhs[1])))
        mexErrMsgIdAndTxt("FSDA:quickselectFSEasymex:WrongInput",
                "Usage: quickselectFSEasymex(A,n,k-1), with A double and k between 1 and n.");
    
    // Assign input variables to local variable.
    A=mxGetPr(prhs[0]);
    n=(int)mxGetScalar(prhs[1]);
    k=(int)mxGetScalar(prhs[2]);
    
    // Initialize the rigth sntinel.
    right=n-1;
    
    while ( position != k ) //((left < right) && ( position != k ))
    {
        // Ordered data: if the last scan discarded too little, move another element in k
        // (+2: the same element of the MATLAB code, where positions start from 1)
        if (right-left > 0.875*last)
        {
            i = left + (int)((right-left+1.0)*fmod(0.618034*((double)left+right+2.0), 1.0));
            buffer=A[i]; A[i]=A[k]; A[k]=buffer;
        }
        last=right-left;
        
        pivot=A[k];
        A[k]=A[right];
        A[right]=pivot;
        
        position=left;
        
        for (i = left; i <= right; i++)
        {         
            buffer=A[i];          // always, also when A[i] is not smaller
            A[i]=A[position];
            A[position]=buffer;
            
            position=position+(buffer<pivot);
        }
        // The last step, i=right, has put the pivot in A[position]
        
        if  (position < k)
        {
            left  = position + 1;
        }
        
        else
        {
            right = position - 1;
        }
    }
    
    plhs[0]=mxCreateDoubleScalar(A[k]);
    return;
}
