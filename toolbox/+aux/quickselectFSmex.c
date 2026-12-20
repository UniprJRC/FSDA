#include "mex.h"

/*
 * quickselectFSmex: k-th order statistic of Y (C mex version of quickselectFS).
 *
 * Usage:
 *   kE = quickselectFSmex(Y, k)
 *   kE = quickselectFSmex(Y, k, kiniindex)
 *   kE = quickselectFSmex(Y, k, kiniindex, inplace)
 *   [kE, Ysor] = quickselectFSmex(...)
 *
 * Inputs:
 *   Y         - real double vector with n elements.
 *   k         - order statistic, natural index between 1 and n.
 *   kiniindex - (optional) index, between 1 and n, of an element of Y that
 *               is supposed to be close to the k-th order statistic; it is
 *               used to choose the first pivot. Default (or []): k, in which
 *               case no oracular swap is done.
 *   inplace   - (optional) default 0: Y is passed by value, i.e. the
 *               function works on an internal copy and Y is not changed.
 *               1: the function works directly on Y, which is reordered.
 *               Use it only when Y can be overwritten: MATLAB variables that
 *               share their data with Y are changed as well.
 *
 * REMARK: for speed, the inputs are not checked (see quickselectFS.m for a
 * MATLAB version with the same interface).
 *
 * Output:
 *   kE        - k-th order statistic, the element of Y larger than exactly
 *               k-1 other elements.
 *   Ysor      - (optional) the reordered array: Ysor(k) = kE, the elements
 *               before k are not larger and those after k are not smaller.
 *
 * Compile: mex quickselectFSmex.c
 */

// The gateway
void
        mexFunction (int nlhs, mxArray *plhs[],
        int nrhs, const mxArray *prhs[])
{
    
    // Input variables.
    double* A;
    mwSize n;
    int k, kiniindex, inplace;
    mxArray *Acopy = NULL;
    
    // Local variable declaration and initialization.
    int left=0;
    int right;
    int position=-1;
    double pivot;
    double buffer;
    double Ak;
    int i;
    
    // Get n, the natural index k and the optional arguments.
    // REMARK: no checks are made on the inputs, for speed and clarity. k and
    // kiniindex must be integers between 1 and n: a value out of range makes
    // the function read and write outside Y.
    n  = mxGetNumberOfElements(prhs[0]);
    k  = (int)mxGetScalar(prhs[1]);
    kiniindex = (nrhs > 2 && !mxIsEmpty(prhs[2])) ? (int)mxGetScalar(prhs[2]) : k;
    inplace   = (nrhs > 3) && (mxGetScalar(prhs[3]) != 0);
    
    // Conversion from natural to C (0-based) indices, done only here.
    k         = k - 1;
    kiniindex = kiniindex - 1;
    
    // Pass by value (default): work on an internal copy of Y.
    if (inplace)
    {
        A = mxGetPr(prhs[0]);
    }
    else
    {
        Acopy = mxDuplicateArray(prhs[0]);
        A = mxGetPr(Acopy);
    }
    
    // CORE ALGORITHM
    
    // Oracular swap: kiniindex supplies the first pivot.
    if (k != kiniindex)
    {
        Ak           = A[k];
        A[k]         = A[kiniindex];
        A[kiniindex] = Ak;
    }
    
    // Initialize the right sentinel.
    right=(int)n-1;
    
    while ( position != k )
    {
        pivot=A[k];
        A[k]=A[right];
        A[right]=pivot;
        
        position=left;
        
        for (i = left; i <= right; i++)
        {         
            if(A[i]<pivot)
            {      
                buffer=A[i];
                A[i]=A[position];
                A[position]=buffer;
                
                position=position+1;
            }
        }
        
        A[right]=A[position];
        A[position]=pivot;
        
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
    
    // Return the reordered array if requested, otherwise release the copy.
    if (nlhs > 1)
        plhs[1] = inplace ? mxDuplicateArray(prhs[0]) : Acopy;
    else if (Acopy != NULL)
        mxDestroyArray(Acopy);
    
    return;
}
