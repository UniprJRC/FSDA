/*
 * quickselectFSnw3waysmex: weighted order statistic with three-way partition,
 * for tied data (used by quickselectFSnw when its option ties is true).
 *
 * Usage:
 *   [kD, kW, kstar] = quickselectFSnw3waysmex(D, W, p)
 *   [kD, kW, kstar] = quickselectFSnw3waysmex(D, W, p, inplace)
 *   [kD, kW, kstar] = quickselectFSnw3waysmex(D, W, p, inplace, kiniindex)
 *   [kD, kW, kstar, Dr, Wr] = quickselectFSnw3waysmex(...)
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
 * mean weight in the window. With respect to the first version (k+1 or
 * k-1 on the whole array, and a new sum of all the weights on the left of
 * k), the cost becomes linear in practice for any p.
 *
 * TREATMENT OF TIED DATA (three-way partition)
 * The blocks labelled [TIES 1] ... [TIES 7] are what was added or changed
 * with respect to quickselectFSnwmex. The rest is the same.
 *
 * Why: the usual pass of quickselectFS moves on the left only the elements
 * SMALLER than the pivot. Those EQUAL to it stay on the right, and the next
 * passes place them one at a time: with g equal elements, up to g passes on
 * the window, i.e. a quadratic cost when the data have few distinct values.
 * How: when the new pivot has the same value as the last pivot placed on the
 * left, there are ties. One more pass collects all of them, and from there
 * on they are treated as a single element, the group [gs,ge], with weight Wg.
 *
 * [TIES 1] The additional variables: haslv, lv, lp, gs, ge, Wg.
 *          Reason: to recognise a tie with one comparison per pass, and to
 *          remember where the group of equal elements is.
 * [TIES 2] The second pass: all the elements equal to lv go to the left.
 *          Reason: one pass for the whole group, in place of one pass for
 *          each of its elements.
 * [TIES 3] Position k falls in the group: its limits gs and ge are set.
 *          Reason: the elements of the group are equal, so the element in k
 *          is already in place and no other pass is needed.
 * [TIES 4] After a usual pass, lv and lp are updated and the group is the
 *          element k alone.
 *          Reason: the next pivot is compared with lv, see [TIES 2].
 * [TIES 5] The conditions on the weights are checked with Wg, the weight of
 *          the group, in place of the weight of the element k.
 *          Reason: one check decides for all the equal elements.
 * [TIES 6] The solution is in the group: choice of the element k in it.
 *          Reason: kD is known, but kW and kstar must also satisfy the
 *          definition of weighted order statistic.
 * [TIES 7] The solution is not in the group: it is discarded as a whole.
 *          Reason: if only k was discarded, the other equal elements would
 *          be examined again, one at a time.
 *
 * If no tie is met, blocks 2 and 3 are never executed, gs = ge = k, Wg is
 * the weight of k, and the steps are exactly those of quickselectFSnwmex.
 *
 * Remark: n is taken from numel(D) and is no longer an input argument.
 * The only checks are those that avoid crashes: D and W must be double
 * arrays of the same length, and 0 < p <= 1.
 *
 * Compile: mex quickselectFSnw3waysmex.c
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
        mexErrMsgIdAndTxt("FSDA:quickselectFSnw3waysmex:WrongInput",
                "D and W must be real, full, double arrays.");
    if ((int)mxGetNumberOfElements(prhs[1]) != n || !(p > 0.0 && p <= 1.0))
        mexErrMsgIdAndTxt("FSDA:quickselectFSnw3waysmex:WrongInput",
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
            mexErrMsgIdAndTxt("FSDA:quickselectFSnw3waysmex:WrongInput",
                    "kiniindex must be between 1 and numel(D).");
        if (kini != k)
        {
            double t;
            t = D[k]; D[k] = D[kini]; D[kini] = t;
            t = W[k]; W[k] = W[kini]; W[kini] = t;
            bool sb = sWb[k]; sWb[k] = sWb[kini]; sWb[kini] = sb;
        }
    }
    
    // [TIES 1] Additional variables.
    //   lv : value of the last pivot placed on the left of the window
    //   D[left..right]. No element of the window is smaller than lv. It
    //   is used only if haslv is 1: haslv = 0 means that there is no such
    //   pivot.
    //   lp : position of that pivot, i.e. of the first element equal to
    //   lv.
    //   gs, ge : first and last position of the group of elements equal
    //   to the one in position k. gs = ge = k as long as no tie is met.
    //   Wg : weight of the group.
    int    haslv = 0, lp = 0, gs = 0, ge = 0;
    double lv = 0.0, Wg;
    
    double last;                    // length of the previous scan
    
    while ( BleichOverton )
    {
        position=-1;
        last = INFINITY;
        
        //The internal loop is like in quickselectFS %%  
        while ( position != k )
        {
            
            if (haslv && D[k] == lv)
            {
                // [TIES 2] The new pivot is equal to the last one placed on
                //           the left: there are ties. The usual pass would
                //           place only one of them. This pass uses "equal
                //           to lv" in place of "smaller than the pivot",
                //           and moves all the elements equal to lv on the
                //           left of the window, next to the first one
                //           (position lp). The elements that remain on the
                //           right are all larger than lv.
                position = left;
                for (int i = left; i <= right; i++)
                {
                    if(D[i]==lv)
                    {
                        buffer = D[i];
                        D[i]   = D[position];
                        D[position] = buffer;
                        
                        buffer = W[i];
                        W[i]   = W[position];
                        W[position] = buffer;
                        
                        // Swap sWb if signs are different
                        if (sWb[i] != sWb[position])
                        {
                            sWb[i] = !sWb[i];
                            sWb[position] = !sWb[position];
                        }
                        
                        position=position+1;
                    }
                }
                // [TIES 3] The equal elements now end in position-1. If k
                //           is among them, the group that contains k is
                //           complete and the internal loop can stop. The
                //           group starts in lp, or in lo if the element in
                //           lp was already discarded with the part on the
                //           left of lo.
                left = position;
                if (position > k)
                {
                    gs = (lp > lo) ? lp : lo;
                    ge = position - 1;
                    position = k;
                }
                else
                {
                    // k is on the right of the group: the search continues
                    // there.
                    position = -1;
                }
                continue;
            }
            
            // Ordered data: if the last scan discarded too little, move another element in k,
            // as in quickselectFSwmex. Necessary for a scan without the if
            if (right-left > 0.875*last)
            {
                int j = left + (int)((right-left+1.0)*fmod(0.618034*((double)left+right+2.0), 1.0));
                buffer = D[j]; D[j] = D[k]; D[k] = buffer;
                buffer = W[j]; W[j] = W[k]; W[k] = buffer;
                bufferBool = sWb[j]; sWb[j] = sWb[k]; sWb[k] = bufferBool;
                if (haslv && D[k] == lv) continue;      // the new pivot is a tie: pass [TIES 2]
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
            
            for (int i = left; i < right; i++)
            {
                int smaller = D[i]<pivotD;
                
                // Always, also when D[i] is not smaller. The four values are read before they are written
                double di = D[i],        wi = W[i];
                double dp = D[position], wp = W[position];
                D[i]        = dp;   W[i]        = wp;
                D[position] = di;   W[position] = wi;
                
                bufferBool = sWb[i];    // sign of the weight
                sWb[i]     = sWb[position];
                sWb[position] = bufferBool;
                
                position=position+smaller;
            }
            
            D[right]    = D[position];
            D[position] = pivotD;
            
            W[right]    = W[position];
            W[position] = pivotW;
            
            // Swap sWb if signs are different
            if (sWb[right] != sWb[position])
            {
                sWb[right] = !sWb[right];
                sWb[position] = !sWb[position];
            }
            
            if  (position < k)
            {
                left  = position + 1;
                // [TIES 4] The pivot was placed on the left of the new
                //           window: its value and position are kept, to
                //           recognise the elements equal to it.
                haslv = 1;
                lv    = pivotD;
                lp    = position;
            }
            else
            {
                right = position - 1;
            }
            // [TIES 4] After a usual pass the group is the pivot alone.
            gs = position;
            ge = position;
            
        }
        
        // Checks on weights extends Bleich-Overton %%
        // Le is the weight L of the elements discarded on the left of the
        // window plus the weight of D[lo..gs-1].
        // [TIES 5] The conditions are those of quickselectFSnwmex, with
        //           the group [gs,ge] in place of the element k: Le is the
        //           weight on the left of the group (it was on the left of
        //           k) and Wg the weight of the group (it was the weight of
        //           k). As the elements of the group are equal, their order
        //           does not matter, and one check is enough for all of
        //           them.
        Le = L;            // Le = L + sum(W(lo:gs-1));
        for(int j = lo; j < gs; j++)
        {
            Le += W[j];
        }
        Wg = 0.0;
        for(int j = gs; j <= ge; j++)
        {
            Wg += W[j];
        }
        
        // Apply tolerance to Bleich-Overton condition
        if ((Le-p<=tol) && (p-Le-Wg<=tol))
        {
            // The condition is met: stop computation.
            // [TIES 6] The value of the solution is found. Inside the
            //           group, k is the first element that reaches the
            //           weight p, so that kW and kstar also satisfy the
            //           definition of weighted order statistic. With gs =
            //           ge the loop is not executed.
            k = gs;
            while (k < ge && p-Le-W[k] > tol)
            {
                Le += W[k];
                k++;
            }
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
            if  (Wg < 2*(p-Le))
            {
                // Need to add weight to reach the condition in point 5:
                // the solution is on the right of the group. D[lo..ge] is
                // discarded and its weight is added to L.
                Wa -= (Le-L) + Wg;
                L   = Le + Wg;
                // [TIES 7] The whole group is discarded, not only the
                //           element k: the new window starts after ge. lv
                //           and lp are updated, because other elements
                //           equal to the discarded ones can still be in the
                //           window, if the second pass was not needed to
                //           place k.
                lo  = ge+1;
                haslv = 1;
                lv    = D[ge];
                lp    = ge;
            }
            else
            {
                // Here, we have that Wg > 2*(p-Le). Need to remove
                // weight: the solution is on the left of the group.
                // D[gs..hi] is discarded.
                Wa = Le - L;
                // [TIES 7] The whole group is discarded, not only the
                //           element k: the new window ends before gs. The
                //           left end of the window goes back to lo, where
                //           the elements can be smaller than lv: haslv is
                //           set to 0, so that no comparison is made with
                //           it.
                hi = gs-1;
                haslv = 0;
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
