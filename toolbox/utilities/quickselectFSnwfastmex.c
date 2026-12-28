/*
 * quickselectFSnwfastmex: weighted order statistic with positive and negative
 * weights (used by quickselectFSnw when its
 * option fast is true).
 *
 * Usage:
 *   [kD, kW, kstar] = quickselectFSnwfastmex(D, W, p)
 *   [kD, kW, kstar] = quickselectFSnwfastmex(D, W, p, inplace)
 *   [kD, kW, kstar] = quickselectFSnwfastmex(D, W, p, inplace, kiniindex)
 *   [kD, kW, kstar, Dr, Wr] = quickselectFSnwfastmex(...)
 *
 * Inputs:
 *   D, W    - real double vectors of n data and n weights.
 *   p       - order of the weighted quantile, 0 < p <= 1 (0.5: weighted median).
 *   inplace - (optional) default 0: the function works on internal copies, D
 *             and W are not changed. 1: it works directly on D and W, which
 *             are reordered, with the MATLAB variables that share their data.
 *   kiniindex - (optional) position in D of an element expected to be close
 *             to the solution: it is the first pivot. Default ([] or absent):
 *             the pivot of [FAST 2].
 *
 * Outputs:
 *   kD, kW  - the weighted order statistic and its weight.
 *   kstar   - its natural (1-based) position in the reordered arrays.
 *   Dr, Wr  - (optional) the reordered data and weights, partitioned
 *             around kstar.
 *
 * The solution is that of the data sign(W).*D with weights abs(W) (Arce 1998);
 * kD, kW, Dr and Wr have the original signs. With inplace = 1 and less than
 * four outputs, D and W are left as sign(W).*D and abs(W), reordered.
 *
 * The code is that of quickselectFSwfastmex.c, compiled with QS_SIGNED: the two
 * files must be in the same folder.
 *
 * Compile: mex quickselectFSnwfastmex.c
 */
#define QS_SIGNED
#include "quickselectFSwfastmex.c"
