#include <stddef.h>
#include "../matrix.h"

static float minor2x2(float* A, int r0, int r1, int c0, int c1)
{
    return A[r0 * 3 + c0] * A[r1 * 3 + c1]
         - A[r0 * 3 + c1] * A[r1 * 3 + c0];
}

float* adjoint(float* A, int rows, int cols)
{
    static float adj[9];

    if (A == NULL || rows != 3 || cols != 3)
    {
        return NULL;
    }

    /* adj[i][j] = C[j][i] = (-1)^(i+j) * minor(rows != j, cols != i) */
    adj[0] =  minor2x2(A, 1, 2, 1, 2);   /* C00 */
    adj[1] = -minor2x2(A, 0, 2, 1, 2);   /* C10 */
    adj[2] =  minor2x2(A, 0, 1, 1, 2);   /* C20 */
    adj[3] = -minor2x2(A, 1, 2, 0, 2);   /* C01 */
    adj[4] =  minor2x2(A, 0, 2, 0, 2);   /* C11 */
    adj[5] = -minor2x2(A, 0, 1, 0, 2);   /* C21 */
    adj[6] =  minor2x2(A, 1, 2, 0, 1);   /* C02 */
    adj[7] = -minor2x2(A, 0, 2, 0, 1);   /* C12 */
    adj[8] =  minor2x2(A, 0, 1, 0, 1);   /* C22 */

    return adj;
}
