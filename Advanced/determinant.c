#include <stddef.h>
#include "../matrix.h"

float* determinant3x3(float* A)
{
    static float det;

    if (A == NULL)
    {
        return NULL;
    }

    det = A[0] * (A[4] * A[8] - A[5] * A[7])
        - A[1] * (A[3] * A[8] - A[5] * A[6])
        + A[2] * (A[3] * A[7] - A[4] * A[6]);

    return &det;
}
