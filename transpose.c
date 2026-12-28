#include <stdlib.h>
float*transpose(float* A, int rows, int cols)
{
    float* B = (float*)malloc(cols * rows * sizeof(float));
    if (B == NULL) {
        // Handle memory allocation failure
        return NULL;
    }

    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            B[j * rows + i] = A[i * cols + j];
        }
    }

    return B;
}