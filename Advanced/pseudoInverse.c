#include "../matrix.h"
#include <stdlib.h>
#include <math.h>

// Helper: Transpose a matrix
static float* transpose(const float* A, int rows, int cols) {
    float* AT = (float*)malloc(rows * cols * sizeof(float));
    if (!AT) return NULL;
    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            AT[j * rows + i] = A[i * cols + j];
        }
    }
    return AT;
}

// Helper: Matrix multiplication (C = A * B)
static float* multiply(const float* A, const float* B, int rowsA, int colsA, int colsB) {
    float* C = (float*)malloc(rowsA * colsB * sizeof(float));
    if (!C) return NULL;
    for (int i = 0; i < rowsA; i++) {
        for (int j = 0; j < colsB; j++) {
            float sum = 0;
            for (int k = 0; k < colsA; k++) {
                sum += A[i * colsA + k] * B[k * colsB + j];
            }
            C[i * colsB + j] = sum;
        }
    }
    return C;
}

// Helper: Invert a square matrix using Gaussian elimination with partial pivoting
static float* invert(const float* A, int n) {
    float* res = (float*)malloc(n * n * sizeof(float));
    float* temp = (float*)malloc(n * n * sizeof(float));
    if (!res || !temp) {
        free(res);
        free(temp);
        return NULL;
    }

    // Initialize identity matrix and copy A to temp
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            temp[i * n + j] = A[i * n + j];
            res[i * n + j] = (i == j) ? 1.0f : 0.0f;
        }
    }

    for (int i = 0; i < n; i++) {
        // Partial pivoting
        int pivot = i;
        for (int j = i + 1; j < n; j++) {
            if (fabs(temp[j * n + i]) > fabs(temp[pivot * n + i])) {
                pivot = j;
            }
        }

        // Swap rows in temp and res
        if (pivot != i) {
            for (int j = 0; j < n; j++) {
                float t = temp[i * n + j];
                temp[i * n + j] = temp[pivot * n + j];
                temp[pivot * n + j] = t;

                t = res[i * n + j];
                res[i * n + j] = res[pivot * n + j];
                res[pivot * n + j] = t;
            }
        }

        // Check for singularity
        if (fabs(temp[i * n + i]) < 1e-9) {
            free(temp);
            free(res);
            return NULL;
        }

        // Gaussian elimination
        float factor = temp[i * n + i];
        for (int j = 0; j < n; j++) {
            temp[i * n + j] /= factor;
            res[i * n + j] /= factor;
        }

        for (int k = 0; k < n; k++) {
            if (k != i) {
                float f = temp[k * n + i];
                for (int j = 0; j < n; j++) {
                    temp[k * n + j] -= f * temp[i * n + j];
                    res[k * n + j] -= f * res[i * n + j];
                }
            }
        }
    }

    free(temp);
    return res;
}

float* pseudoInverse(float* A, int rows, int cols) {
    if (A == NULL || rows <= 0 || cols <= 0) {
        return NULL;
    }

    // 1. Compute A^T (cols x rows)
    float* AT = transpose(A, rows, cols);
    if (!AT) return NULL;

    // 2. Compute A^T * A (cols x cols)
    float* ATA = multiply(AT, A, cols, rows, cols);
    if (!ATA) {
        free(AT);
        return NULL;
    }

    // 3. Compute (A^T * A)^-1 (cols x cols)
    float* ATA_inv = invert(ATA, cols);
    if (!ATA_inv) {
        free(AT);
        free(ATA);
        return NULL;
    }

    // 4. Compute (A^T * A)^-1 * A^T (cols x rows)
    float* result = multiply(ATA_inv, AT, cols, cols, rows);

    // Cleanup
    free(AT);
    free(ATA);
    free(ATA_inv);

    return result;
}
