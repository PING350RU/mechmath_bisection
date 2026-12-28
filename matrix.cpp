#include "functions.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>

using namespace std;

double formula(int k, int n, int i, int j) {
    switch (k) {
    case 1:
        return n - max(i, j) + 1;
    case 2:
        if (i == j) return 2;
        return abs(i - j) == 1 ? -1 : 0;
    case 3:
        if (j == n) return i;
        if (i == n) return j;
        return i == j ? 1 : 0;
    case 4:
        return 1.0 / (i + double(j) - 1);
    default:
        return 0;
    }
}

bool initMatrix(int n, int k, const char* file, double* a) {
    ifstream input;
    if (k == 0) {
        input.open(file);
        if (!input) return false;
    }
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            double& value = a[size_t(i) * n + j];
            if (k != 0) {
                value = formula(k, n, i + 1, j + 1);
            } else {
                if (!(input >> value) || !isfinite(value)) return false;
                if (j < i && value != a[size_t(j) * n + i]) return false;
            }
        }
    }
    if (k == 0) {
        input >> ws;
        if (!input.eof()) return false;
    }
    return true;
}

void printMatrix(const double* a, int rows, int cols, int m) {
    for (int i = 0; i < min(rows, m); ++i) {
        for (int j = 0; j < min(cols, m); ++j)
            printf(" %10.3e", a[size_t(i) * cols + j]);
        printf("\n");
    }
}

struct Sum {
    double value = 0, error = 0;
    void add(double x) {
        double y = x - error;
        double t = value + y;
        error = (t - value) - y;
        value = t;
    }
};

Invariants invariants(int n, const double* a) {
    size_t count = size_t(n) * n;
    double scale = 0;
    for (size_t i = 0; i < count; ++i) scale = max(scale, abs(a[i]));
    if (scale == 0) scale = 1;

    Sum trace, squares;
    for (int i = 0; i < n; ++i) {
        trace.add(a[size_t(i) * n + i] / scale);
        for (int j = 0; j < n; ++j) {
            double t = a[size_t(i) * n + j] / scale;
            squares.add(t * t);
        }
    }
    return {scale, trace.value, sqrt(squares.value)};
}

void residuals(int n, const double* x, Invariants original, double& r1, double& r2) {
    Sum trace, squares;
    for (int i = 0; i < n; ++i) {
        double t = x[i] / original.scale;
        trace.add(t);
        squares.add(t * t);
    }
    r1 = abs(original.trace - trace.value) * original.scale;
    r2 = abs(original.norm - sqrt(squares.value)) * original.scale;
}
