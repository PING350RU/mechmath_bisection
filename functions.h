#pragma once

double formula(int k, int n, int i, int j);
bool initMatrix(int n, int k, const char* file, double* a);
void printMatrix(const double* a, int rows, int cols, int m);

struct Invariants {
    double scale, trace, norm;
};

Invariants invariants(int n, const double* a);
void residuals(int n, const double* x, Invariants original, double& r1, double& r2);

// a перезаписывается, x, v и w имеют длину n.
bool eigenvalues(int n, double* a, double* x, double eps, double* v, double* w, int p);
