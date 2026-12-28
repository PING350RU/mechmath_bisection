#include "functions.h"
#include "parallel.h"
#include <algorithm>
#include <cmath>

using namespace std;

struct Task {
    int n;
    double *a, *x, *v, *w;
    int first;
    double left, right, eps;
};

static double dot(const double* a, const double* b, int n) {
    double s0 = 0, s1 = 0, s2 = 0, s3 = 0;
    int i = 0;
    for (; i <= n - 4; i += 4) {
        s0 += a[i] * b[i];
        s1 += a[i+1] * b[i+1];
        s2 += a[i+2] * b[i+2];
        s3 += a[i+3] * b[i+3];
    }
    for (; i < n; ++i) s0 += a[i] * b[i];
    return (s0 + s1) + (s2 + s3);
}

static void product(const Task& t, int begin, int end) {
    int s = t.first;
    for (int i = begin; i < end; ++i) {
        const double* row = t.a + size_t(i) * t.n;
        t.w[i] = 2 * dot(row + s, t.v + s, t.n - s);
    }
}

static void update(const Task& t, int begin, int end) {
    for (int i = begin; i < end; ++i) {
        double* row = t.a + size_t(i) * t.n;
        double vi = t.v[i], wi = t.w[i];
        for (int j = t.first; j < t.n; ++j)
            row[j] -= vi * t.w[j] + wi * t.v[j];
    }
}

static void tridiagonal(Task& t, Team& team) {
    int n = t.n;
    double *v = t.v, *w = t.w;
    for (int k = 0; k < n - 2; ++k) {
        int s = k + 1;
        t.first = s;
        double* row = t.a + size_t(k) * n;
        double tail = 0;
        for (int j = s + 1; j < n; ++j) tail = max(tail, abs(row[j]));
        if (tail == 0) continue;

        double scale = max(abs(row[s]), tail);
        for (int j = s; j < n; ++j) v[j] = row[j] / scale;
        double alpha = -copysign(sqrt(dot(v+s, v+s, n-s)), v[s]);
        v[s] -= alpha;
        double length = sqrt(dot(v+s, v+s, n-s));
        for (int j = s; j < n; ++j) v[j] /= length;

        row[s] = t.a[size_t(s) * n + k] = alpha * scale;
        for (int j = s + 1; j < n; ++j) row[j] = t.a[size_t(j) * n + k] = 0;

        bool parallel = n - s >= 256;
        if (parallel) team.run(product, t, s, n);
        else product(t, s, n);
        double correction = dot(v+s, w+s, n-s);
        for (int i = s; i < n; ++i) w[i] -= correction * v[i];

        // H B H = B - v w^T - w v^T.
        if (parallel) team.run(update, t, s, n);
        else update(t, s, n);
    }
}

// После отражений v хранит диагональ, w — квадраты поддиагонали.
static int sturm(const Task& t, double z) {
    int count = 0;
    double older = 0, prev = 1;
    bool negative = false;
    for (int i = 0; i < t.n; ++i) {
        if (t.w[i] == 0) { 
            older = 0;
            prev = 1;
            negative = false;
        }
        double cur = (t.v[i] - z) * prev - t.w[i] * older;
        if (cur != 0) {
            if ((cur < 0) != negative) ++count;
            negative = cur < 0;
        }
        older = prev;
        prev = cur;
        double size = max(abs(older), abs(prev));
        if (size > 1e100) {
            older *= 1e-100;
            prev *= 1e-100;
        } else if (size < 1e-100) {
            older *= 1e100;
            prev *= 1e100;
        }
    }
    return count;
}

static void bisect(const Task& t, int begin, int end, double l, double r) {
    while (r - l > t.eps) {
        double mid = (l + r) / 2;
        if (mid == l || mid == r) break;
        int count = sturm(t, mid);
        if (count <= begin) l = mid;
        else if (count >= end) r = mid;
        else {
            bisect(t, begin, count, l, mid);
            begin = count;
            l = mid;
        }
    }
    for (int i = begin; i < end; ++i) t.x[i] = (l + r) / 2;
}

static void spectrum(const Task& t, int begin, int end) {
    bisect(t, begin, end, t.left, t.right);
}

bool eigenvalues(int n, double* a, double* x, double eps, double* v, double* w, int p) {
    size_t entries = size_t(n) * n;
    double scale = 0;
    for (size_t i = 0; i < entries; ++i) scale = max(scale, abs(a[i]));
    if (scale == 0) {
        fill(x, x+n, 0.0);
        return true;
    }
    for (size_t i = 0; i < entries; ++i) a[i] /= scale;

    Team team(p);
    if (!team.ready()) return false;
    Task t{n, a, x, v, w, 0, a[0], a[0], eps / max(1.0, scale)};
    tridiagonal(t, team);

    for (int i = 0; i < n; ++i) {
        double* row = a + size_t(i) * n;
        double below = i > 0 ? row[i-1] : 0;
        double above = i+1 < n ? row[i+1] : 0;
        double radius = abs(below) + abs(above);
        v[i] = row[i];
        w[i] = below * below;
        t.left = min(t.left, v[i] - radius);
        t.right = max(t.right, v[i] + radius);
    }
    team.run(spectrum, t, 0, n);
    for (int i = 0; i < n; ++i) {
        x[i] *= scale;
        if (!isfinite(x[i])) return false;
    }
    return true;
}
