// Метод бисекции нахождения всех собственных значений симметричной матрицы с приве-
// дением ее к трехдиагональному виду методом отражений и вычислением числа перемен
// знака в последовательности главных миноров с помощью реккурентных формул.

#include "functions.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <limits>
#include <string>
#include <vector>

using namespace std;

int integer(const char* s) {
    size_t pos;
    int x = stoi(s, &pos);
    return s[pos] == '\0' ? x : -1;
}

int usage() {
    fprintf(stderr, "Запуск: %s\n", "./a.out n m eps k [filename при k=0] [p]");
    return 1;
}

int main(int argc, char** argv) try {
    if (argc < 5 || argc > 7) return usage();
    int n = integer(argv[1]), m = integer(argv[2]), k = integer(argv[4]);
    size_t pos;
    double eps = stod(argv[3], &pos);
    int next = (k == 0 ? 6 : 5);
    if (argc != next && argc != next + 1) return usage();
    int p = argc == next + 1 ? integer(argv[next]) : 4;
    if (n <= 0 || m < 0 || k < 0 || k > 4 || p < 1 ||
        argv[3][pos] != '\0' || !isfinite(eps) || eps <= 0) return usage();
    p = min(n, p);

    if (size_t(n) > vector<double>().max_size() / n) throw bad_alloc();
    vector<double> a(size_t(n) * n), x(n), v(n), w(n);
    if (!initMatrix(n, k, k == 0 ? argv[5] : nullptr, a.data())) {
        fprintf(stderr, "Ошибка чтения файла или матрица несимметрична.\n");
        return 2;
    }
    printf("A:\n");
    printMatrix(a.data(), n, n, m);
    Invariants original = invariants(n, a.data());

    auto start = chrono::steady_clock::now();
    if (!eigenvalues(n, a.data(), x.data(), eps, v.data(), w.data(), p)) {
        fprintf(stderr, "Ошибка запуска потоков или переполнение результата.\n");
        return 3;
    }
    double time = chrono::duration<double>(chrono::steady_clock::now() - start).count();

    printf("Eigenvalues:\n");
    printMatrix(x.data(), 1, n, m);
    double r1, r2;
    residuals(n, x.data(), original, r1, r2);
    printf("R1 = %.6e\nR2 = %.6e\np = %d\nTime = %.6f s\n", r1, r2, p, time);
    return 0;
} catch (const bad_alloc&) {
    fprintf(stderr, "Недостаточно памяти.\n");
    return 4;
} catch (const exception&) {
    return usage();
}
