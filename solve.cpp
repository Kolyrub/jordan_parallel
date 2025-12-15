#include <iostream>
#include <fstream>
#include <iomanip>
#include <cmath>
#include <algorithm>
#include "solve.h"
#include "jordalgpar.h"
#include "parallel.h"

using namespace std;


double formula(int k, int n, int i, int j) {
    if (k == 1) {
        return n - max(i, j) + 1;
    } else if (k == 2) {
        return max(i, j);
    } else if (k == 3) {
        return abs(i - j);
    } else if (k == 4) {
        return 1.0 / (i + j - 1);
    }
    return 0.0;
}


double** init_matrix(double** A, int n, int k, const char* filename) {
    if (k == 0) {
        ifstream file(filename);
        if (!file.is_open()) {
            cerr << "не открывается файл: " << filename << endl;
            exit(1);
        }
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                file >> A[i][j];
                if (file.fail()) {
                    cerr << "не удалось считать матрицу из" << endl;
                    exit(1);
                }
            }
        }
        file.close();
    } else {
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                A[i][j] = formula(k, n, i + 1, j + 1);
            }
        }
    }
    return A;
}

// Функция инициализации вектора b
double* init_vector(double* b, int n, double** A) {
    for (int i = 0; i < n; i++) {
        b[i] = 0.0;
        for (int k = 0; k <= (n + 1) / 2; k++) {
            int j = 2 * k + 1;
            if (j <= n) {
                b[i] += A[i][j - 1];
            }
        }
    }
    return b;
}


void print_matrix(int n, int m, double** A) {
    int rows = std::min(n, m);
    int cols = std::min(n, m);
    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            cout << " " << scientific << setw(10) << setprecision(1) << A[i][j];
        }
        cout << endl;
    }
}


void print_vector(int n, int m, double* x) {
    int size = std::min(n, m);
    for (int i = 0; i < size; i++) {
        cout << " " << scientific << setw(10) << setprecision(1) << x[i];
    }
    cout << endl;
}


double compute_residual(int n, double** A, double* b, double* x, int num_threads) {
    double* Ax = new double[n];
    
    // Параллельное умножение матрицы на вектор
    parallel_matvec_mult(n, A, x, Ax);
    
    // Параллельное вычисление норм
    double norm_b = parallel_dot_product(n, b, b);
    
    // Вычисление невязки параллельно
    double* diff = new double[n];
    for (int i = 0; i < n; i++) {
        diff[i] = Ax[i] - b[i];
    }
    double norm_residual = parallel_dot_product(n, diff, diff);
    
    norm_b = sqrt(norm_b);
    norm_residual = sqrt(norm_residual);
    
    delete[] Ax;
    delete[] diff;
    
    if (norm_b < 1e-15) return norm_residual;
    return norm_residual / norm_b;
}


double compute_error(int n, double* x) {
    double* xr = new double[n];
    for (int i = 0; i < n; i++) {
        xr[i] = (i % 2 == 0) ? 1.0 : 0.0;
    }

    double error = 0.0;
    for (int i = 0; i < n; i++) {
        double diff = x[i] - xr[i];
        error += diff * diff;
    }

    delete[] xr;
    return sqrt(error);
}


void solve_system(int n, int m, int k, int num_threads, const char* filename) {
    // Инициализируем потоки
    init_threads(num_threads);
    
    double** A1 = new double*[n];
    double* b1 = new double[n];
    for (int i = 0; i < n; i++) {
        A1[i] = new double[n];
    }
    
    A1 = init_matrix(A1, n, k, filename);
    b1 = init_vector(b1, n, A1);
    
    cout << "Исходная матрица:" << endl;
    print_matrix(n, m, A1);
    
    double* x = new double[n];
    jordan_solve(n, A1, b1, x, num_threads);
    
    // Восстанавливаем исходную матрицу и вектор для вычисления невязки
    A1 = init_matrix(A1, n, k, filename);
    b1 = init_vector(b1, n, A1);
    
    double residual = compute_residual(n, A1, b1, x, num_threads);
    double error = compute_error(n, x);
    
    cout << "Полученное решение:" << endl;
    print_vector(n, m, x);
    cout << "Норма невязки: " << scientific << setprecision(1) << residual << endl;
    cout << "Норма погрешности: " << scientific << setprecision(1) << error << endl;
    
    // Очищаем потоки
    destroy_threads();
    
    // Освобождаем память
    for (int i = 0; i < n; i++) {
        delete[] A1[i];
    }
    delete[] A1;
    delete[] b1;
    delete[] x;
}