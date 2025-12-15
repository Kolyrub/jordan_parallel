#ifndef PARALLEL_H
#define PARALLEL_H

#include <pthread.h>

// Структура для задач потока
struct ThreadTask {
    int task_id;            // 0=нормировка, 1=исключение, 2=умножение матрицы на вектор, 3=скалярное произведение
    int start_idx;
    int end_idx;
    double** A;
    double* b;
    double* x;
    double* result;
    int n;
    int current_i;
    double divisor;
    pthread_barrier_t* barrier;
    bool* done;
    int num_threads;
    int thread_id;
};

// Функции для работы с потоками
void init_threads(int num_threads);
void destroy_threads();
void parallel_normalize(int n, double** A, double* b, int i, double divisor);
void parallel_eliminate(int n, double** A, double* b, int i);
void parallel_matvec_mult(int n, double** A, double* x, double* Ax);
double parallel_dot_product(int n, double* a, double* b);

#endif