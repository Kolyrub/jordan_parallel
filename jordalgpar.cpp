#include <iostream>
#include <cmath>
#include <pthread.h>
#include <vector>
#include <algorithm>
#include "jordalgpar.h"
#include "parallel.h"
#include <limits>
using namespace std;

// Глобальные переменные для пула потоков
static pthread_t* threads = nullptr;
static ThreadTask* thread_tasks = nullptr;
static int global_num_threads = 0;
static pthread_barrier_t global_barrier;
static bool threads_active = false;
static double* partial_dot_results = nullptr;
static bool* thread_done_flags = nullptr;

// Функция рабочего потока
void* thread_worker(void* arg) {
    ThreadTask* task = (ThreadTask*)arg;
    
    while (true) {
        pthread_barrier_wait(task->barrier);
        
        if (*task->done) break;
        
        switch (task->task_id) {
            case 0: { // Нормировка строки
                for (int j = task->start_idx; j < task->end_idx; j++) {
                    task->A[task->current_i][j] /= task->divisor;
                }
                break;
            }
                
            case 1: { // Исключение строк
                for (int j = task->start_idx; j < task->end_idx; j++) {
                    if (j != task->current_i) {
                        double factor = task->A[j][task->current_i];
                        for (int col = task->current_i; col < task->n; col++) {
                            task->A[j][col] -= factor * task->A[task->current_i][col];
                        }
                        task->b[j] -= factor * task->b[task->current_i];
                    }
                }
                break;
            }
                
            case 2: { // Умножение матрицы на вектор
                for (int i = task->start_idx; i < task->end_idx; i++) {
                    task->result[i] = 0.0;
                    for (int j = 0; j < task->n; j++) {
                        task->result[i] += task->A[i][j] * task->x[j];
                    }
                }
                break;
            }
                
            case 3: { // Скалярное произведение
                double sum = 0.0;
                for (int i = task->start_idx; i < task->end_idx; i++) {
                    sum += task->x[i] * task->b[i];
                }
                partial_dot_results[task->thread_id] = sum;
                break;
            }
        }
        
        pthread_barrier_wait(task->barrier);
    }
    
    return nullptr;
}

// Инициализация пула потоков
void init_threads(int num_threads) {
    if (threads_active && global_num_threads == num_threads) return;
    
    if (threads_active) {
        destroy_threads();
    }
    
    global_num_threads = num_threads;
    threads = new pthread_t[num_threads];
    thread_tasks = new ThreadTask[num_threads];
    partial_dot_results = new double[num_threads];
    thread_done_flags = new bool[num_threads];
    
    pthread_barrier_init(&global_barrier, nullptr, num_threads + 1);
    
    for (int t = 0; t < num_threads; t++) {
        thread_tasks[t].task_id = -1;
        thread_tasks[t].thread_id = t;
        thread_tasks[t].num_threads = num_threads;
        thread_tasks[t].barrier = &global_barrier;
        thread_tasks[t].done = &thread_done_flags[t];
        thread_done_flags[t] = false;
        pthread_create(&threads[t], nullptr, thread_worker, &thread_tasks[t]);
    }
    
    threads_active = true;
}

// Завершение работы потоков
void destroy_threads() {
    if (!threads_active) return;
    
    for (int t = 0; t < global_num_threads; t++) {
        thread_done_flags[t] = true;
    }
    
    pthread_barrier_wait(&global_barrier);
    
    for (int t = 0; t < global_num_threads; t++) {
        pthread_join(threads[t], nullptr);
    }
    
    pthread_barrier_destroy(&global_barrier);
    
    delete[] threads;
    delete[] thread_tasks;
    delete[] partial_dot_results;
    delete[] thread_done_flags;
    
    threads = nullptr;
    thread_tasks = nullptr;
    partial_dot_results = nullptr;
    thread_done_flags = nullptr;
    threads_active = false;
    global_num_threads = 0;
}

// Параллельная нормировка строки
void parallel_normalize(int n, double** A, double* b, int i, double divisor) {
    if (global_num_threads <= 1) {
        // Последовательная версия
        for (int j = i; j < n; j++) {
            A[i][j] /= divisor;
        }
        b[i] /= divisor;
        return;
    }
    
    // Распределяем столбцы между потоками
    int total_cols = n - i;
    if (total_cols <= 0) return;
    
    int cols_per_thread = total_cols / global_num_threads;
    int remaining_cols = total_cols % global_num_threads;
    int current_col = i;
    
    for (int t = 0; t < global_num_threads; t++) {
        thread_tasks[t].task_id = 0;
        thread_tasks[t].A = A;
        thread_tasks[t].n = n;
        thread_tasks[t].current_i = i;
        thread_tasks[t].divisor = divisor;
        
        thread_tasks[t].start_idx = current_col;
        int extra = (t < remaining_cols) ? 1 : 0;
        thread_tasks[t].end_idx = current_col + cols_per_thread + extra;
        
        // Защита от выхода за границы
        if (thread_tasks[t].end_idx > n) thread_tasks[t].end_idx = n;
        
        current_col = thread_tasks[t].end_idx;
    }
    
    // Запускаем потоки
    pthread_barrier_wait(&global_barrier);
    pthread_barrier_wait(&global_barrier);
    
    // Нормируем b[i] в главном потоке
    b[i] /= divisor;
}

// Параллельное исключение строк
void parallel_eliminate(int n, double** A, double* b, int i) {
    if (global_num_threads <= 1) {
        // Последовательная версия
        for (int j = 0; j < n; j++) {
            if (j != i) {
                double factor = A[j][i];
                for (int col = i; col < n; col++) {
                    A[j][col] -= factor * A[i][col];
                }
                b[j] -= factor * b[i];
            }
        }
        return;
    }
    
    // Распределяем строки между потоками
    int rows_per_thread = n / global_num_threads;
    int remaining_rows = n % global_num_threads;
    int current_row = 0;
    
    for (int t = 0; t < global_num_threads; t++) {
        thread_tasks[t].task_id = 1;
        thread_tasks[t].A = A;
        thread_tasks[t].b = b;
        thread_tasks[t].n = n;
        thread_tasks[t].current_i = i;
        
        thread_tasks[t].start_idx = current_row;
        int extra = (t < remaining_rows) ? 1 : 0;
        thread_tasks[t].end_idx = current_row + rows_per_thread + extra;
        
        // Защита от выхода за границы
        if (thread_tasks[t].end_idx > n) thread_tasks[t].end_idx = n;
        
        current_row = thread_tasks[t].end_idx;
    }
    
    // Запускаем потоки
    pthread_barrier_wait(&global_barrier);
    pthread_barrier_wait(&global_barrier);
}

// Параллельное умножение матрицы на вектор
void parallel_matvec_mult(int n, double** A, double* x, double* Ax) {
    if (global_num_threads <= 1) {
        for (int i = 0; i < n; i++) {
            Ax[i] = 0.0;
            for (int j = 0; j < n; j++) {
                Ax[i] += A[i][j] * x[j];
            }
        }
        return;
    }
    
    int rows_per_thread = n / global_num_threads;
    int remaining_rows = n % global_num_threads;
    int current_row = 0;
    
    for (int t = 0; t < global_num_threads; t++) {
        thread_tasks[t].task_id = 2;
        thread_tasks[t].A = A;
        thread_tasks[t].x = x;
        thread_tasks[t].result = Ax;
        thread_tasks[t].n = n;
        
        thread_tasks[t].start_idx = current_row;
        int extra = (t < remaining_rows) ? 1 : 0;
        thread_tasks[t].end_idx = current_row + rows_per_thread + extra;
        
        // Защита от выхода за границы
        if (thread_tasks[t].end_idx > n) thread_tasks[t].end_idx = n;
        
        current_row = thread_tasks[t].end_idx;
    }
    
    pthread_barrier_wait(&global_barrier);
    pthread_barrier_wait(&global_barrier);
}

// Параллельное скалярное произведение
double parallel_dot_product(int n, double* a, double* b) {
    if (global_num_threads <= 1) {
        double result = 0.0;
        for (int i = 0; i < n; i++) {
            result += a[i] * b[i];
        }
        return result;
    }
    
    if (!partial_dot_results) {
        partial_dot_results = new double[global_num_threads];
    }
    
    int elems_per_thread = n / global_num_threads;
    int remaining_elems = n % global_num_threads;
    int current_idx = 0;
    
    for (int t = 0; t < global_num_threads; t++) {
        thread_tasks[t].task_id = 3;
        thread_tasks[t].x = a;
        thread_tasks[t].b = b;
        thread_tasks[t].n = n;
        
        thread_tasks[t].start_idx = current_idx;
        int extra = (t < remaining_elems) ? 1 : 0;
        thread_tasks[t].end_idx = current_idx + elems_per_thread + extra;
        
        // Защита от выхода за границы
        if (thread_tasks[t].end_idx > n) thread_tasks[t].end_idx = n;
        
        current_idx = thread_tasks[t].end_idx;
    }
    
    pthread_barrier_wait(&global_barrier);
    pthread_barrier_wait(&global_barrier);
    
    // Суммируем частичные результаты
    double result = 0.0;
    for (int t = 0; t < global_num_threads; t++) {
        result += partial_dot_results[t];
    }
    
    return result;
}

// Основная функция решения СЛУ
void jordan_solve(int n, double** A, double* b, double* x, int num_threads) {
    // Если потоки не инициализированы, инициализируем
    if (!threads_active && num_threads > 1) {
        init_threads(num_threads);
    }
    
    int* per = new int[n];
    for (int i = 0; i < n; i++) {
        per[i] = i;
    }
    
    for (int i = 0; i < n; i++) {
        // Поиск главного элемента (последовательно)
        int j_max = i;
        double max_val = fabs(A[i][i]);
        for (int j = i + 1; j < n; j++) {
            if (fabs(A[i][j]) > max_val) {
                max_val = fabs(A[i][j]);
                j_max = j;
            }
        }
        
        // Перестановка столбцов (последовательно)
        for (int row = 0; row < n; row++) {
            double temp = A[row][i];
            A[row][i] = A[row][j_max];
            A[row][j_max] = temp;
        }
        
        // Перестановка в массиве перестановок
        int temp_per = per[i];
        per[i] = per[j_max];
        per[j_max] = temp_per;
        
        // Нормировка строки
        double divisor = A[i][i];
        if (fabs(divisor) < numeric_limits<double>::epsilon()) {
            cerr << "matrix bad" << endl;
            continue;
        }
        
        if (global_num_threads > 1) {
            parallel_normalize(n, A, b, i, divisor);
        } else {
            for (int j = i; j < n; j++) {
                A[i][j] /= divisor;
            }
            b[i] /= divisor;
        }
        
        // Исключение строк
        if (global_num_threads > 1) {
            parallel_eliminate(n, A, b, i);
        } else {
            for (int j = 0; j < n; j++) {
                if (j != i) {
                    double factor = A[j][i];
                    for (int col = i; col < n; col++) {
                        A[j][col] -= factor * A[i][col];
                    }
                    b[j] -= factor * b[i];
                }
            }
        }
    }
    
    // Восстановление решения
    for (int i = 0; i < n; i++) {
        x[per[i]] = b[i];
    }
    
    delete[] per;
}