#include <iostream>
#include <chrono>
#include <iomanip>
#include "solve.h"

using namespace std;
using namespace std::chrono;

int main(int argc, char* argv[]) {
    if (argc < 5) {
        cerr << "Usage: " << argv[0] << " n m k num_threads [filename]" << endl;
        cerr << "Example: " << argv[0] << " 100 5 1 4" << endl;
        cerr << "Example with file: " << argv[0] << " 100 5 0 4 matrix.txt" << endl;
        return 1;
    }

    int n = atoi(argv[1]);
    int m = atoi(argv[2]);
    int k = atoi(argv[3]);
    int num_threads = atoi(argv[4]);
    const char* filename = (argc >= 6 && k == 0) ? argv[5] : nullptr;

    if (k == 0 && filename == nullptr) {
        cerr << "Filename required when k = 0" << endl;
        return 1;
    }

    if (num_threads < 1) {
        cerr << "Number of threads must be at least 1" << endl;
        return 1;
    }

    auto start = high_resolution_clock::now();

    solve_system(n, m, k, num_threads, filename);

    auto end = high_resolution_clock::now();
    auto duration = duration_cast<microseconds>(end - start);

    cout << "Время выполнения: " << fixed << setprecision(8) 
         << duration.count() / 1000000.0 << " s" << endl;

    return 0;
}