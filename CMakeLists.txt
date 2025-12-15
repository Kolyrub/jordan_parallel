cmake_minimum_required(VERSION 3.10)
project(LinearSolver)

# Включаем поддержку C++11
set(CMAKE_CXX_STANDARD 11)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Добавляем флаг для pthreads
set(CMAKE_CXX_FLAGS ${CMAKE_CXX_FLAGS} -pthread)

# Исполняемый файл
add_executable(jordans 
    main.cpp 
    solve.cpp 
    jordalgpar.cpp
)

# Линкуем с pthread
target_link_libraries(jordans pthread)