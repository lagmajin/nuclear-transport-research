add_executable(exp154-total-cost-h40k src/main.cpp)
target_compile_features(exp154-total-cost-h40k PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp154-total-cost-h40k PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp154-total-cost-h40k PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
