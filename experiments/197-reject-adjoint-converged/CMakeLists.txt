add_executable(exp197-reject-adjoint-converged src/main.cpp)
target_compile_features(exp197-reject-adjoint-converged PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp197-reject-adjoint-converged PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp197-reject-adjoint-converged PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
