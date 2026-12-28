add_executable(exp190-win-rr-tail-ref src/main.cpp)
target_compile_features(exp190-win-rr-tail-ref PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp190-win-rr-tail-ref PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp190-win-rr-tail-ref PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
