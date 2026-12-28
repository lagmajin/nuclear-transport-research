add_executable(exp189-lognormal-tail-hybrid src/main.cpp)
target_compile_features(exp189-lognormal-tail-hybrid PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp189-lognormal-tail-hybrid PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp189-lognormal-tail-hybrid PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
