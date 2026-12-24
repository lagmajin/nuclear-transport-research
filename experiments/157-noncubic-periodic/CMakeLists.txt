add_executable(exp157-noncubic-periodic src/main.cpp)
target_compile_features(exp157-noncubic-periodic PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp157-noncubic-periodic PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp157-noncubic-periodic PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
