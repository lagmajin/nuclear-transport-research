add_executable(exp162-zoffset-periodic src/main.cpp)
target_compile_features(exp162-zoffset-periodic PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp162-zoffset-periodic PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp162-zoffset-periodic PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
