add_executable(exp192-tail-seedci2 src/main.cpp)
target_compile_features(exp192-tail-seedci2 PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp192-tail-seedci2 PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp192-tail-seedci2 PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
