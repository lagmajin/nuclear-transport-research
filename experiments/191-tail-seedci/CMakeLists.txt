add_executable(exp191-tail-seedci src/main.cpp)
target_compile_features(exp191-tail-seedci PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp191-tail-seedci PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp191-tail-seedci PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
