add_executable(exp091 src/main.cpp)
target_compile_features(exp091 PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp091 PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp091 PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
