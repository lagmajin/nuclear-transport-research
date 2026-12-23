add_executable(exp116 src/main.cpp)
target_compile_features(exp116 PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp116 PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp116 PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
