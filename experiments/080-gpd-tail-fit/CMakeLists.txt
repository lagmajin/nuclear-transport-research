add_executable(exp080 src/main.cpp)
target_compile_features(exp080 PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp080 PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp080 PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
