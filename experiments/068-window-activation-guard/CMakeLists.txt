add_executable(exp068 src/main.cpp)
target_compile_features(exp068 PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp068 PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp068 PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
