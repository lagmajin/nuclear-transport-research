add_executable(exp169-timing-h100k src/main.cpp)
target_compile_features(exp169-timing-h100k PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp169-timing-h100k PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp169-timing-h100k PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
