add_executable(exp185-win-sourcexy-ci2 src/main.cpp)
target_compile_features(exp185-win-sourcexy-ci2 PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp185-win-sourcexy-ci2 PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp185-win-sourcexy-ci2 PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
