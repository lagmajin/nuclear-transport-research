add_executable(exp184-win-sourcexy-ci src/main.cpp)
target_compile_features(exp184-win-sourcexy-ci PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp184-win-sourcexy-ci PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp184-win-sourcexy-ci PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
