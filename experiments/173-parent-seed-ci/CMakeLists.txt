add_executable(exp173-parent-seed-ci src/main.cpp)
target_compile_features(exp173-parent-seed-ci PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp173-parent-seed-ci PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp173-parent-seed-ci PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
