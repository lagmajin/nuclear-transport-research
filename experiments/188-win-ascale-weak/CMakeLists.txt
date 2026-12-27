add_executable(exp188-win-ascale-weak src/main.cpp)
target_compile_features(exp188-win-ascale-weak PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp188-win-ascale-weak PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp188-win-ascale-weak PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
