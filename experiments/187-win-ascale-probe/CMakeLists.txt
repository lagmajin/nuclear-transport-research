add_executable(exp187-win-ascale-probe src/main.cpp)
target_compile_features(exp187-win-ascale-probe PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp187-win-ascale-probe PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp187-win-ascale-probe PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
