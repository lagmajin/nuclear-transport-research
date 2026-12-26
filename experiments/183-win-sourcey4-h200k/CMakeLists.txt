add_executable(exp183-win-sourcey4-h200k src/main.cpp)
target_compile_features(exp183-win-sourcey4-h200k PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp183-win-sourcey4-h200k PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp183-win-sourcey4-h200k PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
