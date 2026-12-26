add_executable(exp182-win-sourcex4-h200k src/main.cpp)
target_compile_features(exp182-win-sourcex4-h200k PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp182-win-sourcex4-h200k PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp182-win-sourcex4-h200k PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
