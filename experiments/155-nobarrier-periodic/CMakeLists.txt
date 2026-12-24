add_executable(exp155-nobarrier-periodic src/main.cpp)
target_compile_features(exp155-nobarrier-periodic PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp155-nobarrier-periodic PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp155-nobarrier-periodic PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
