add_executable(exp078 src/main.cpp)
target_compile_features(exp078 PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp078 PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp078 PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
