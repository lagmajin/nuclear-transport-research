add_executable(exp081 src/main.cpp)
target_compile_features(exp081 PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp081 PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp081 PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
