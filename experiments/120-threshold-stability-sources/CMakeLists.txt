add_executable(exp120 src/main.cpp)
target_compile_features(exp120 PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp120 PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp120 PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
