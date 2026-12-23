add_executable(exp047 src/main.cpp)
target_compile_features(exp047 PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp047 PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp047 PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
