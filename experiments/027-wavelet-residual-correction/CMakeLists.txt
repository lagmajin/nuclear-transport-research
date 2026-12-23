add_executable(exp027 src/main.cpp)
target_compile_features(exp027 PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp027 PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp027 PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
