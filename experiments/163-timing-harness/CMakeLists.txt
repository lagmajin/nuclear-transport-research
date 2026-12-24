add_executable(exp163-timing-harness src/main.cpp)
target_compile_features(exp163-timing-harness PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp163-timing-harness PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp163-timing-harness PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
