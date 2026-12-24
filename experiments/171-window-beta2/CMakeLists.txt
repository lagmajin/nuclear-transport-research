add_executable(exp171-window-beta2 src/main.cpp)
target_compile_features(exp171-window-beta2 PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp171-window-beta2 PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp171-window-beta2 PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
