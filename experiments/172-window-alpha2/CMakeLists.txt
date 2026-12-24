add_executable(exp172-window-alpha2 src/main.cpp)
target_compile_features(exp172-window-alpha2 PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp172-window-alpha2 PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp172-window-alpha2 PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
