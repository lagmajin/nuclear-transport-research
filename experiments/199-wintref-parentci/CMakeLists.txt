add_executable(exp199-wintref-parentci src/main.cpp)
target_compile_features(exp199-wintref-parentci PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp199-wintref-parentci PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp199-wintref-parentci PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
