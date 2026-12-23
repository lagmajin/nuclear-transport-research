add_executable(exp103 src/main.cpp)
target_compile_features(exp103 PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp103 PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp103 PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
