add_executable(exp070 src/main.cpp)
target_compile_features(exp070 PRIVATE cxx_std_17)
if(MSVC)
    target_compile_options(exp070 PRIVATE /O2 /W4 /EHsc /permissive-)
else()
    target_compile_options(exp070 PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()


