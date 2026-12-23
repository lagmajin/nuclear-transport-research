add_executable(exp038 src/main.cpp)
target_compile_features(exp038 PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp038 PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp038 PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
