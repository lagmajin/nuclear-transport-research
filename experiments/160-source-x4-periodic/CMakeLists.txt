add_executable(exp160-source-x4-periodic src/main.cpp)
target_compile_features(exp160-source-x4-periodic PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp160-source-x4-periodic PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp160-source-x4-periodic PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
